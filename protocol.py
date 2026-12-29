"""qPCR plate setup on an Opentrons Flex: 6-point standard curve, 8 unknowns and an NTC, in triplicate.

20 uL reactions: 15 uL master mix + 5 uL template. The robot fills the plate; it is then sealed, spun
and moved to a qPCR instrument. Volumes are generic for a 2X probe mix:
adapt them to the kit before any real run.
"""
from opentrons import protocol_api

metadata = {"protocolName": "qPCR setup: standard curve, unknowns, NTC", "author": "Diego Carriel"}
requirements = {"robotType": "Flex", "apiLevel": "2.20"}

REPLICATES = 3
UNKNOWNS = 8
POINTS = 6             # the stock, then five 10-fold dilutions
OVERAGE = 1.10         # 10 % extra master mix for pipetting losses
MIX_PER_WELL = {"mix_2x": 10.0, "primers_probe_20x": 1.0, "water": 4.0}
TEMPLATE = 5.0


def run(protocol: protocol_api.ProtocolContext) -> None:
    # --- deck
    cold = protocol.load_module("temperature module gen2", "D1")
    tubes = cold.load_labware("opentrons_24_aluminumblock_nest_1.5ml_snapcap")
    plate = protocol.load_labware("opentrons_96_wellplate_200ul_pcr_full_skirt", "D2", "qPCR plate")
    dilutions = protocol.load_labware("opentrons_96_wellplate_200ul_pcr_full_skirt", "C2", "Dilution plate")
    tips_50 = protocol.load_labware("opentrons_flex_96_filtertiprack_50ul", "B2")
    tips_200 = protocol.load_labware("opentrons_flex_96_filtertiprack_200ul", "B3")
    protocol.load_trash_bin("A3")
    p50 = protocol.load_instrument("flex_1channel_50", "left", tip_racks=[tips_50])
    p1000 = protocol.load_instrument("flex_1channel_1000", "right", tip_racks=[tips_200])
    cold.set_temperature(4)

    # --- reagents
    reactions = REPLICATES * (POINTS + UNKNOWNS + 1)
    source = {"mix_2x": tubes["A1"], "primers_probe_20x": tubes["A2"], "water": tubes["A3"]}
    stock, master = tubes["A4"], tubes["A5"]
    unknowns = [*tubes.rows()[2][:4], *tubes.rows()[3][:4]][:UNKNOWNS]  # C1-C4, D1-D4
    for name, well, volume in (("mix_2x", source["mix_2x"], 700),
                               ("primers_probe_20x", source["primers_probe_20x"], 100),
                               ("water", source["water"], 1000), ("DNA stock", stock, 100)):
        liquid = protocol.define_liquid(name, description=name, display_color="#4477AA")
        well.load_liquid(liquid, volume)
    sample = protocol.define_liquid("unknown", description="unknown DNA", display_color="#CC6677")
    for well in unknowns:
        well.load_liquid(sample, 50)

    # --- 1. master mix, before any DNA is opened by the robot
    for name in ("water", "mix_2x", "primers_probe_20x"):
        p1000.transfer(MIX_PER_WELL[name] * reactions * OVERAGE, source[name], master, new_tip="once")
    p1000.pick_up_tip()
    p1000.mix(10, 180, master)
    p1000.drop_tip()

    # --- 2. master mix into the empty plate, one clean tip
    wells = plate.wells()[:reactions]
    p50.transfer(sum(MIX_PER_WELL.values()), master, wells, new_tip="once")

    # --- 3. 10-fold dilutions: 90 uL water, then 10 uL carried down with a new tip each time
    series = dilutions.rows()[0][:POINTS - 1]
    p1000.transfer(90, source["water"], series, new_tip="once")
    for above, below in zip([stock, *series[:-1]], series, strict=True):
        p50.pick_up_tip()
        p50.transfer(10, above, below, new_tip="never")
        p50.mix(10, 45, below)
        p50.drop_tip()

    # --- 4. templates, from the most dilute standard to the stock, new tip for every well.
    # The NTC comes last on purpose: it then sees any contamination picked up during the run.
    templates = [*reversed(series), stock, *unknowns, source["water"]]
    for i, template in enumerate(templates):
        for well in wells[i * REPLICATES:(i + 1) * REPLICATES]:
            p50.transfer(TEMPLATE, template, well, mix_after=(3, 10), new_tip="always")

    protocol.comment("Seal, spin down, then move the plate to the qPCR instrument.")
