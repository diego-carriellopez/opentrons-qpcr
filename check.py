"""Does the protocol do what a biologist would accept? The simulator only says that it runs.

Replays the simulated run, tracking volume, DNA and tips in every well, then checks the final plate.
`python check.py` checks protocol.py; `--mutants` also breaks it on purpose, to test the checker.
Not modelled: incomplete mixing, liquid left in or on the tip, evaporation, real pipetting error.
"""
import io
import sys
from collections import defaultdict
from pathlib import Path

from opentrons import simulate

HERE = Path(__file__).parent
REACTION, REPLICATES, DEAD_VOLUME = 20.0, 3, 5.0
# The deck at the start, stated here and not read from the protocol: tube -> (uL, DNA per uL, liquid).
TUBES = {"A1": (700, 0, "mix"), "A2": (100, 0, "primers"), "A3": (1000, 0, "water"),
         "A4": (100, 1.0, "stock"), "A5": (0, 0, None)}
UNKNOWNS = ["C1", "C2", "C3", "C4", "D1", "D2", "D3", "D4"]
ROWS = "ABCDEFGH"


def check(source: str) -> list[str]:
    log, _ = simulate.simulate(io.StringIO(source), file_name="protocol.py")
    volume, dna = defaultdict(float), defaultdict(lambda: defaultdict(float))  # dna[well][origin]
    for name, (ul, per_ul, liquid) in TUBES.items():
        volume["tubes", name] = ul
        if per_ul:
            dna["tubes", name][liquid] = ul * per_ul
    for i, name in enumerate(UNKNOWNS):
        volume["tubes", name] = 50
        dna["tubes", name][f"unknown {i + 1}"] = 50.0

    problems: list[str] = []
    tip_volume, tip_dna, visited, dirty = 0.0, defaultdict(float), [], False
    for event in log:
        p = event["payload"]
        verb = p.get("text", "").split(" ")[0]
        if verb == "Picking":
            tip_volume, tip_dna, visited, dirty = 0.0, defaultdict(float), [], False
        if verb not in ("Aspirating", "Dispensing"):
            continue
        well = p["location"].labware.as_well()
        labware = str(well.parent)
        key = ("tubes" if "Aluminum Block" in labware else labware.split(" on ")[0], well.well_name)
        ul = p["volume"]
        if key not in visited:
            visited.append(key)
            if dirty and len(visited) > 2:
                problems.append(f"tip that touched DNA is reused in {key}")
        dirty = dirty or any(dna[key].values())
        if verb == "Aspirating":
            if volume[key] - ul < DEAD_VOLUME:
                problems.append(f"{key} drawn down to {volume[key] - ul:.1f} uL")
            for origin in list(dna[key]):
                moved = dna[key][origin] * ul / volume[key] if volume[key] > 0 else 0
                dna[key][origin] -= moved
                tip_dna[origin] += moved
            volume[key] -= ul
            tip_volume += ul
        else:
            share = ul / tip_volume if tip_volume else 0
            for origin in list(tip_dna):
                moved = tip_dna[origin] * share
                tip_dna[origin] -= moved
                dna[key][origin] += moved
            tip_volume -= ul
            volume[key] += ul
            if volume[key] > well.max_volume:
                problems.append(f"{key} overfilled: {volume[key]:.0f} uL")

    # The plate this experiment needs, column by column: standards from 1e-5 to the stock, unknowns, NTC.
    expected = [("stock", 10.0 ** -k) for k in range(5, -1, -1)]
    expected += [(f"unknown {i + 1}", 1.0) for i in range(len(UNKNOWNS))] + [(None, 0.0)]
    for n in range(96):
        key = ("qPCR plate", f"{ROWS[n % 8]}{n // 8 + 1}")
        if n >= len(expected) * REPLICATES:
            if volume[key]:
                problems.append(f"{key} should be empty")
            continue
        origin, per_ul = expected[n // REPLICATES]
        if abs(volume[key] - REACTION) > 0.01:
            problems.append(f"{key} holds {volume[key]:.1f} uL, not {REACTION:.0f}")
        for name in {origin, *dna[key]} - {None}:
            want = 5.0 * per_ul if name == origin else 0.0
            if abs(dna[key][name] - want) > max(want, 1e-6) * 0.01:
                problems.append(f"{key}: {name} DNA is {dna[key][name]:.3g}, expected {want:.3g}")
    return list(dict.fromkeys(problems))


MUTANTS = {
    # A real mistake in the first draft: wells() runs down the columns, onto the water and the stock.
    "unknowns placed in the reagent tubes": ("[*tubes.rows()[2][:4], *tubes.rows()[3][:4]][:UNKNOWNS]",
                                             "tubes.wells()[8:8 + UNKNOWNS]"),
    "dilution at 1:2 instead of 1:10": ("p1000.transfer(90, source", "p1000.transfer(10, source"),
    # new_tip="once" would not do: it means once per transfer() call, and there is one call per well.
    "one tip for all templates": ('    for i, template in enumerate(templates):',
                                  '    p50.pick_up_tip()\n    for i, template in enumerate(templates):',
                                  'mix_after=(3, 10), new_tip="always")',
                                  'mix_after=(3, 10), new_tip="never")'),
    "no extra master mix": ("OVERAGE = 1.10", "OVERAGE = 1.00"),
    "NTC filled with stock DNA": ('*unknowns, source["water"]]', "*unknowns, stock]"),
    "4 uL of template": ("TEMPLATE = 5.0", "TEMPLATE = 4.0"),
    "standard curve upside down": ("[*reversed(series), stock,", "[stock, *series,"),
}

if __name__ == "__main__":
    text = (HERE / "protocol.py").read_text()
    found = check(text)
    print("protocol.py:", "OK" if not found else "PROBLEMS")
    print(*(f"  - {x}" for x in found), sep="\n", end="\n" if found else "")
    failed = bool(found)
    for name, edits in (MUTANTS.items() if "--mutants" in sys.argv else ()):
        broken_text = text
        for old, new in zip(edits[::2], edits[1::2], strict=True):
            assert broken_text.count(old) == 1, name
            broken_text = broken_text.replace(old, new)
        broken = check(broken_text)
        failed |= not broken
        print(f"caught: {name} ({len(broken)}: {broken[0]})" if broken else f"MISSED: {name}")
    sys.exit(failed)
