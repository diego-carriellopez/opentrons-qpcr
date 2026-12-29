# qPCR plate setup on an Opentrons Flex, with a checker

A protocol in the Opentrons Python API (2.20): a 6-point, 10-fold standard curve, 8 unknowns and a no-template control,
in triplicate, 20 µL per reaction. `check.py` replays the simulated run and decides whether the result is acceptable.

**Simulated only.** It has never run on a robot. Volumes are generic for a 2X probe mix.

```
uv venv --python 3.12 .venv && VIRTUAL_ENV=.venv uv pip install --only-binary numpy -r requirements.txt
.venv/bin/opentrons_simulate protocol.py
.venv/bin/python check.py --mutants
```

## Why a checker
"The simulator accepts it" means the moves are possible, not that the experiment is right. The first draft placed the
unknown samples in the water and stock DNA tubes; the simulator reported nothing. `check.py` tracks volume, DNA and tip
history in every well, and catches that draft plus six other versions broken on purpose.

It does not model incomplete mixing, liquid left on tips, evaporation or real pipetting error.

Written with Claude Code.
