# Public replay fixtures

The two native archives are unchanged copies of the Level 0 and Level 1 whole-sphere runs in release `20261227-lir-v1`. They include the opening, the complete byte tape, its per-station index, clocks, counters and retained reports. The local [fixture index](release.json) records public run IDs, archive hashes, preparations and terminal readings for eleven ordinary histories and the Level 5 mounted donor trial. [Public release manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/level-indexed-repair/20261227-lir-v1/manifest.json) · [Level 0 record](https://dovybzrnzxfo1.cloudfront.net/local-replays/level-indexed-repair/20261227-lir-v1/runs/LIR-01-WHOLE-L0/run.json) · [Level 1 record](https://dovybzrnzxfo1.cloudfront.net/local-replays/level-indexed-repair/20261227-lir-v1/runs/LIR-01-WHOLE-L1/run.json)

With Python 3.10+, NumPy and a C11 compiler exposed as `cc` on Linux or macOS, run the following commands in the candidate's directory. Checks use only files in the checkout.

```sh
python3 -B verify.py
python3 -B verify.py --all
python3 -B verify.py --mounted
```

The default check regenerates both archives, compares every native buffer to the fixture, and matches the ordered payloads at the two sides of each working contact. On the released Level 0 opening the simulator records 3,184 issues. Of these, 3,070 have a working recipient and 114 go to collection. Ada and Bea receive 98 and 95 credits. An independent scalar service checks three small preparations. The port test checks the installed 60 turns, 144 brackets and the changed-rank control.

`--all` also reproduces the other published whole-sphere and bounded-patch history fingerprints with the listed controls. `--mounted` runs the independently funded early appointment 40 with the donor intervention. It uses enough memory to hold the full Level 5 settlement and its 84,580,733 issues. The full archives for the additional openings are available at the corresponding public run IDs. The local checks need only their frozen published fingerprints and instrument readings.

The 202 input is the bounded screen preparation with SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`. The loader takes the compact triangle names and the neighbour array from it. Terminal observations to be compared against come from the separate fixture index. [Opening and input checks](../opening.py) · [Independent fixture reader and replay](../verify.py)
