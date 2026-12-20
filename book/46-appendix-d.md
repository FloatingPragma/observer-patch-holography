# Appendix D: Run It Yourself

The prologue complained that the universe ships with no source code and no documentation. Here you can download and run a model with both. Picture a sphere tiled with triangles. Put one little record-keeper, or native observer, at each triangle, which we call its home. Each can hold zero, one or two units, compare with the three neighbors and write down what happens. Chapter ten follows a complete run of this rule, the Unison Spindle law. The corresponding Unison Loom law changes just the way the observer's hand turns, providing a control experiment. At the start of a run the computer draws the loads and priorities randomly, starts the field on the seams at zero and sets each hand to the same mark. Empty, single and double loads occur with chances 1/7, 5/7 and 1/7. Eight settled spheres of 80 and 320 homes are available in the public archive for checking, alongside eight more runs of 320 homes planned before they were generated.

Start from the [public repository](https://github.com/FloatingPragma/observer-patch-holography) and its [model guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/README.md). From the root of a copy, with Python installed, run

```sh
pip install -r requirements.txt
python -m model
python -m model --full
python -m model carrier
python -m model cosmology
python3 -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle
```

The first line installs what the model needs. The second settles the eight stored spheres of 80 and 320 homes again from their seeds, compares the new history of loads byte for byte with the stored one, and lets home 0 and the last home read the delivered packets back and rebuild the active history. For each sphere it prints the number of active writes, the version at which each of the two homes seals its journal, counted on that home's own clock, and the fingerprint of the history they share. The third adds the eight fresh spheres of 320 homes. The fourth checks the fixed wiring, the fifth prints the values the level-202 sphere gives when it is read as a late observer's horizon, and the last runs the law's own tests.

Two kinds of check apply. Exact algebra checks the fixed wiring: `python -m model carrier` confirms twelve ports, thirty seams, twenty faces, five seams at every port and 120 symmetries, the sixty rotations and their mirror images. Replays check the runs: every reference sphere is settled again, and its two receivers have to rebuild the same fingerprint. A proof in Lean covers every legal order of service and shows that each one gives every observer the same journal, for every finite set of homes.

The records of the eight archived spheres can be downloaded from the [public archive](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle) with the checksum of every file, and the [Large Defect Collider](https://ldc.floatingpragma.ai/) is the simulator of the Unison Spindle law, with the Unison Loom law as its control. The [guide to the law](https://github.com/FloatingPragma/observer-patch-holography/tree/main/model/candidate_laws/unison_spindle) gives the commands that regenerate its experiments, from the two-frequency clock and the signs read at the seals to the field reports and a distant choice read back at its sender. The Lean proofs build with the instructions in the [Lean guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/README.md).

The book also uses small teaching examples: the twelve-observer net of chapter six, the midpoint repair of chapter nine and the laptop observer of chapter nineteen. They are worked in the text, small enough to check by hand or with a short program. Each establishes what follows from its own rule and preparation, and nothing about the Unison Spindle law.
