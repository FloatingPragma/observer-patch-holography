# Appendix D: Run It Yourself

The prologue complained that the universe ships with no source code and no documentation. The executable model in the public repository supplies both: a fixed sphere of triangular homes, the code of the Unison Spindle law that runs on it, and the requirements that the law must meet. The Unison Spindle law is the reference law of the Unison family of repair laws, the leading candidate family, and the Unison Loom law is its control. Each home is one native observer, an echosahedron. Its twelve ports are its interfaces, and three gateways join it to the homes next door. The law is specified before evolution begins, and the simulated observers do not have to invent or install it while it is running. Every run starts from loads drawn at random, each home rolling a seven-sided die with one empty face, five single faces and one double face, with a random order of priority, a field of zero on the seams and every hand at one fixed setting, and settles from there by the law's own repair. Eight complete spheres of 80 and 320 homes are archived in public with checksums, for anyone to recount, and eight more of 320 homes form a fresh set that was planned before it was generated.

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
