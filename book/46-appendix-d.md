# Appendix D: Run It Yourself

The prologue complained that the universe ships with no source code and no documentation. The executable model in the public repository supplies both: a fixed sphere of triangular cells, the code of the reciprocal seam law that runs on it, and the requirements that the correct law must meet. Each cell is one observer. Its twelve ports are its interfaces, and three gateways join it to the cells next door. The law is specified before evolution begins, and the simulated observers do not have to invent or install it while it is running. The complete spheres of 80, 320, 1,280 and 5,120 observers run on a laptop in under a minute. A region of the level-202 sphere, every cell within 13,952 contacts of observer 0 with 292,008,385 observers reporting, is archived in public with checksums, for anyone to recount, and its experiments replay in a web browser.

Start from the [public repository](https://github.com/FloatingPragma/observer-patch-holography) and its [model guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/README.md). From the root of a copy, with Python installed, run

```sh
pip install -r model/requirements-tests.txt
python -m model list
python -m model
python -m model --full
python -m model run --law reciprocal_seam_v5 --level 1 --observer 0
python -m model evaluate --law reciprocal_seam_v5
python -m pytest -q model/candidate_laws/reciprocal_seam_v5/test_instrument.py model/candidate_laws/reciprocal_seam_v5/test_spheres.py
```

The first line installs what the model needs. The second lists the laws in the repository and marks the reciprocal seam law as the main one. The third checks the law's local instrument against the stored readings, 637 joint input columns and 904,320 detector probabilities, in a few seconds. The fourth adds the four complete spheres and prints what each one ends with: on the sphere of 80 observers, 2 strict repairs, 3 strict pairs left and 6 granted appointments. The fifth prints the journal of observer 0 on that sphere, with the version at which observer 0 closes it, 12, counted on observer 0's own clock. The sixth prints the law's scorecard, and the last runs the law's own tests.

Two kinds of check apply. Exact algebra checks the fixed wiring: `python -m model carrier` confirms twelve ports, thirty seams, twenty faces, five seams at every port and 120 symmetries, the sixty rotations and their mirror images. Replays check the runs: the complete check recomputes all four spheres and verifies their journal digests. A proof in Lean covers every legal order of service and shows that each one gives every observer the same journal, on every finite sphere.

The level-202 records can be downloaded from the [public archive](https://floatingpragma.ai/experiments/lss202-data.html?law=v5) with the checksum of every file, and the Collider's [Holographic World](https://ldc.floatingpragma.ai/v5/?mode=world) replays the experiments of chapters ten, fifteen and twenty-eight on the clocks of the observers who ran them. The [holographic reconstruction](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/reciprocal_seam_v5/research/holography/README.md) gives the commands for the reconstruction work, including the parts that read the full archive. The Lean proofs build with the instructions in the [Lean guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/README.md).

The book also uses independent finite examples: the observer's repair records, the interference left by a measurement and the correlations between event clocks. Their calculations can be replayed from their own construction guides. They establish what follows from their stated rules and preparations. Passing those checks does not transfer their clocks, spectra or geometric interpretations to a different law.
