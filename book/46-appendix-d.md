# Appendix D: Run It Yourself

The prologue complained that the universe ships with no source code and no documentation. Here you can download and run a model with both. Picture a sphere tiled with triangles. Put one little record-keeper, or native observer, at each triangle, which we call its home. Each holds one of twelve directions, answers a request from each of its three neighbors with two signs and writes down what happens. Chapter ten follows a complete run of this rule, the repair law. At the start of a run the computer draws each home's opening direction and, for each of its neighbors, the request and the private reference direction it will use. The law is specified on spheres of 20 and 80 homes, and four runs on them, at two seeds each, are stored in the repository for checking, beside a fifth run of 80 homes whose seed was set aside for predictions.

Start from the [public repository](https://github.com/FloatingPragma/observer-patch-holography) and its [model guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/README.md). From the root of a copy, with Python installed, run

```sh
pip install -r requirements.txt
python -m model
python -m model carrier
python -m model cosmology
python -m model run janus --level 0 --seed 321 --observer 6
python -m pytest -q model/candidate_laws/janus
```

The first line installs what the model needs. The second settles the four stored runs again, on 20 and 80 homes with seeds 321 and 881, in three orders of ready work, and compares every book, every clock and every seal with the stored records. For each run it prints whether they came out the same. The third checks the fixed wiring, the fourth prints the values the level-202 sphere gives when it is read as a late observer's horizon, the fifth prints the records one observer holds on the 20-home sphere, and the last runs the law's own tests.

Two kinds of check apply. Exact algebra checks the fixed wiring: `python -m model carrier` confirms twelve ports, thirty seams, twenty faces, five seams at every port and 120 symmetries, the sixty rotations and their mirror images. Replays check the runs: every stored run is settled again in three orders, and the books have to agree, and a separate program computes every decision straight from the opening and has to match every page. The argument that every legal order of work gives every observer the same journal is written out in the law's specification, and Newman's lemma, the step it rests on, is checked in Lean.

The [guide to the law](https://github.com/FloatingPragma/observer-patch-holography/tree/main/model/candidate_laws/janus) gives the commands that regenerate its experiments, from the odds of the two signs and the direct solution to the causal order, the field of arriving records and its continuum limit. Larger spheres, up to 1,310,720 homes, settled by the same moves and checked against the law's own program, are described with their data on the [experiments page](https://floatingpragma.ai/experiments/#data-janus), and their scope is this: the law is specified on 20 and 80 homes, larger spheres carry the same moves to further subdivisions of the same screen, with each pulse required unchanged in all 3,600 pairs of frames, and a slice of the level-202 sphere is never settled. The Lean proofs build with the instructions in the [Lean guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/README.md).

The book also uses small teaching examples: the twelve-observer net of chapter six, the midpoint repair of chapter nine and the laptop observer of chapter nineteen. They are worked in the text, small enough to check by hand or with a short program. Each establishes what follows from its own rule and preparation, and nothing about the repair law.
