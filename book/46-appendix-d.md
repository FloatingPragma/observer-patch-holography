# Appendix D: Run It Yourself

The prologue complained that the universe ships with no source code and no documentation. Here is a model with both, and you can check it for yourself. Picture a sphere tiled with triangles. Put one little record-keeper, or native observer, at each triangle, which we call its home. Each home holds a stock of units, a hand that points at one of its three gateways, and a journal. A home that holds more than one unit pays one through the gateway its hand shows and turns the hand to the next gateway. The payer writes a debit, the receiver a credit, and the two lines name the same contact. Chapter ten follows a run of this rule, the repair law. A run starts from an opening, which names how many units each home holds, where each hand points and which homes are collectors, homes that keep every unit they receive. The standard opening takes its hands from a fixed pseudo-random draw, so anyone can draw the same ones again.

The program of the law sits in [its own folder](https://github.com/FloatingPragma/observer-patch-holography/tree/main/model/candidate_laws/level_indexed_repair) of the [public repository](https://github.com/FloatingPragma/observer-patch-holography), with a guide. Take a copy and, with Python 3.10 or later, NumPy and a C compiler installed, run from its root

```sh
python3 -m model.candidate_laws.level_indexed_repair --level 0
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Bea
```

The first line settles the sphere of twenty homes and reports how many payments it took and what the collectors keep. The second prints Ada's book line by line and the third Bea's, for the same opening. Every debit names a contact, and the neighbor across that contact holds the matching credit: Ada's sixth entry and Bea's fifth name one payment. Levels 0 to 5 settle whole spheres, up to 20,480 homes, and level 202 settles the stored region of 3,226 homes, out to 50 contacts from home 0, with an edge that absorbs whatever crosses it. Settle the sphere of eighty homes with `--level 1`, then again with `--reverse-work` added, which does the independent work in the reverse order, and the fingerprint of the whole history on the last line of the report comes out the same. In that folder, `python3 -B verify.py` runs the core checks of the law.

The records of every run the papers cite can be downloaded from the [experiments page](https://floatingpragma.ai/experiments/), and the [Collider](https://ldc.floatingpragma.ai/) replays them in the browser. The [executable-model paper](../paper/executable_observer_construction.pdf) states the law in full and names each run with its screen and its opening.

To write a program of your own, take the rule as the paper states it, with the two registers per home and the alternating lanes of chapter ten. A theorem tells you what it has to reproduce. Whatever order your loop picks the registers in, how often each register paid through each gateway, where each hand stands and how many units the collectors keep must match the downloaded records. The journals match line by line when your program also keeps the lane rule and the priority lists of the opening.

To check the proofs, with Lean installed, run

```sh
cd Lean
lake exe cache get
lake build
```

The second line fetches Mathlib, the community's library of formalized mathematics, ready compiled. The third checks every proof in the library, among them Newman's lemma of chapter ten and the theorem that a book after r rounds of passing on news is the ball of contact radius r. The [Lean guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/README.md) says what each folder proves, and the [code guide](https://github.com/FloatingPragma/observer-patch-holography/blob/main/code/README.md) gives one command for each component calculation of the papers. The two theorems about payments are proved in the executable-model paper, and for payments that reach their receiver at once the library checks them as well, in [Stop.lean](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/ObserverPatchHolography/PayRule/Stop.lean) and [Settlement.lean](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/ObserverPatchHolography/PayRule/Settlement.lean).

The book also uses small teaching examples: the twelve-observer net of chapter six, the midpoint repair of chapter nine and the laptop observer of chapter nineteen. They are worked in the text, small enough to check by hand or with a short program. Each establishes what follows from its own rule and preparation, and nothing about the repair law.
