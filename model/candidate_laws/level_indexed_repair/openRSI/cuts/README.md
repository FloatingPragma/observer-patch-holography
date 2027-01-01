# Seventeen seven-party holographic entropy facets from a single release

**2b · Shared records.** Observers agree on 129 payments after one extra unit goes to observer 0. Divide the observers into two groups. How few of those payments need to cross the division if eight specified observers must stand on prescribed sides? With the same 129 payments and different choices of the eight observers, the answers certify **17 distinct genuine seven-party facets** of the static holographic entropy cone.

[OpenPhysics-Bench Problem 14](https://openrsi.foundation/openrsi-physics/tasks/hec-7party/) asks for an integer inequality, a proof by contraction and 126 independent tight graphs per facet. The [certificates](facets.json) below are inequivalent under all 40,320 permutations of the eight terminals, including exchanges with the purifier, both to each other and to the 103 published entries checked here. The comparison includes all four accepted batches listed on the task page at the time of this check. No official checker run, score, submission or literature priority is claimed.

## What the observers supplied

Run [level-indexed repair v0.1](../../SPEC.md), a reference candidate. The final physical law is unknown. Settle the complete Level 0 opening with placement 1, seed 1477 and four units per initial site. Supply one additional unit at observer 0 and settle again. Keep the new pages of each book. On door 0, observer 0 records issue 34 at credit 98. Observer 3 records the corresponding receipt at its own credit 95. A local credit count belongs to that observer. The comparison requires no common clock.

The [259 entries](receipts.json) contain 129 matched pairs and one departure to a collector without a book. Match sender, door, ordinal, recipient and payload. Pool both directions of each link. This gives a connected graph of 35 observers and 46 paid links. Its weights count the agreed pairs. Reversing independent service choices reproduces the books. We supply the opening, grant, choice of terminals and the question about crossings. All cuts below are calculations on these records.

The benchmark identifies a cut function with an entropy vector in its graph model. Nothing here calibrates a payment as physical area or as a unit of von Neumann entropy. The actual graph supplies the tight examples. The contraction theorem supplies validity on every admissible graph.

## Which inequalities?

Let the terminals be A through G and O. For a region J, write $S_J$ for its minimum crossing count with precisely J on one side among these eight terminals. Use $S_J=S_{J^c}$ and $S_\emptyset=0$. For distinct terminals $a,b,c$ outside a conditioning set W define

$$
D(a,b,c;W)=\sum_{T\subseteq\{a,b,c\}}(-1)^{|T|} S_{W\cup T}.
$$

Each row adds **one** such term to the stated public inequality, with positive terms on the left and negative terms on the right. Keep the sign of the entire sum. Individual conditional terms have no assumed sign. R02, R03 and R04 are from [Jafarihonar](https://github.com/farzadjafarihonar/HEC7-Facets/blob/99dbfcea984da10591f87a36e4c5f63efd095852/reproduce/seeds.txt). The f2 and f3 inequalities are from [Huang](https://github.com/xiaohuang-6/opb-14-hec-7party/blob/42ceeea959374ff4c4d1898b35066ca7b9800852/submission/facets.json). The conditional form follows the [tripartite approach](https://arxiv.org/abs/2609.22504).

For example O01 adds $D(A,E,G;BCF)$ to R02. After cancellation it reads

```text
 ABEF CDEF BCEG BDEG CDEG CFG ABCFG BDFG DEFG
 >= E DE ABF CF BG CG BCDEG DFG ABCEFG BDEFG CDEFG
```

Each word denotes one entropy, with unit coefficient. The [full list](INEQUALITIES.md) gives both sides in contraction-map order. An O in a triple or conditioning set means the purifier. O01 through O17 are row names.

| Row | Seed | Triple | W | Left | Right | Tight | Unit control | Lost in basis |
|---|---|---|---|---:|---:|---:|---:|---:|
| O01 | R02 | AEG | BCF | 9 | 11 | 383 | 187 | 97 |
| O02 | R02 | BCE | DFG | 10 | 12 | 420 | 165 | 100 |
| O03 | R02 | CEG | ABO | 11 | 13 | 438 | 207 | 98 |
| O04 | R02 | EFG | ADO | 10 | 12 | 423 | 192 | 97 |
| O05 | R03 | ABG | CF | 11 | 13 | 444 | 141 | 100 |
| O06 | R03 | DEF | ABG | 10 | 12 | 558 | 290 | 92 |
| O07 | R03 | DFG | BC | 11 | 13 | 415 | 159 | 98 |
| O08 | R03 | FGO | BC | 11 | 13 | 436 | 179 | 93 |
| O09 | R04 | ACD | EF | 11 | 13 | 490 | 215 | 95 |
| O10 | R04 | CDE | AF | 11 | 13 | 374 | 156 | 100 |
| O11 | f2 | ABC | EGO | 11 | 13 | 317 | 100 | 102 |
| O12 | f2 | ABD | EF | 11 | 13 | 269 | 118 | 97 |
| O13 | f2 | ACE | BD | 10 | 12 | 196 | 42 | 110 |
| O14 | f2 | AFO | CG | 9 | 11 | 214 | 33 | 113 |
| O15 | f3 | ABD | FO | 11 | 13 | 208 | 29 | 115 |
| O16 | f3 | ABE | FO | 11 | 13 | 166 | 19 | 117 |
| O17 | f3 | CDO | AF | 10 | 12 | 143 | 12 | 117 |

## Why each one is a facet

1. **Validity.** On any graph choose minimizing divisions for all left terms. A vertex has a binary word recording its sides, with the first listed region in the low bit. Map each word by the stored array to the right-hand word. The checker tests the required images of all eight terminal words. It tests every edge of every input cube, 142,848 undirected edges in total. Each edge changes at most one output bit. A shortest path then bounds every output Hamming distance by its input distance. Multiply by each graph edge weight and sum. Replacing these candidate right divisions by minimizing ones can only decrease the right side.
2. **Tightness.** For each row, 126 different assignments of the eight labels give equality. Each assignment is a graph with the fixed weights and the selected terminal labels. Across the 2,142 uses there are 853 distinct assignments. Reuse between inequalities is allowed mathematically. For every assignment the verifier eliminates each interior binary choice by minimizing the sum of its incident cost functions, leaving the exact table for all terminal bits. This is independent of the integer flow search that found the examples.
3. **Rank.** Columns 1 through 127 are the nonempty masks of A through G with A in the low bit. Delete the first negative column of the inequality. [Every resulting 126 by 126 determinant](results.json) is nonzero modulo 1009, so it is nonzero over the rationals. Equality on a nonzero form bounds the span by 126. Two distinct such hyperplanes already span the ambient dimension 127 together.
4. **Genuine seven-party status.** Each terminal pair has different membership somewhere on the positive side. A lift grouping any such pair would give identical memberships. All coefficients are primitive. No two rows have the same sorted list of terminal distance profiles. Each profile sorts the seven Hamming distances to other terminals using only the positive regions. Relabelling permutes terminals, and complementing regions flips bits for every terminal together. Both preserve these profiles.
5. **Reference comparison.** The [reference rows](reference.json) store source names and primitive mask coefficients from [103 comparison inputs](https://github.com/farzadjafarihonar/HEC7-Facets/blob/99dbfcea984da10591f87a36e4c5f63efd095852/comparison/inputs.csv). These include the three R targets themselves, the older Commons results and the published families detailed in the [source notes](https://github.com/farzadjafarihonar/HEC7-Facets/blob/99dbfcea984da10591f87a36e4c5f63efd095852/comparison/README.md). They yield 63 different profiles. Equality of profiles would require further checking. Every profile here differs from all 63, so no further isomorphism search is necessary. The benchmark's private frozen list was unavailable.

## Selection and control

The search varied a single conditional term on published seeds. It screened small unit-coefficient sides against weighted stars and a fixed payment panel, sought independent tight rows, and solved the remaining contraction constraints by propagating adjacent-word constraints and branching on short domains. This was a retrospective search. No completeness claim is made for the search. The proof uses only the resulting maps and exact integer checks. An additional candidate generated from f5 by adding $D(A,B,O;DEFG)$ matched the cyclic profile and was excluded.

The [panel](panel.json) fixes 1,600 ordered sets of eight observers and eight permutations. Iterate over permutations first, then over sets. Apply the permutation to the positions of each set, giving A through G and O in order. The zero-based indices of these assignments in each certificate select its 126 graphs. The same 12,800 assignments also test a control that replaces each positive edge weight by one. Across 2,142 basis uses, 1,741 lost equality on this control. The table counts all tight assignments with paid and unit weights, followed by the number of selected paid witnesses that lose equality in the control. For O11 through O17 the unit graph has fewer than 126 tight examples on the entire panel. A larger panel could change that conclusion. Nothing here excludes other graph constructions.

## Replay

From this directory with Python 3.11 or later and NumPy, run

```sh
python3 -B verify.py
```

The native replay needs a C compiler. Use `--offline` to verify the archived books without rerunning the law. All modes check every map, all the panel cuts, all selected minors, the unit control, the changes from the five seeds and the comparisons with the stored reference list. Use `--prior /path/to/inputs.csv` to verify that list against a local copy of the linked source file including its SHA-256. Use `--export NEW_DIRECTORY` to expand the exact graph and map files in the format of the public examples. No network access is needed.

For a second calculation, use a fresh output directory and a C++17 compiler.

```sh
python3 -B verify.py --offline --export examples
python3 -B audit.py examples
```

The [second reader](audit.py) decodes the exported maps and graphs. It rechecks the terminal words and every cube edge. A separate [integer flow calculation](flow.cpp) exhibits equal flow and cut values for all 108,331 entries of the 853 distinct graphs. It checks the equalities again and obtains rank 126 for every row modulo 65,537. These two checks use the same examples and different algorithms. Neither uses the private reference list.
