# Which generator can give the nine readings?

**An electric command on one elementary pattern fails. A hypercharge command passes the nine-value test.** Both statements concern the [five-level code](../../../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1026). Whether an actual product's phase equals the [collective reading](README.md) is an open premise. The register counts are measured. Their conversion into one complex phase per product is a proposed interpretation.

## 2a · An exclusion independent of the electron unit

Let a common electric exposure assign a sharp phase $e^{i(\phi+\lambda Q)}$ to a single elementary charge. Allow any common exposure and offset. For a five-level pattern with $a$ occupied colour levels and lower weak occupation $e$, $3Q=a-3e$. The range is exactly $-3,\ldots,3$. Including the conjugate of each member of the [odd family](../../../../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L912), repeating the family or adding a neutral photon produces no further charges.

The nine measured residues would require all ninth roots of unity. Any seven sharp phases miss some target by **at least 1/18 turn**. Open arcs of that radius about distinct targets are disjoint. This bound is attained with a phase step of 1/6 turn per unit of $3Q$. For a normalized expectation of a unitary on any mixture or coherent state of that roster, each phase reading lies in the convex hull of the same seven points. On the missed target direction its projection is at most $\cos(\pi/9)$, about 0.939693. Testing this gap requires an independent calibration of the complex gain and visibility. Composites, additional internal responses, source-specific apparatus phases or a detector reading the guide lie outside the exclusion.

## Which cube root survives a calibrated coarse turn?

Suppose further that one command in $S(U(3)\times U(2))$ acts as a scalar on colour, that its cube acts by one full electric-unit turn on the five levels, and that phases are relative to a fixed blank. Put $\zeta=\exp(2\pi i/9)$. After diagonalizing the weak block, write the five eigenvalues as $\zeta$ raised to $c,c,c,u,d$. Cubing and taking the determinant give
$$
c\in\{1,4,7\},\quad u,d\in\{0,3,6\},\quad 3c+u+d=0\pmod9.
$$
For each $c$, the weak exponents are either 0 and 6 in some order or 3 and 3. The possible exterior phases are $ac+bu+ed$ modulo nine with $0\le a\le3$ and $b,e\in\{0,1\}$.

| Colour exponent | Missing digits for weak exponents 0 and 6 | Missing digits for 3 and 3 |
|---:|---:|---:|
| 1 | 4, 5 | none |
| 4 | 2, 7 | none |
| 7 | 1, 8 | none |

The three readings 1, 4, 7 suffice. On each common-catch menu the calibrations only permute these three. Therefore **both weak levels must turn together** under these hypotheses. The surviving command is multiplication by $\exp(-2\pi i\,6Y/9)$ up to a colour-centre factor, since $6Y$ has level weights $(2,2,2,-3,-3)$. This determines the displayed finite action up to that factor. A continuous generator and which pattern was present require other measurements. Odd fillings alone never cover all nine for the allowed scalar colour actions. The sufficiency statement includes their conjugates. If colour can split, exponents $(1,4,7,0,6)$ already realize all nine on odd fillings with unequal weak phases. [Exact enumeration](code.py) · [Finite Lean check](Roots.lean)

## A test which distinguishes the two commands

The [weak determinant comparison](../../../../../../openwave/charge/determinant_sweep/README.md) takes a registered lower weak component relative to the determinant of the weak pair. With the electric ordering $(u,d)=(0,6)$, the lower phase agrees with the determinant. With $(3,3)$ the lower phase relative to the determinant is **−1/3 turn**. The same determinant phase appears in both. The discrimination can use a single registered comparison.

For the existing [31–32 chamber](../chamber/README.md), Ada at credit 25,405 and Bea at 51,546 already distinguish these *directly loaded standards*. The paired work channels give $(-255.999705,0)$ and $(128.000015,-221.701524)$, each channel calibrated within 0.003974 chamber units. The [checker](code.py) replays the received words. The required physical experiment must bring a qualified weak component and its determinant reference to those channels through the same command, keeping the loader and reference fixed. The chamber has no such input from the caught Level 5 flights. This is an instrument sensitivity check.

Run `python3 -IBS code.py` here. From the repository's Lean directory run `lake env lean -DwarningAsError=true ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/charge/ordinary_source/phase_subdivision/common_catch/Roots.lean`.
