# Relative winding from two distant native comparisons

Two simulated laboratories can tell whether two independently prepared textures have equal or opposite winding by comparing their local SWAP signs. A shared comparison of two real, unfiltered level-13 material returns supplies the reference. Each half alone is insensitive to the winding sign. A separately introduced electric reporter can transduce the joint sign into a regional deposit. Reversing the reporter wiring reverses that deposit. The winding textures themselves give zero regional electric impulse. The local grade for **OW-01 remains Partial**, with a **HOLD** for a full-credit request. [Literal criterion and earlier review](../submission/CLAUSES.md) · [Design history and controls](DESIGN.md)

## What the observers compared

The 84-booking archived material-return word rotates the original real, sector-zero labels at ports 0 and 5. A sharp cross comparison on seam (0,5) returns either sign. Both pure-donor self signs are positive. Negative heralds occur on approximately 41.5% of unfiltered starts and trigger the registered common turn. A separately prepared copy of the 90-booking winding texture occupies each detector’s own socket, at ports 1 and 4 respectively. The four hand assignments use the positive release and its conjugate with measured winding +1 and −1. The probes are address-specific and share a declared real frame. Every admitted or refused sign, the fresh self signs and every original start enter the count bank. The texture sign combinations and common real frame belong to the preparation. [Previously resolved winding](../retained_winding/README.md) · [Public source hashes, rays and booked turns](results.json)

For distant signs \(s,t\in\{-1,1\}\) the table reports the mean of \(st\) on the two equal-hand preparations minus its mean on the two opposite-hand preparations. Each lab used 16,777,216 simulated starts per setting. The simultaneous 99% half-width is 0.002415 for all starts and at most 0.003751 for the negative-herald cohorts.

| Signed comparison | Lab A | Lab B |
| --- | ---: | ---: |
| Native, every initial herald included | −0.080585 | −0.081050 |
| Native, only negative initial herald | −0.213250 | −0.213509 |
| Native, only positive initial herald | +0.013347 | +0.012799 |
| Both sharp outcomes kept, triggered turn parked, every start | +0.000140 | +0.000264 |
| Independently released halves with the same one-site marginals, every start | −0.000424 | +0.000086 |
| Right texture hand randomized independently, every start | −0.000147 | −0.000111 |

A real relay with joint density \(R\) gives the two cross-sign product moment \(\operatorname{Tr}[R(T_h\otimes V_k)]\) for fresh probe stocks \(T_h,V_k\). The two cross comparisons commute because their pairs are disjoint. The first posted rotation acts only on its own endpoints. Write \(T_h=X+ihY\) with \(X\) real symmetric and \(Y\) real antisymmetric, and likewise \(V_k=Z+ikW\). Terms with one imaginary part have zero trace against the real symmetric relay. The contrast is therefore \(-2\operatorname{Tr}[R(Y\otimes W)]\). It vanishes on a mixture of products of *real* local preparations. The measured term establishes a relational observable, accessible even without selecting a herald. Under any real native instrument at zero quadrupole, a real starting state stays real in each nonempty recorded branch by composition of real Kraus operators and normalization. Such a preparation cannot conditionally supply a distinguished local circular ray. Simultaneous conjugation of both texture hands leaves the records unchanged. [Numerical banks](counts.json) · [Conditional counts and intervals](summary.json)

## Can the electric meter read the sign?

A fresh sector-one marker starts at port 2. Its native comparison takes place at port 3 when the sign product is positive and at port 6 otherwise. The target meter is at port 3. The complement collects all other ports. Under inverted wiring the destinations exchange. With the fixed booking the reporter always contacts port 3. All four reporter outcomes, consisting of a cross sign and a moved or retained marker, have probability one quarter. A deposit of one marked unit occupies two calibrated momentum bins. The zero, one-mark and two half-strength standards gave respectively (0,0), (2,0) and (1,1) bins on every start. Half-strength here describes an external calibration.

| Equal-minus-opposite target deposit, marked units | Lab A | Lab B |
| --- | ---: | ---: |
| Forward sign wiring | −0.020193 | −0.020399 |
| Inverted sign wiring | +0.019987 | +0.020247 |
| Fixed booking | +0.000145 | +0.000083 |

The simultaneous 99% half-width on each difference is 0.001208 marked units. Forward feedback gives mean target occupation \((1+\langle st\rangle)/4\), with the opposite sign for inverted wiring. Thus a separately sourced electric report responds quantitatively to the measured relative hand. Its polarity depends on the feedback. [Complete reporter counts per original sign word](reporter_counts.json)

There is an exact obstruction for the native fixed scheduler. For a sector-word effect \(f\), the two endpoint turns commute with \(f\), and the sector projection leaves it fixed. Summing over the recorded cross signs gives the Heisenberg effect \((f+S f S)/2\), where \(S\) swaps the two addressed stocks. This is again a sector-word effect. Composing the steps implies identical electric sector reports for any two preparations with the same sector populations on **every fixed booking schedule**, including preparations with reporter markers. A scheduler conditioned on the two remote comparison signs can use information beyond those populations. The fixed/inverted comparisons isolate exactly this dependence. A conserved signed electric unit and the obstruction to fractional daughters on the winding source remain open. [Finite identities in Lean](RelationalReadout.lean)

## Reproduce the readout

Copy `headline.py`, `results.json`, `counts.json`, `reporter_counts.json` and `summary.json` together and run `python3 -I -B headline.py` in that directory. The script reconstructs the two-station moments from the initial local return rays and calibrations, compares them with the raw counts, sums the gated electric records and checks the simultaneous bounds. Each estimate uses its original or conditional observed denominator. The allocation of 1,024 Hoeffding bounds covers the individual moments, herald frequencies and reporter checks. The development seeds and the order of the two studies are recorded in the [design](DESIGN.md).

From the RER root, the two complete source replays run with

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.relational_charge.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.relational_charge.reporter
~~~

The scientific producers are [measure.py](measure.py) and [reporter.py](reporter.py). From `Lean/`, run `lake env lean ../model/candidate_laws/mamenas_visser/openwave/row_01/relational_charge/RelationalReadout.lean` to check the algebraic identities.
