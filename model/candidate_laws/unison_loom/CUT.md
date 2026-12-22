# The electric reading and the information left to another home

**2a · Observer measurements, 2b · Agreement.** The [four-home comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/GATE.md)
in [Learn, Outputs 20](https://learn.floatingpragma.ai/book/outputs/chapter/20)
gives a small instance of the [finite stock bound](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(prop:finite-record-bound). Loom offers a second instrument for the varying
term. This is a supplementary analysis of the original [settlements](manifest.json).

[Lean proof](Cut.lean) · [Reader](cut.py) · [Results including shorter samples](cut.json)
· [Electric calibration](BALANCE.md)

## The same comparison supplies both quantities

In the order C–A–B–D the central homes A and B meet each other first,
then meet C and D respectively. C and D each see their inner neighbour first.
Use all such disjoint rows in each admitted write for which the outer
homes start single and exactly one inner home has a discrepancy. Label the
lower central address A. Write \(\delta=+1\) for a double and \(-1\) for a
vacancy. Let \(I_0\) indicate whether the discrepancy starts at A.

At **D's first contact** D reads two singles (far), sees B keep the
discrepancy, or receives it. C makes the corresponding comparison.
The first report at D leaves two possibilities at C. Each other report
leaves one. Let \(F\) equal one for far and zero otherwise. Each transfer
has an exact consequence for these reports, before any later appointments.

\[
 F=I_0+\delta f_{AB},\qquad
 \log \#\{\text{compatible C reports}\}=F\log 2.
\]

Here \(f_{AB}\) is A's own load gain in the central encounter. After this
encounter the discrepancy is on A's side exactly when D will see two singles.
The first equality is pathwise, including transfers of a vacancy. The Lean
proof enumerates all openings and split bits. The Python reader independently
verifies both ends and every location from the delivered journals.

**A second detector.** Keep the preparation and drop the outgoing load
tuple when forming the electric estimate. On that same AB seam take
the closing electric reading minus the average opening reading. Add
the two oriented opening loop corrections as in [the direct balance
test](BALANCE.md). Call this noisy result \(J\). Conditional on the contrast
and transfer history, its mean is \(f_{AB}\) by the central field equation
and zero-mean instrument errors. Even though the meter is read at the
end of the write, AB carries just that one transaction. Thus

\[
 M=E[I_0+\delta J]=P(D\text{ reports far})=q,\qquad K=M\log 2.
\]

This uses the common contact identity, both blocks' trace readings, and
the instrument convention. The electric measurement and the report share
the same underlying split.

## What stationarity gives

Write \(p=(q,b,d)\) for D's distribution. Two independent fair splits
give \(p_*=(1/2,1/4,1/4)\). For this report family,

\[
 H(p)+M\log 2=\log4-D_{\rm KL}(p\Vert p_*)\le\log4.
\]

Equality holds at the fair preparation. Along any two-sided smooth path
through it that preserves this measurement calibration and the report
alphabet, \(\dot H=-(\log2)\dot M\). The Lean theorems
**corrected**, **expected_log_count**, **ceiling**, **attained** and
**stationarity** separate the conditional mean premise, finite weighted
identity, bound and derivative. The Gaussian noise model and agreement
between the implementation and the mathematical operations are separate
inputs to that proof.

**A slope that can fail.** Tilt only the central split in one eligible
encounter by the likelihood factor \(1+tX\), where
\(X=\delta\,\mathrm{sign}(\mathrm{lo}-\mathrm{hi})\).
It is a fair sign given the prior history and equals \(2F-1\).
This variation keeps the outer splits and the pre-contact sampling
distribution fixed. It gives \(q(t)=(1+t)/2\). D's report therefore
predicts a derivative of \(K\) of \(+\log(2)/2\), and the entropy
derivative is its negative. The meter estimates the former by averaging
\(X(I_0+\delta J)\log 2\). A reference which keeps the opening indicator
and drops the central transfer has zero population slope. The Lean
theorem **tilt_derivative** takes conditional means on the finite outcomes.
We used the sign contrast on existing recordings. No entire settlement
was tilted and no biased law was run.

## What the settlements resolve

Receivers 0 and 79 or 319 can make the same comparison. In order C, A, B, D
the seats were (8, 7, 7, 9) on L1 and (103, 106, 108, 101) on L2.
The latter leaves an empirical gap of 0.00028 nats to the ceiling.
The ideal equality follows from the fair split, regardless of sample counts.

| Sample | Eligible | D contrast | Meter contrast ± SE | Opening alone |
|---|---:|---:|---:|---:|
| L1 | 31 | 0.335 | 0.562 ± 0.315 | −0.022 |
| L2 | 418 | 0.347 | 0.320 ± 0.085 | −0.030 |
| L2 without L2-6093 | 248 | 0.355 | 0.107 ± 0.111 | −0.006 |

These are one-contact score averages in nats. D's contrast equals
the observed mean \(F\log2\) because \(XF=F\). The errors describe
detector noise conditional on the recorded contrasts. For signed
meter weights \(w=X\delta\) on selected edges, zero elsewhere,
the summed variance before rescaling is
\((2\|w\|^2+(13/25)\|wB\|^2)/s\) with the [oriented matrix B](balance.py).
This counts a shared noisy loop once. Selection and the natural stop
use no such errors. The errors cover no variation across initializations.
Other checks on the same runs supply no additional independent trials.

The L2 contrast differs from the opening-only prediction by 4.10 model
standard errors. Removing the longest sphere leaves only 1.01 and a
2.24-error shortfall against D. **The smaller panel is inconclusive.**
Even on all L2 data the unweighted meter mean 0.379 ± 0.085 cannot
distinguish the opening-only 0.355. The signed comparison matters.

## What the Einstein premise still needs

The log multiplicity depends on D's choice of report. Keeping only
receipt versus no receipt changes the multiplicities to one and three.
A rim carrying a fixed area per contact also has zero derivative here.
The experiment supplies an operational derivative for one coarse
record. To use [fixed-volume stationarity](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
for gravity requires an independent proper rim and volume comparison
on this same family with \(\eta\dot A=\dot M\log2\). It also needs
the corresponding modular stress reading and the [ten-frame
comparison](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean).
None of those follows by calling the meter an area.
