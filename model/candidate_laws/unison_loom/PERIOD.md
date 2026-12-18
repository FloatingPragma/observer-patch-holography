# One port period and the six-element kernel

**1 · Reversible response and 2a · Observer measurements.** This is a
calibration cycle in one parameter, with a direct check on all eight
Loom openings. The [spatial sweep](SWEEP.md) is a separate experiment.

[Lean period arithmetic](Period.lean) · [Recorded scores](period.json) · [Reader](period.py) · [Checks](test_sweep.py)
· [Gauge theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L374)

## What an observer can distinguish

On an oriented edge the admitted opening comparison sets
\(t=\pm\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\). Its port has
\(H=P-Q\), where P and Q are orthogonal rank-one projectors in
the triplet and doublet. Thus
\[
 U(t)=I+(e^{it}-1)P+(e^{-it}-1)Q,\qquad
 \det U_3(t)=e^{it},\quad\det U_2(t)=e^{-it}.
\]
At a ring choose its last traversal in the order used for the
detector. Conditional on the earlier turns in the ring, the complex
trace means are \(a_3+b_3e^{it}\) and \(a_2+b_2e^{-it}\).
The coefficients come from the other edges only. If either \(b\)
is nonzero, the least positive period of this response is exactly
\(2\pi\). Near identity on the other edges both coefficients are
near one. These contexts lie in the support of the opening law.
The stronger [matrix separation test](SWEEP.md) works even for
comparing two possible matrices at the last edge.

The comparison holds the frame and other turns fixed. The recorded
setting itself is known. A full turn restores the response, without
making two different recorded settings identical. Restricting an
angle to one sign to keep the comparator winner fixed still allows
an open set and periodic repetitions in that half-line.

## A finite check on actual opening records

For each home ring use the **first admitted write**, with no trajectory
fit or source replay. Withhold the two complex readings and score
against changing the last turn in that ring's response by a multiplier
or an offset. Each noisy detector enters once. The alternatives test
conditional predictions for individual rings. Some last edges are
shared, so they need not constitute a consistent alternative law on
the entire sphere. Condition on the full set of contrast readings.
The last edge's amplitude never vanished. The smallest predicted
coefficient magnitude across both blocks was 0.064 on L1 and 0.048
on L2.

| Change in last turn | L1 gain, 168 rings | L2 gain, 648 rings |
|---|---:|---:|
| Reversal | 65.45 | 203.92 |
| Omit turn | 29.11 | 76.13 |
| Divide by 6 | 21.10 | 54.03 |
| Divide by 3 | 13.64 | 34.44 |
| Divide by 2 | 7.34 | 18.39 |
| Double | 34.10 | 104.05 |
| Triple | 68.52 | 238.22 |
| Multiply by 6 | 65.16 | 278.44 |
| Add half a turn | 141.22 | 533.21 |
| Add a full turn | 0 | 0 |

Gains are nominal minus alternative log scores in nats. At L2 the
half-frequency comparison has conditional mean 25.57 and standard
deviation 7.15 under the nominal model. A full turn gives zero by
identity at every noise level. The scores are supplementary and
reuse the opening reports from the determinant check. They test
several wrong frequencies. Exact periodicity follows from the
response law and detector, beyond what finite sampling could prove.
All four covering theories acting through the code predict the same
nominal frequency.

## The lift of this particular cycle

In the [paper's representation](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L646)
write
\[
 z=e^{it/6},\qquad A=e^{-it/3}U_3(t),\qquad B=e^{it/2}U_2(t).
\]
Both special-unitary determinants are one. Projection by
\(\Psi(A,B,z)=\mathrm{diag}(z^2A,z^{-3}B)\) gives precisely
the detector operation above. This lift starts at identity and
ends at \(h=(e^{-2\pi i/3}I_3,-I_2,e^{i\pi/3})\) after a full
positive turn. It is unique among continuous lifts from identity
because the ratio of any two lifts lies in a finite discrete kernel.
Even exact composition into six equal subpulses suffices for
uniqueness among one-parameter homomorphisms, since the ratio at the
endpoint is the sixth power of the central ratio at one subpulse.

Hence a single operational port period already generates the entire
six-element kernel of the covering map. The least number of such
periods that closes in the order-k quotient upstairs is \(6/k\).
An additional period that has no effect on any permitted comparison
is redundant for a faithful effective description on this interface.
No evidence about an inaccessible lift is needed to discard that
redundancy.

For six oriented axes choose one representative port on each. Winding
the calibration angle \(x_i\) times on axis i contributes \(h^{x_i}\).
The lifts multiply to \(h^{\sum_i x_i}\). The kernel consists of the
balanced lattice plus the diagonal. Indeed if the sum is \(6m\),
subtract \(m(1,1,1,1,1,1)\) to get zero sum. Conversely either part
has total zero modulo six. The endpoint label reverses on reversing
the path. This realizes the [six-axis arithmetic](../../../Lean/Screen/Z6Exact.lean)
for calibration loops. The [tensor convention](../../../Lean/Screen/Z6Descent.lean)
uses the complex conjugate colour label. Reversing an angle path is
distinct from driving the antipodal port with the same positive angle.

**Where the conclusion stops.** These calibration circles vary a
response parameter. The physical premise in the [Lean status theorem](../../../Lean/Screen/SMStructureAdequacySurface.lean#L449)
asks for a class of actual carrier loops on the same source and more
global data. The correspondence between these circles and spatial
deformations through the sphere has not been derived. Replacing one
by the other would assume the disputed step.
