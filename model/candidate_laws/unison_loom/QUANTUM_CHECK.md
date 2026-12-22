# Which quantum description fits Loom's records?

**2a · Observer measurements.** The hands admit an exact finite quantum
circuit controlled by the classical repair and link records. In the
first active write the measured signs distinguish this circuit from
one that erases coherence between its two blocks. A classical
stochastic calculation gives the same probabilities as the full
circuit. The opening electric reports constrain a separate proposal,
identifying their signal with a canonical quantum field in its quiet
state. The direct identification fails for the ideal Loom law at
the specified detector noise.

[Calculation](quantum_check.py) · [Eight results and receipts](quantum_check.json)
· [Checks](test_quantum_check.py) · [Settlements](manifest.json)

Use all eight unlaunched Loom settlements. Homes 0 and 79 or 319
receive matching active records. Count each physical seam once.
The comparisons are retrospective. The first write precedes any
selection by later hand signs or detector readings. The shorter L2
panel omits L2-6093 by length. Loom is a candidate. The final law
remains open.

## A finite quantum instrument for the hands

Give each home a five-dimensional system. Start it in
\(r=(e_0+e_3)/\sqrt2\). Conditional on the transactions and opening
differences, [Loom](law.py) applies its relative phase to the doublet
and then the ordered local turns \(R\otimes R^\dagger\). On a moving
odd pair apply \((U^\dagger\otimes U)\,\mathrm{SWAP}\) after the turns,
using the opening link from the lower to the higher home. Other pairs
keep their own hands. The turn and link coincide at the first write.

At a triggered home u, let \(P_+\) project on
\((e_0+i^{u\bmod 2}e_3)/\sqrt2\),
and take \(P_-=I-P_+\). For outcome a use the operators
\[
 K_{aj}=|r\rangle\langle j|P_a,\qquad j=0,\ldots,4 .
\]
They obey \(\sum_{a,j}K_{aj}^\dagger K_{aj}=I\). Summing over j
gives the outcome probability \(\operatorname{tr}(P_a\rho)\)
and prepares r again. This combines a sharp test with a destructive
reset. The continuing hand retains no state within the minus subspace.
During final delivery the [local rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py)
advances the phase on the active homes and tests the sealing ones.

These operations preserve product inputs on each conditional history.
The local Born probabilities thus give the whole hand law by induction.
For the remaining reports, use the classical conditional distributions
of the [field detector](READER.md). For example, draw the opening
difference and average independently, add the electric mean to the
average and recover both reports. The difference determines the
split, while the predicted link and electric values give Gaussian
means for the trace and closing channels. Attach the resulting
reports to the [versioned journals](../../archived_laws/unison/versions.py). This
constructs a joint law for any finite prefix. It uses classical real
variables and histories alongside the finite hand space. It does
not establish a finite dimension for the complete memory.

For the first write the calculation propagates density matrices
using the delivered differences and contact words. Compare a control
that zeros the two off-diagonal blocks before each read. The score is
the observed sum of log probabilities in nats for the coherent circuit
minus the same sum for the control.

| Panel | Signs | Plus observed | Plus expected | Brier score | Dephased Brier score | Log gain |
|---|---:|---:|---:|---:|---:|---:|
| L1 | 172 | 59 | 57.12 | 0.132 | 0.199 | 29.67 |
| L2 | 623 | 195 | 188.35 | 0.137 | 0.196 | 93.06 |
| L2 without longest | 454 | 136 | 135.43 | 0.136 | 0.189 | 61.41 |

Each settlement favours retaining the interference term. This tests
a particular change of probabilities. Tracking the local amplitudes
classically and sampling each sign gives identical predictions.
See also the [longer carriage comparison](RESULTS.md).

## How much opening variance could the meter hide?

At opening, the central electric value is \(e=\Im\operatorname{tr}_3 E\).
Assume the two ends report e with independent additive Gaussian errors
of variance six. Their average M has error variance three and their
half-difference has variance three. Loom sets the opening e to zero.
The L2 mean squares of these two reports are 2.93889 and 2.96658.
For all 1,920 averages, \(\sum M^2/3=1880.89\), with upper tail
0.734 under the zero-signal prediction.

Test a centred Gaussian contribution independent of the errors, with
variance \(v g_j\) in each independent coordinate j. In n coordinates
\[
 T(v)=\sum_j M_j^2/(3+v g_j)\sim\chi^2_n .
\]
The one-sided 95% upper limit solves \(T(v)=\chi^2_{n,0.05}\),
clipped at zero. For equal gains this gives
\(\max(0,\sum_j M_j^2/\chi^2_{n,0.05}-3)\). The limits below apply
separately to the stated covariance shapes.

* **Independent seams.** Take all averages and \(g_j=1\). This checks
  equal extra variance on each seam. Independent seam noise in the
  field would generally violate source-free Gauss balance.
* **Circulations.** Project onto the kernel of the [home divergence](BALANCE.md).
  Use equal extra variance on each orthonormal mode. The central
  component is invariant under transport. For \(n_h\) connected homes
  and \(n_s\) seams there are \(n_s-n_h+1\) such directions.
* **Quiet field.** Assume the specific electric covariance below on
  these same modes. Here the fitted scale v is the action parameter
  \(\kappa\) in the given normalization.

| Panel | Seams | Circulations | Extra variance per independent seam | Extra variance per circulation | Quiet κ |
|---|---:|---:|---:|---:|---:|
| L1 | 480 | 164 | 0.46462 | 0.11199 | 0.01463 |
| L2 | 1,920 | 644 | 0.10169 | 0.10371 | 0.01291 |
| L2 without longest | 1,440 | 483 | 0.19910 | 0.22695 | 0.02831 |

Limits are rounded up. The data leave small positive variances
possible. The subtraction relies on the detector calibration and
independence. A change of gain, correlated noise or a different
measurement coupling needs its own test.

## The specific quiet-field hypothesis

Use the [screen paper's finite oscillator formula](../../../paper/screen_microphysics_and_observer_synchronization.tex#L1074)
in the central direction of the [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L965).
Let C be the oriented seam by face incidence and A the diagonal of
face lengths divided by six. Write \(C A^{-1/2}=U d V^T\) on its
positive singular values. The columns of U span the circulation
space. Reversing any face changes a column sign and leaves the
electric covariance unchanged.

With \(E^{\rm cen}=C\varphi\) in a unit central direction, the jth
seam mode is \(d_j x_j\). The quiet variance of \(x_j\) is
\(\kappa/[2d_j\sqrt{1-h^2d_j^2/4}]\), with \(h=1/3\).
Loom uses \(-\operatorname{tr}(XZ)/5\), for which
\(Y=i\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2)\) has squared norm
\(1/6\) and \(\Im\operatorname{tr}_3 Y=1\). Thus the reported e is
\(\sqrt6\) times the normalized central coordinate. This gives
\[
 g_j=3d_j/\sqrt{1-h^2d_j^2/4}.
\]
The L2 statistic at \(\kappa=1\) is 173.81 on 644 degrees of freedom.
The unit choice is a diagnostic. No physical action unit was measured.

**An exact limit on the identification.** For the ideal law, M has
exactly the variance of its independent read noise. Under the stated
additive reading the intrinsic electric variance therefore vanishes,
including on every circulation. In the linear canonical theory any
nonzero mode with \([x_j,p_j]=i\kappa\) and finite conjugate variance
requires \(\operatorname{Var}(x_j)\operatorname{Var}(p_j)\ge\kappa^2/4\).
This excludes the direct opening identification at positive κ.
The obstruction concerns the assumed measurement of a canonical
electric signal. A compact group rotor can have sharp electric
momentum and periodic link observables. It has no globally canonical
self-adjoint angle satisfying these hypotheses in that eigenstate.

The [patch continuum theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1012)
requires a quiet canonical preparation, linear evolution and refinement
away from exceptional corners. Loom's order-one opening turns and
sourced nonlinear evolution do not supply those hypotheses. An
effective quantum field on another menu of calibrated observables
would require its own correspondence to those records.

~~~sh
python -B -m model.candidate_laws.unison_loom.quantum_check
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_quantum_check.py
~~~
