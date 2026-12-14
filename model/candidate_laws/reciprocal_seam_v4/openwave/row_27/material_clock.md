# Two messages through the same material

**Observers 288 and 291 can each change the other's answer twice on a single release.** After seven visits the first change in either hit probability is about −.00009014. At the second comparison it is below −.000226 for every even separation of at least eight counts. These are differences of frequencies across repeated trials. An individual answer need not reveal the sender's choice.

[Protocol](material_clock.py) · [Receipt](material_clock.json) · [Checks](test_material_clock.py) · [Keeping the total score](pulse_balance.md) · [Clock inequality](EchoDepth.lean)

## 2a · What the two observers record

Use the [Level 4 guide](../row_26/six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. Number 288–291–290–481–483–480 from 0. A serves 12,34 and B serves 01,23,45. Start just before A. Count continuing records including waits, keep the exterior fixed and every contact live. The common electric phase cancels.

Use the [weak central source](echo_depth.md). Write |j⟩ for colour 2 at j among five colour 1s and J for reversal on these six words, zero on the other words. The comparison is ρ(t) = I/729 − tJ/6 at t = 1/128. It is positive for |t| ≤ 2/243. Before probing, each matching preserves it. The longitudinal score changes by t/3 from the uniform reference with unchanged sweep-mean pressure. Every single-holder colour frequency agrees with the reference.

1. At count zero each sender independently chooses a fair sign and applies the corresponding [±π/6 phase](port_pulse.md) to colour 2 at its own site. After seven visits each records a weak bit b = ±1. For the local colour-2 projector P the operator for b is (I+bε(2P−I))/√(2(1+ε²)), ε=1/8. A hit means +1.
2. Continue the same material. At even count K ≥ 8 repeat with fresh signs. After seven more visits each records a **sharp** colour-2 hit or miss. The gap K is between sends. Addressing, port alignment, weak instruments and the appointment windows are supplied. There is no replacement, storage or restoration of the colours.
3. For each direction compare the receiver's hit frequency on the remote plus setting minus that on minus. Average over its own setting. Pool all earlier settings and replies for the second comparison. Keep every trial. The receipt lists 288 to 291 first. Entries labelled slopes are coefficients per t, and the case contrasts include t. Both use units of 10⁻¹².

| K | Second change at 291 | Second change at 288 |
|---:|---:|---:|
| 8 | −.00030742 | −.00031882 |
| 64 | −.00032487 | −.00032839 |
| 2,780 | −.00032799 | −.00033928 |
| 13,944 | −.00031803 | −.00032536 |

These gaps are test settings on the Level 4 release. An error below .000045 per raw probability preserves both signs in the first and second tests. This is a resolution requirement. No such sample size or elapsed history is inferred from the archive.

## 1 · Transfer and disturbance

For a sharp hit at j after n free turns U following the pulses, the remote sign contrast from i is

    t Im(U[j,i] conjugate(U[j,5−i])) / 3.

Only the two entries joining i and its mirror contribute. The other phase leaves both alone. At counts 0–3 both contrasts vanish. At count 4 only 291 to 288 gives t/48. At count 5 both give t/48. At count 6 only 291 to 288 gives −3t/64. At seven both give −3t/64. The test verifies these products with integer numerators. Seven is a common readout choice. Earlier nonzero answers show why it cannot be interpreted as a first flight time. Reversing t reverses the contrasts. Removing the mirror coherence makes both pooled signals vanish.

The weak hit multiplies the sharp contrast by G=2ε/(1+ε²)=16/65. At seven the unprobed score change therefore equals −64 times the first contrast divided by 9G **within this preparation family**. The subsequent material has changed. In this protocol the pooled total score slope immediately after the first read is .332653798723 instead of 1/3. The [balanced comparison](pulse_balance.md) preserves the pooled total at that read and tests the change of local profile separately.

For either second direction let H be the plus-minus difference of pulled-back sharp effects on the six words. At seven visits the sender weight in the receiver's row is p=10/128. The two normalized rows differ in one phase by π/3, giving squared overlap 1−p(1−p). The difference of their projectors has trace norm 2√(p(1−p))=√295/32, also for either choice of the receiver's own phase.

Averaging the first signs multiplies the affected mirror coherences by √3/2. Their pairs are disjoint. Each pooled weak meter suppresses the off-block terms of its local projector by a fraction h=2ε²/(1+ε²). Removing the diagonal blocks of a Hermitian matrix costs at most its operator norm, by subtracting its conjugate by 2P−I and halving. Each pooled meter is a contraction and the uniform background stays fixed. Free visits preserve the operator norm and the unprobed reference. Thus just before the second send the distance from ρ(t) is at most

    |t| (1−√3/2+2h)/6.

Multiplying by the trace norm of H bounds the contrast error. The sign stays opposite to t and the magnitude exceeds .029 |t| at every allowed K.

### What if the first answers are retained separately?

The [branch check](test_material_clock.py) uses a **different instrument**. Keep both first sign choices. Independently at each site apply that first phase with probability 1/4, otherwise do nothing. Hide the firing draws. Use ε=1/65536 on the first read and always fire at the second. At |t|=1/128 the first contrast magnitude exceeds 2.7×10⁻⁹, so this version needs much higher precision. For **each** pair of reported signs and weak answers the second contrast magnitude exceeds .000153 with the same sign as above. The bound averages the unreported draws before conditioning.

Indeed the sign-conditioned pulse mixture changes each affected mirror block by at most |t|·.518/24 in operator norm, since |exp(iπ/6)−1|<.518. This costs at most .537 times that amount in the second contrast. Write D for the positive product of the two weak operators divided by the square root of the branch probability. Its eigenvalues lie in [1/B,B] with B=((1+ε)/(1−ε))². For the normalized incident preparation X,

    ‖DXD−X‖₁ ≤ (B−1)(B+1) = B²−1 < .000123.

This follows by expanding (D−I)XD + X(D−I). The full difference of two hit effects has operator norm at most one, so the last error includes disturbance of all 729 words. The tracial part cannot simply be dropped after conditioning.

As a separate control prepare just the six words with (I∓aJ)/6, a=243/256, and use ε=1/128 with the same firing lottery. Here the operator-norm error is bounded by [a·.518/4+(1+a)(B²−1)]/6. Multiplying by .537 leaves a second contrast above .022 in magnitude. The test also propagates every reported branch for three gaps. This stronger preparation supplies a different source.

## 2b · A clock constraint from two windows

Require the free choices to be causal influences with no other route to the receivers. Suppose one static reconstruction assigns positive intervals u and v per count to 288 and 291, with respective first send times 0 and e in that description. Require the send and read operations to fit within the seven counts of each local window and no extra pauses. The same assignment must hold across settings and histories used to estimate the two contrasts. Influence in both directions requires

    −7v ≤ e ≤ 7u,       −7v ≤ e+K(v−u) ≤ 7u.

Subtracting gives K |v−u| ≤ 7(u+v). The [finite proof](EchoDepth.lean) with separation K/7 bounds v/u between (K−7)/(K+7) and its reciprocal. At K=13,944 the upper endpoint is 13951/13937. Arbitrary delays or history-dependent rates would invalidate this inference.

The comparison establishes statistical influence through the material. The [confirmed-tag test](score_clock_link.md) answers a separate question about decoding individual deliveries. Neither the bound nor the scheduled visits calibrate proper duration per record. A gravitational reading still needs that calibration, a common geometry and an identified light signal on the same source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.material_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_material_clock"
~~~
