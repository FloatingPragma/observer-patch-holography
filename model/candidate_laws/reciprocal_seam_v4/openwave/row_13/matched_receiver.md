# A second contact pays for a separation attempt

**A second pair can transfer measurable work into the mobile guide and raise its probability of separating. The change in the guide’s conserved duration price alone cannot predict even the direction of this transfer.** Two weaker pulses give exactly the same conserved price distribution and split counts, yet one takes work from the pair and the other returns it.

Use the [mobile N and P guides](../row_14/mobile_charge.md) with the [same two low lines and split detector](slot_floor.md). The receiver is a separate, supplied two-holder contact. Both use the registered v4 generators. The coherent coupling between them is an experimental operation, supplied outside free motion. All these readings are simulated.

[Independent readings](matched_receiver.json) · [Calculation](matched_receiver.py) · [Checks](test_matched_receiver.py) · [Earlier sign test without a receiver](../row_15/nine_cycle.md)

## One local exchange

The path from holder 1557806147 to 1557806862 comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the same parked companion, fixed exterior, writes and priorities. Use the boundary just before matching C (links 4, 8, 0) after two matched records or any whole number of sweeps later. Each charge label here denotes a supplied inventory.

On the right end link 8 between 1557806850 and 1557806862, consider the two orientations of a colour and lower, CL and LC. Their prefix flux must be +2 in thirds with zero on the far right. The internal cut is +3 or −1. Prepare a replica contact R with those same boundaries, in orientation CL. On either pair the [active generator](../../SPEC.md#the-local-comparison) is

    H = (g + 5/108) I + δ Z − g X,    g = π/4,    δ = 4/108,

where Z is +1 on CL and −1 on LC. X swaps the orientation and updates the cut.

Exchange just the orientation between the end and R whenever the end contains this pair. Leave all other cases alone. This involution V moves no stock between guides and keeps each colour with its own guide. The eligibility condition is preserved by the matching. The other exchanges are disjoint and every other cut is unchanged. Thus V commutes with the sum of the two active generators, as the script checks on all 25,200 coordinates per charge. With the coupling absent before and after, use

    V(t) = exp[−it(I−V)].

This implies opposite active changes on the two systems. **Measure them separately.** Nothing in that identity forces their size or sign. The cost of constructing the coupler, maintaining the boundaries or preparing the receiver has no separate calibration here.

## Read R from sharp positions

Let pⱼ be the LC frequency after j further visits of the isolated receiver, on separate copies. Calibrate with a blank CL preparation, obtaining b = .499761431 and v = .997778109 after one and two visits. The mean active loss W of the receiver, positive into the guide, is

    k = v/(2b) − 1,          A = δ/(1−k−2b),
    W = A (p₀ + p₂ − 2k p₁ − 2b).

Indeed for ω² = δ² + g² the blank gives b = g² sin²ω/ω² and k = cos(2ω). The component of Z parallel to H minus its scalar is δ(δ Z−g X)/ω². Its orthogonal part rotates by 2ω per visit, so Z₀ + Z₂ − 2k Z₁ keeps only 2(1−k) times that parallel component. Substitute ⟨Zⱼ⟩ = 1−2pⱼ. This also works for a mixed receiver correlated with the guide. No guide price enters the inversion. The blank frequencies alone are invariant under δ → −δ. The specified orientation and δ = +4/108 supply the sign and unit.

## Whole exchange, t = π/2

The [split question S](singlet_cuts.md#an-extra-question-for-the-holders) accepts any contiguous division into two nonempty colour singlets. Whenever R answers LC immediately after exchange, the guide ends in CL. The last lower then stands alone, leaving the entire colour singlet on its left. Some of these trials could have passed S already. Compare S on separate undisturbed launches. **All attempts count**, even when the terminal pair was ineligible.

| Lower bound over both low lines, every superposition and every mixture | N | P |
|---|---:|---:|
| Immediate LC frequency on R | .111 | .100 |
| Increase in S frequency | .089 | .080 |
| W from the three receiver frequencies | .104 | .081 |
| Immediate active gain on the guide | .106 | .084 |
| Active gain relative to blank at the next C | .197 | .174 |
| Increase of the conserved duration mean F | .073 | .033 |

The two immediate energy bounds allow different measurement errors. On separate launches measure the guide’s nine cut squares summed and divided by 108 and each active odd frequency times π/2. Compare with blank launches at C, D, A, B, C. Each visit preserves its own generator, so successive differences of these contrasts give the additional [switch work](cycle_work.md). The final active change includes all four switches. One continuing record sets the angular work unit. F measures the response over four records and omits the same constant parked contribution on both arms.

For F compare a full copy of the outgoing guide against each calibrated line separately. Twice the even rate minus one gives the line weight. Apply the [full-inventory bounds](slot_floor.md) to the outgoing weights. On N use the [line-specific lower prices](steady_floor.json) 3.005 and 3.068 with all remaining prices above 3.395. On P use 3.123, 3.204 and 3.218 with all remaining prices above 3.370. Subtract the incoming upper prices 3.007 and 3.069 on N, 3.125 and 3.206 on P with their actual input weights. This bound needs no prediction of R.

## A sign control with the same separation rate

On line 1 try opposite angles. All other settings stay fixed.

| Guide | t | Increase in S | Receiver loss W | Guide contrast at next C |
|---|---|---:|---:|---:|
| N | +π/16 | .004372 | −.005148 | +.007661 |
| N | −π/16 | .004372 | +.016178 | +.012948 |
| P | +π/16 | .006685 | −.003663 | +.007391 |
| P | −π/16 | .006685 | +.019763 | +.017490 |

For incoming column x write z for its part ending LC and u for z exchanged on link 8. With α = i exp(−it) sin t the two outgoing columns in receiver order are

    x − α z,    α u.

S preserves terminal orientations and accepts u. Its increase is sin²t times the squared norm of (I−S)z. This even dependence on t also holds for the change in the mean of **every function of F** when x is a price eigenline. Expand the two columns against the function. The cross term with x uses only its real eigenvalue times the squared norm of z, and Re α = |α|² = sin²t. Thus even the whole spectral histogram of F cannot recover the observed sign. This argument does not apply to the histogram of a single sweep’s duration response. The receiver retains interference between orientations. A coherent combination of initial lines can also distinguish the signs on a conserved readout.

This supplies a measured exchange on one controlled route. It leaves open the minimum work to force complete breakup. Neither a random split answer nor replacing the detector by a physical escape channel is an established dissociation threshold.

## Reproduce the bounds

The pulse sizes and the choice of terminal pair were selected after exploring end-contact controls. The receipt lists line 1, line 2 and equal sums with relative factors 1 and i. Reconstruct the two-dimensional Hermitian responses as in the [unread control](split_mark.md#scope-and-errors). Each `visits` entry holds blank then coupled, electric mean first, odd rates in matching order. Rates are in billionths. Allow .00002 per reported mean or frequency including preparation, .000001 per blank calibration frequency and the stated spectral assumptions for F. The bound on k is .0000031. The inferred denominator changes by less than .24% relative and stays positive. Hold the common gain fixed first. The bracket uncertainty times the nominal gain is below .00081. Multiply per-setting errors by four for the matrix norm, then allow the common gain change. The immediate active changes agree numerically within .000002 before error allowances. The coupler timing, charge calibration and the equality of the two isolated generators are assumed exact.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.matched_receiver"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_matched_receiver"
~~~
