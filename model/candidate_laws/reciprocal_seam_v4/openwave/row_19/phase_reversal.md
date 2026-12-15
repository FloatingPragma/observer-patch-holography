# Which gain survives a reversal of the source correlation?

**A local click can give the right timing dependence and the wrong source.** At fixed mean cut, reverse a correlation at both ends of a comparison. The triggered guide and a proposed action-weighted field agree on the movement asymmetry and nearly agree on the effect of halving the step. Their relative phase responses differ by a factor of 56. A second test separates them even with different unknown gains for the two phases.

[Replay](phase_reversal.py) · [Rates and contrasts](phase_reversal.json) · [Independent checks](test_phase_reversal.py) · [Preparation](cut_correlation.md)

## 2a · What the observers record

Use Level 202 group 4077605815, release `20261203-electric-seams-v1`, radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive gives contacts and order. These are simulated follow-ups with supplied preparations, pilots and delay programme. In group indices visit 02,45 then 01,24,35. Each home counts two continuing records per sweep. At write 18, before the next turn, homes 1359201938 and 1359201950 count one for two neutral stocks and odd exchange sign, zero otherwise. Keep all attempts.

Use the [correlated launches](cut_correlation.md), with incoming field 0 or −1 equally likely, hidden and independently drawn at each endpoint. Let m=2/3, x=0 at the reference and x=±s at its partner, s=1/12 or 1/24. In the two relative placement modes Q change the common block by xI/2, taking x from the uniform mode. Add ±H(z)/3 to the conditional placements in the two fields as before, with

    z = j (1+i)/(2√2) (1+c x/m),    j = ±1,    c = 0 or 1.

Use the same j at both endpoints. Reversal exchanges the two conditional placement preparations at fixed field probabilities. At x=0 it also follows from a phase at home 3 (1359203431). At x≠0 the common part has coherences, so use fresh preparations. Each weighted launch has minimum eigenvalue above .02. Summing over fields gives K=(m+x)I/2 in both branches. The spatial components are zero. The [eight 02 rates](../row_28/pair_chart.md) on fresh copies independently recover m+x with positive weights.

Two local readings have the form Gⱼ(x)=a(1+x/m)+jδ(1+cx/m). The uniform mode gives zero in each. The coefficients below follow from the earlier shuffled and full-phase pilots by linearity.

| Reading | a | δ |
|---|---:|---:|
| 02 click at 18 | .13115272 | .00717077 |
| [Recurring duration excess](../row_26/member_duration.md) in radians per continuing record | .22628126 | .00022043 |

The finite random-delay duration control agrees with the second row's predictions within 10⁻⁸ over both arms and all steps. The duration experiments use separate copies.

## 2b · Independent comparison with a proposed field gain

Test the [timelike field contrast](../row_28/field_contrast.md) with that recurring action as gain. The hypothesis for the signed reading is Rⱼ(x)=B−C Gⱼ(0)Gⱼ(x)/x² with fixed B and nonzero C. The receipt uses B=0, C=1. Neither factor is measured as a gravitational calibration.

For an actual finite comparison, use two [independent current guides](../row_28/guide_current.md), each of 780 homes, four taps starting at 388. Round 2304 times each recovered cut coordinate to a sweep and take the difference. The two separations give 192 and 96 sweeps in either phase. Negative sign reverses operator order. Use the real return at the magnitude of the difference with weights (1,2,1)/4 on the adjacent three lags. Weight by π·2304² and retain this signed comparison when both independent 02 endpoint clicks fire, zero otherwise. The two guide factors before the triggers are −144.00827 and −576.13188, obtained from terminal sign frequencies. This apparatus uses supplied paths, phase references and matched release. The lag is programmed from ensemble readings. It measures neither a free flight between group homes nor proper time along the proposed cut.

Write D±=R₊(±s)−R₋(±s), V(s)=D₊+D₋ and U(s) for the mean of all four readings. Under the action hypothesis,

    D± = −2Caδ [2 ± (1+c)s/m] / s²,
    (D₊−D₋)/V(s) = (1+c)s/(2m),        V(s/2) / V(s) = 4,
    3V(s) / [8(U(s/2)−U(s))] = aδ/(a²+δ²).

All three tests cancel a common offset and gain.

| Response at s=1/12 | Asymmetry c=0,1 | Halving | Relative phase response |
|---|---|---:|---:|
| Action hypothesis | 1/16, 1/8 | 4 | .00097412 |
| Click-triggered guide | 1/16, 1/8 | 4.000686 | .05449955 |
| Bare 02 or delayed duration at the partner | 0, 1/8 | 1 | undefined |

The bare readings have no step-dependent mean. A gain depending only on the summed K predicts zero phase difference. Conjugating the pilot (1+i) at c=0 gives another null for the recurring action, since its shift is proportional to Re z + Im z. The triggered guide still gives V(s)=.122751.

**Allow separate gains and offsets for j=±1.** Divide each branch difference Rⱼ(s)−Rⱼ(−s) by its own sum at ±s/2 minus its sum at ±s. Take the ratio of those two quotients, plus branch over minus. For any common even kernel with unequal nonzero values at the two steps, this gives

    [(a+cδ)/(a+δ)] / [(a−cδ)/(a−δ)].

When c=1 both give one. Branch gains could hide the disagreement. Holding the correlation fixed (c=0) gives **.998054 for the action and .896319 for the guide**. Gains that vary with x remain unconstrained. This control excludes identifying this particular trigger with the action through fixed normalizations. A geometry or source law for excess attraction still needs an independent implication to ranges, motions and light.

**Resolution.** At exact pilot calibration, absolute rate errors 10⁻⁸ on 02 keep rounding fixed since the weight sum is below 10.572. At 10⁻¹² per guide sign probability, launch-weighted return errors are at most 4 and 4√2 times that error. Using unit return bounds, click rates below .16 and scaled guide factors below 577 gives less than 10⁻⁵ error per triggered reading. At that absolute reading error in the displayed units, the two non-null comparisons have errors below .0008, .0035 and .000003 respectively in the three common-gain tests. The separate-gain ratio error is below .000081 at those same raw scales. These are required precisions, with no claim about available trial counts or the physical gain.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$m.phase_reversal"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_reversal"
~~~
