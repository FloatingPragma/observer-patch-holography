# Four visits separate the two mobile lines from split preparations

**Four consecutive contact readings suffice at every starting offset.** On N and P any coherent combination of the two mobile lines costs less over those visits than any certain division into two colour singlets across a vacancy. The bound also covers divisions with three positives in each singlet, even with no vacancy between them. Three visits can reverse the comparison.

[Calculation](finite_threshold.py) · [Readings](finite_threshold.json) · [Checks](test_finite_threshold.py) · [Long-delay comparison](slot_floor.md) · [Three tags in motion](../row_14/mobile_charge.md#motion-and-the-same-three-answers)

## 2a · A finite reading on the same launch

Keep both [mobile releases](../row_14/mobile_charge.md) with the ten active holders from 1557806147 to 1557806862, the parked companion 1557806145, fixed exterior and parked faces. These are simulated follow-ups on Level 202 radius 7,904 wiring from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The supplied preparations are the two lowest calibrated stationary duration lines of each guide. Any mixture or superposition stays on that pair under whole free sweeps. Count continuing records including waits. Start at A, B, C or D, and leave all exchanges and electric writes live.

Use fresh equivalent trials for incompatible readings. At each of the next four visits before exchange sum the nine squared electric cuts in thirds divided by 108 and π/2 times the odd probabilities on the active contacts including their writes. Add the four means to give D in radians. Subtract the same parked contribution on both arms (zero on N, 1/3 on P per four counts). By differentiating the ordered visit product U when every duration is multiplied by t, the measured sum is the expectation of iU†∂ₜU at t=1. It needs no long-delay averaging, spectral phase choice or global clock.

| Input at the chosen stop | N | P |
|---|---:|---:|
| Any input on the low pair | < 3.100 | < 3.261 |
| Either split below, including coherent combinations | > 3.510 | > 3.400 |
| Three positives each side **and** a separating vacancy | > 5.020 | > 5.020 |
| [Heralded two triples](paid_gap.md) on a separate output trial, nominal range | 9.840–10.082 | 9.468–9.691 |

Thus a certain division raises this response by **over .410 N or .139 P**. For the two separated triples the increases exceed 1.920 and 1.759. The heralded figures reuse the four pre-visit readings on the selected output of the earlier supplied two-guide experiment. They are conditional means. The announcement rates per prepared pair are only about 376 and 923 per million respectively.

## Which divisions are tested?

Use the [contiguous singlet test](singlet_cuts.md). Six positives share a five-dimensional colour-singlet space. For the three-plus-three division the only allowed direction at each layout is the product of the two alternating determinants of the first and last three positives. The other members carry no colour. At the start of the four-count comparison allow either of these outcomes.

* Two nonempty singlet groups are separated by the vacancy, including loss of a single colourless member.
* Each group has exactly three positives. The vacancy can be anywhere.

Build the span before computing any scores. There are 360 layouts of separated triples. Another 216 have an occupied colourless tail alone across the vacancy, allowing all five directions. The other 1,944 permit just the determinant product. This enlarges the [2,520 determinant comparison](../row_14/mobile_charge.md#a-four-visit-separation-test-on-the-same-process) by four further directions on each of the 216 tail layouts. In total the 3,384 columns of V are orthonormal in the full 12,600-dimensional inventory, without any restriction on neutral order. Test the binary projection on separate copies. This comparison allows coherent placement and division choices, as well as arbitrary recapture during the four measured visits.

**An important exception.** A lone colourless member still touching the others can detach in the broader [any-cut test](band_cost.md#a-split-that-looks-cheaper-over-one-sweep). A P control of that kind gives only 2.981. The present threshold does not cover every contiguous split or interleaving.

## Certificate and controls

For each starting offset put V₀=V, Vⱼ₊₁=UⱼVⱼ for the actual next visit. Form M=Σ Vⱼ†HⱼVⱼ with Hⱼ the measured electric and odd operator. Test positivity after subtracting 225/64 on N and 218/64 on P. Restrict also to the initial 360 columns and subtract 322/64 on both. A proposed Cholesky factor is rounded to a 2⁻²² grid. The absolute residual row sum including rounding of the target is below .005 in every test. For the integer product use the checked squared row norms below 35·2⁴⁴. Cauchy bounds each absolute dot product sum, including partial sums, below 2⁵³. The residual uses both real and imaginary absolute components. This certificate assumes the computed Hermitian compression within .0001 in operator norm of the ideal one. A separate check differentiates the duration of each joint gate on coherent test inputs.

For the low pair reuse the four [unmarked probes](split_mark.md) on each offset. Their totals a,b,x,y on lines one, two and equal sums with phases 1 and i give the two diagonal entries a,b and upper entry x−m+i(m−y) with m=(a+b)/2. Check both principal minors against the upper limit. Allow .00002 per measured mean or probability, hence at most .000364 per sum and four times this on the reconstructed matrix. The receipt scales scores and means by 10⁹.

This comparison tolerates small leakage. If the initial split probability is p, D is positive and bounded by 27, and the split floor is d, the triangle inequality applied to √D gives

    √⟨D⟩ ≥ √(dp) − √(27(1−p)).

At p≥.99995 the general floor still separates both low pairs. For the separated triples p≥.995 suffices. These are bounds on true preparation probabilities.

**Minimality for the unweighted sum at unknown offset.** On a D start a single split column undercuts line one over one and two counts. On a C start an equal positive sum of five columns gives 1.652 N and 1.754 P after three, below 2.053 and 2.028 on line one. The receipt lists the columns and individual readings. These controls were selected after inspecting candidate scores. They show that no shorter positive number of successive visits works at every offset for the stated split class.

## 2a · One local question per trial

The [randomized local test](test_threshold_sample.py) dispenses with coherent control of duration. Draw one of 61 tickets before launch. For 28 tickets choose one of 36 pre-visit cuts uniformly and answer yes with probability c²/36, using the signed integer cut c in thirds. For 33 tickets choose one of the nine active contacts uniformly and answer yes on its odd sign including the write. Leave all earlier contacts unprobed. The mean answer p satisfies

    (183/7)p = Σ E[c²]/108 + (11/7) Σ Pr(odd).

Compared to D the excess is nonnegative and at most 9(11/7−π/2) < .0057. With ideal independent trials, classify at least 22,950 yes answers in 180,000 as a certain split, fewer as a low input. The one-sided probability bound in the test gives less than 1% error for each promised class. This is a sufficient design. The [short primary history](../slice202/window.md) supplies no such repetitions.

## 2a · A single interference reading

**One binary frequency separates the same classes at every offset if a coherent timing apparatus is available.** No such variable-duration operation is assumed in the registered free motion. Supply a balanced control with the two arms applying U(1+1/1024) and U(1−1/1024) respectively on the same input. Scale the full joint generators, including electric waits, on all four visits. Leave the common parked contribution unchanged on both arms or cancel its known relative phase. Use each holder’s same four appointments, keep no record distinguishing the arms and read the control in the Y basis. With h=1/512, the mean hit p on the positive outcome gives

    z(h) = ⟨U(1+h/2)† U(1−h/2)⟩,
    p = (1+Im z(h))/2,       D_est = 512(2p−1).

Here z(−h) is the complex conjugate and z′(0)=i⟨D⟩. The sum of the four generator norms is at most 4·9·36/108+9π/2 < 27. Differentiating the eight factors of z three times therefore gives a third derivative bounded by 27³, by the multinomial theorem and unitarity. The bias is at most 27³/(6·512²) < .0126 radians. At absolute hit error .000025 the combined error is below .0382. Compare D_est to 3.328. Equivalently ask whether the measured p exceeds **.50325**. Every low input is below and every certain split in the table above. No verdict follows for other inputs. These are targets for repeated trials, with ideal duration control.

The receipt lists the four unmarked probe frequencies and the independently heralded two-triple frequency in that order. The replay propagates both arms through all visits. Across all starts the largest hit rate among these low probes is .503146172. The smallest on the selected output is .509245544. The bound on arbitrary superpositions uses the operator comparison above, independently of these examples. Recording which arm and ignoring it would return exactly 1/2 for every input. This tests the response to a change of duration. The [local action comparison](../row_26/holder_action.md) explains why a derivative of active durations alone cannot stand in for the ordered local stress.

### What changes on reflection?

Mirror the entire apparatus, reversing all ten positions and six colour ranks, mapping link k to 8−k at each appointment and moving the companion to the right. Every interior electric cut changes sign under this identification. Its square stays fixed. The signed swaps, odd outcomes and division projections conjugate by the same reversal. Thus the full time-ordered product and both fringe arms transform identically, so all thresholds hold for the reflected trials. This is a relabelling test with the same visit times. Holding the P companion at the left while reversing only the active stocks and schedule changes the reflected cuts by −3 in thirds. The squared fields then differ and this proof gives no bound for that arrangement.

## 2b · What the comparison costs

The separation holds for the next four counts at any chosen free stop on the two-line family. It concerns an ensemble mean on a specified preparation. A low input can still give a split outcome when tested. The reading can vary under free motion. If an apparatus conserves the sum of this response and its own independently measured price, a deterministic separation would require it to supply at least the difference. That conservation, mechanical escape work, absolute rest energy and identification of the two bodies remain open.

~~~sh
export OPENBLAS_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.finite_threshold"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_finite_threshold"
~~~
