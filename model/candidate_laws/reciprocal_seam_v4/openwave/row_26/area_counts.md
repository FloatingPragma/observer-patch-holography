# Can a single detector answer test the area premise?

**Yes, if the answer carries the whole response of an independent survey.** On the [matched detector](matched_count.md) compare the entire boundary when C sees an empty mode and when C sees a click. The required difference on blank trials is **3.38107 nats** of area entropy in each of three frames. The driven changes in the two moving frames should differ by a factor of **16.48361**. These predictions have different experimental uses.

[Receipts](area_counts.json) · [Calculation](area_counts.py) · [Checks](test_area_counts.py) · [Finite algebra](AreaCounts.lean) · [Loss of information](area_noise.md)

## 2a · The shortest comparison

Use [the same preparation](null_beam.md) in the three diamonds, with the same clock calibration, field reference, common subtraction and no access to the hidden displacement. The [positive variation](thermal_curve.md) gives both signs of the first derivative on these fixed field regions. C combines amplitudes before recording a click. D surveys the entire boundary blindly. Retain failures. Require compatible joint records or a proved equivalent. D must independently fix **proper volume**, identify the same events on the two arms and measure area in one calibration η. Allow for motion of the rim and any change of reference. Let Z be the resulting geometric entropy η Area. Any independent edge correction must be accounted for separately.

On blanks write p for the click probability, z₀ and z₁ for D's conditional means on empty and click. Let δ be the beam slope. The exact product rule is

    δ⟨Z⟩ = −(z₀−z₁) δp + B,
    B = (1−p) δz₀ + p δz₁.

If B=0, the only new number required for this test is z₀−z₁. One can also bound B by changing the drive in each group. A claimed conditional law has to work for the signed preparation. Randomly shuffling C's answers between records after D has measured destroys their correlation. Randomizing the phases before counting tests whether C has retained the relevant information. Neither operation should alter D's recorded boundary.

For the matched mode the reference occupation is N=.13485085 and p=N/(1+N)=.11882693. Call its detector multiplier b=2.62528857. Its count slope is (1+N)²δp. The [regional entropy slope](matched_count.md) is b times the count slope in the limit. Thus fixed-volume stationarity on this preparation requires

    z₀ − z₁ = b(1+N)² + B/δp = 3.38107355 + B/δp.

Use the calibrated finite filter for finite questions. The predicted gap for the **full regional** slope is 3.89443, 3.49671, 3.40924 and 3.38807 at levels 4, 6, 8 and 10 respectively when B=0. A comparison of the three physical area gaps tests equality without knowing η. Their absolute sizes still need η independently. Using the target gap to assign η would fit the gravitational strength. The click's own Shannon entropy cannot replace the regional entropy.

**Controls and resolution.** Under B=0 a fixed survey gives zero, a loss of one bit gives 20.50% of the required effect. If Z is absolutely normalized and nonnegative, then ⟨Z⟩≥(1−p)(z₀−z₁)=2.97931 nats at the limiting target. Offsets invalidate this last bound. If |B|≤e and |δp|≥d>0, allow e/d in the target gap in addition to measurement and filter errors. Even an exact blank gap leaves an unconstrained answer if the conditional readings change on the drive. In particular, retaining the same blank gap and changing just z₀ by −.1 per drive unit changes the entropy residual by −.08812. No blank area survey or bound on B is established by the v4 calibration.

## 2b · Why separately counting the same field gives a different number

Now C counts the [whole thermal word](current_ball.md#a-finite-word-c-can-count), retaining channel and frequency. Use the original level j bins and caps L. Divide derivatives by the common factor R⁴λ². In one bin let N be the reference mean, q=N/(1+N) and β=−log q. The scalar and longitudinal changes of mean before overflow are

    s = m [⟨x⟩²+(2⟨x²⟩−1)/3],     g = m ⟨√(1+x²)⟩²/3,

where m=∫ H² and the means are weighted by H² on that bin. Only the longitudinal gradient changes, since the beam has been aligned. The conditional count probabilities in a fixed template are products. At zero drive all templates have the same reference. Their joint first derivative is a sum of one-mode derivatives even when the shared template induces correlations later.

The derivative with respect to N of the probability of reaching k is wₖ=k q^(k−1)/(1+N)² for k=1…L. Let aₖ and bₖ be the **losses** in the independently measured conditional mean of Z between k−1 and k in the scalar and gradient channel respectively. Average over other counts at the reference. For a fixed conditional survey the exact area loss follows by summation by parts, including overflow.

    −δ⟨Z⟩/(R⁴λ²) = Σ_bins Σₖ wₖ (s aₖ + g bₖ).

It needs only conditional means. A moving conditional survey needs the extra term as above. To get the entropy increase, use the increase in negative log probability in place of aₖ,bₖ. It is β except on the last step, where it is −log N. This computes the target. Defining area by this formula would assume the answer.

The signed scalar weight can be negative. The paired weight s+g is strictly positive. For a channel-symmetric survey divide the sum by Cⱼ=Σ(s+g)Σwₖ to get a positive weighted mean loss per extra count. In the general case keep the additional (s−g)(aₖ−bₖ)/2 in every term. At level 8 a uniform difference bound ε costs at most 4.041ε on the mean. The tests include a correlated asymmetric survey on which dropping this term gives a wrong answer.

| Level | Mean count slope Cⱼ | Word entropy slope | Required mean loss in nats |
| --- | ---: | ---: | ---: |
| 4 | 1.445860 | 5.255099 | 3.634583 |
| 6 | 1.460541 | 5.263435 | 3.603757 |
| 8 | 1.461464 | 5.263770 | 3.601709 |
| Limit | 1.461526 | 5.263789 | 3.601571 |

The paired weight is m times twice the second moment less the variance of x and one third the variance of √(1+x²). Relative bin widths tend to zero. The sum of wₖ is 1−qᴸ(1+L/(1+N)) and tends uniformly to one with these caps. The count integral is dominated by 2x²H². Using 1/sinh²(πx)=4Σₗ l exp(−2πlx),

    C = ∫₀^∞ 8π² x³/sinh²(πx) dx = 12 ζ(3)/π²,
    S′/C = (8π²/15)/C = 2π⁴/[45 ζ(3)].

The ratio coincides with the [blackbody entropy per photon](https://web.mit.edu/8.286/www/slides20/sl15s-euf20.pdf#page=34). Here it comes from the thermal weights in the scalar detector. It establishes neither a photon identification nor a microscopic surface cell size. A fixed integer factor of remaining completions per count cannot give exactly this limit, since it lies strictly between log 36 and log 37.

**An important limitation.** The [variance bound](area_noise.md) excludes a bounded-variance survey whose entire response is carried by one such increasingly fine number word. Counting every band separately discards phase. Use the coherent detector in the first test. Its 3.38107 nats per change of a binary answer and the 3.60157 nats per extra resolved count concern different instruments.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.area_counts` from the repository root.
