# Can one kind of exchange reading give a centred gain and three directions?

**Yes, on this apparatus.** Six homes record where the three lower charges are after each sweep. At the first return to the launch pattern only two homes test an exchange sign. By three sweeps the records distinguish all four coordinates of the input comparison. By four sweeps the observers can also read the weight alone with a nonnegative score. This supplies a centred calibration for a proposed surface scalar. Its identification as the gain of a propagating field remains open.

[Records](return_gain.json) · [Simulation](return_gain.py) · [Exact histories](test_return_axes.py) · [Independent controls](test_return_gain.py) · [Lean algebra](ReturnGain.lean) · [Three reporting homes](local_gain.md) · [Repeated returns](return_limit.md)

## 2a · What is measured?

Use the [three neutral placements](../row_26/member_duration.md) of Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In order 0…5 the offsets are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. Keep incoming field 0 and −1 in separate trials. Use the registered matching A on 02 and 45 and B on 01, 24 and 35. The archived order, supplied launch copies, exterior and specified monitoring define these simulated follow-ups.

1. After each complete AB sweep each home records a lower flag. Keep the alternatives within each flag coherent. The six-bit mask has bit i set for a lower at home i. At release it is 50, with lowers at 1,4,5. Count continuing writes including waits from release. Sweeps three and four end at writes six and eight before the separate terminal readout.
2. On the first return to 50 read the odd sign of the 02 exchange. The readout requires either a supplied match trigger or fresh copies stopped at each candidate sweep. In the latter protocol take the terminal sign then sort records by first return, with all probabilities per launch for that stop. Sum the joint rates across the preset stops. Include missing returns. Do not observe the vacancy in flight.
3. Group histories according to the axis specified below. For class i record its frequency pᵢ and the joint frequency jᵢ of that class and an odd answer. The flags alone leave the input unresolved in this protocol. Their histories specify which question the final sign answered.

Why does this work? Each tree edge serves once per sweep. The initial and final number of lowers on either side fixes its transfer. For each flag history, a lower moving past a neutral transports that neutral. Two neutrals undergo their usual half exchange. All other factors are scalars independent of the vacancy placement. The history therefore acts by a scalar times a known unitary on the three alternatives. It preserves their uniform direction and rotates the two difference modes.

The [exact enumeration](test_return_axes.py) transports the 02 sign backwards using integers and powers of two. The separate calculation uses all 60 words and the two native visit matrices. Both find 1, 7, 67 and 663 first-return histories at sweeps one through four, with 1, 2, 5 and 13 distinct axes cumulatively. The tests match every axis in both fields. By sweep four the total probability of return is .259916 or .259812. The remaining trials count as zero in the joint readings.

## What the observers can infer without rotating the launch

Use the [same convention](../row_26/response_ranges.md) for K=(mI+r·σ)/2 on the two modes. For each history pull the terminal odd projector back through its neutral turns. Its unit axis n is tabulated as k=64(nₓ/√3,nᵧ/√3,n_z). Histories with identical k give the same conditional probability. Thus

    yᵢ = 2jᵢ/pᵢ = m + nᵢ·r.

The design uses four rows at a time. The table gives the coefficients of yᵢ for recovering m. The first column of coefficients uses histories through sweep three. The second uses histories through sweep four, including later occurrences of an earlier axis.

| k | Three sweeps | Four sweeps |
|---|---:|---:|
| (0,0,64) | 2/9 | 5/18 |
| (−32,−16,16) | −2/9 | 0 |
| (0,−32,−32) | 5/9 | 6/18 |
| (−16,32,16) | 4/9 | 3/18 |
| (12,24,−44) | 0 | 4/18 |

Each set of four rows also recovers r by linear inversion. Through two sweeps only two axes occur. Through three sweeps every accessible axis satisfies −3√3 nₓ−√3 nᵧ+n_z ≥ 1. Hence any convex combination has length at least 1/√31. There is no nonnegative score proportional to m alone with positive scale. Indeed the uniform launch has m=0, and every possible flag history, timeout and even answer has positive weight on that launch. A nonnegative score vanishing there has to use odd answers only. The [finite proof](ReturnGain.lean) treats the axis and score identities. This minimum is specific to complete flag monitoring and this one terminal sign.

For the fourth sweep let λᵢ denote the positive coefficients. Calibrate the four pᵢ separately in each field on independent launches, then score each odd record in class i by 2λᵢ/(320 pᵢ), every other record by zero. This fixed score lies between zero and .95 on both panels. With the first-return trigger its unconditional mean per launch is m/320. With preset copies sum the separate per-stop means to obtain that number. The factor 320 is a convenient supplied normalization. With absolute tolerances 10⁻⁶ on both aggregate rates pᵢ and jᵢ the error of each yᵢ is bounded by 4·10⁻⁶/(pᵢ−10⁻⁶). The inverse gives an error below .00079 on m and .00389 on each component of r. These tolerances include calibration and require sufficiently many independent trials. Eight writes per copy do not imply eight copies suffice.

**Controls.** Pooling the signs and forgetting the histories leaves the conditional odd rate between .139 and .861 on unit-weight inputs in field 0. An input with m<.17 and one with m=1 can give the very same pooled answer. Keeping histories instead recovers the opposite phases of the twin pilots. On seven held preparations the results agree with the separate [charge inversion](../row_26/response_ranges.md) and all 21 signed determinant separations from the [two-copy comparisons](../row_26/neutral_collision.md). The simulation also checks the uniform launch, the anchor and all twenty displaced probes. In each case the independently [permuted action means](slot_weights.md) agree with the recovered m times half the trace of their respective price on the two modes.

## 2b · Which premise of the surface construction is now available?

The positive meter above reads m without [permuting the inputs](slot_routes.md). For each recovered comparison X=(m,r) the directional scores give hₓ(n)=m−r·n. At fixed m, changing r translates the directional delays while leaving the measured weight unchanged. Under X ↦ λX within the preparation family both scores scale by λ. This supplies the **centred gain function** A=m after one common normalization A(1,0)=1 at the boundary pilot. These are identities for the gain in the first two comparisons of the spacetime draft's common scalar calibration with y=−r. They apply wherever the transformed cuts are admitted. In particular the proposed scalar formula is invariant under common dilation. Changing a preparation is not yet a translation of the same events between observers. The directional current covariance, physical delays and field gain need independent tests. The third comparison also needs locally isotropic light and an interval standard shared by physical clocks and rulers.

Apply the [ten-pair inversion](ten_rays.md) to that formula at (.5,0,0,0). It gives g=4η and d log A=(2,0,0,0) in normalized units on both panels. In the [seven-setting experiment](field_contrast.md) the centred prediction is **T=2**, distinct from the recurring action predictions near 2.77 and the first-sweep prediction 3. The raw m reading itself fails the required contrast, with signed residual −.3 when the step halves from .1 to .05. Test the field forecasts with the same independent detector. A separate [four-pair comparison](slot_pairs.md) checks whether sharing the choice of settings changes the joint answer. The mean gain does not determine the covariance.

The [three reporting homes](local_gain.md) can also omit the other three flags entirely and use one calibrated table in both fields. The [six successive returns](return_limit.md) with the three-flag monitor offer a different test. The unweighted 02 odd probability approaches m/2, with worst absolute deviation below .000031m after six returns capped at 256 sweeps each on the tested settings. That meter uses a much longer record. The monitoring is part of both instruments.

At fixed m the positive reading discards r, including the projection that contributes to the [unsymmetrized action](../row_26/action_frame.md). In the centred metric, changing the launch also leaves sectional curvature unchanged. This gain cannot by itself establish stationary regional entropy, local matter coupling or an absolute cosmological scale. No source mass, physical horizon or field covariance has been measured.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.return_gain"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_return_gain" "$m.test_return_axes"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_28/ReturnGain.lean)
~~~
