# 2b · Can nested diamonds distinguish de Sitter from flat space?

**No independent preference follows from these records.** Receiver 0 can compare actual private hand readings, elapsed commits and interval sizes in the previous-version links. The hand comparison favors a uniform phase per commit over either proposed flow for the inner interval. One area prediction comes close, but changing scale or the treatment of boundary records changes the inferred curvature. A calibrated field comparison that could settle the question is given below.

[Gain and timing tests](GAIN.md) · [Reader](compare.py) · [Results and hashes](checks.json) · [Unison records](../records/) · [Clock and reference protocol](../SPEC.md)

## Which comparison is missing?

The [interval argument in the spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1907) assigns to a limiting quiet current on an optical interval (a,b) the modular coordinate, up to orientation,

    2π u(t) = log[(t−a)/(b−t)].

The proposition further needs optical directions, corresponding observers, a proper-time calibration and a test of neighbouring distances. It uses one interval for each observer. It does not assign the same clock to all subintervals. Two different bounded intervals cannot both give a single hand's time up to affine units on an open overlap. Their inverse rates are proportional to (t−a)(b−t)/(b−a). Proportional polynomials would have the same two roots. Comparing shifted or nested intervals probes this distinction.

**Even perfect knowledge of all such flows leaves an ambiguity.** Suppose the proposed bulk conformal field reconstruction succeeds. On any common patch with positive optical t compare flat metric η and the de Sitter metric Ω²η with Ω = R/t. Null order, optical coordinates and all interval endpoints agree. With the field transformed as Φ′ = Φ/Ω, both the conformally coupled wave equation and the vacuum comparison transform consistently. In four dimensions direct substitution gives

    (□′ − Scal′/6)(Φ/Ω) = Ω⁻³ □Φ.

At the observation plane z = 0 the normal derivative scales by Ω⁻², since the unit normal scales by Ω⁻¹ and the normal derivative of Ω vanishes. Thus a receiver with unspecified local gains can multiply its scalar and slope readings by Ω and Ω² respectively and recover exactly the same operators, hence all ordered correlations. Multiplication by a smooth nonzero function is invertible on smooth tests supported inside each diamond. The generated algebras and their state agree under this common identification, so their modular flows and inclusions agree too. This holds simultaneously for translated centres and nested intervals. It concerns a conformal field with adjustable detector calibration. Requiring a common independently calibrated proper gain removes that freedom.

The [paper's common scalar calibration](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1989) imposes substantive comparisons on the gains, dilation of delayed pairs and local interval units. The [field of a diamond](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1189) theorem concerns equality after algebraic closure in the limiting field. Neither establishes that the private append hand reads this modular parameter. The [Unison hand](../SPEC.md) belongs to a separate two-level reference. The comparison below tests proposed identifications, conditional on the optical or proper assignment. The ambiguity does not require assuming that a bulk limit already holds on the finite records.

## An area test on the version links

Use the [delivered active records](../observer.py) for the three 1,280-home runs, seeds 1804, 2804 and 3804. Consider only links to the preceding versions of a home and its three neighbours. On this order, home j at count t lies between home i's counts 48−r and 48+r precisely when

    d(i,j) + |t−48| ≤ r.

Here d counts the fewest neighbour hops. Necessity follows from at most one hop per reference. Sufficiency follows by waiting on self-links. All these versions exist before each stop. Other service and consent dependencies occur within commits. This suborder does not give their full causal order, a physical light cone or a count of independent bulk events.

Take the number A(r) of home records at the middle count as an area proxy. The [two-diamond identity](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1877) would apply if these were genuine waist areas at common density and commits measured central proper time. In light-speed units the de Sitter alternative has A(r) = H tanh²(r/R), while a flat area grows as r². Infer z = 2√(A(r)/A(2r)) − 1. For 0 < z < 1, H = A(r)/z and R = r/atanh(√z). Then predict A(4r) = 4A(2r)/(1+A(2r)/H)². The flat extrapolation gives 4A(2r).

| Home 0, r | A(r), A(2r) | Radius in commits | Predicted de Sitter | Predicted flat | Actual A(4r) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2 | 10, 29 | 4.50 | 51.2 | 116 | 97 |
| 4 | 29, 97 | 12.66 | 225.1 | 388 | 353 |
| 8 | 97, 353 | 35.77 | 1,020.7 | 1,412 | 1,006 |

The last fit is favorable to de Sitter. The three inferred radii are incompatible. Taking strict interiors instead gives 76 and 312 for the last training pair, hence negative z. Moreover, home 1279's counts 10, 31, 109 at r = 2, 4, 8 are exactly reproduced by a **flat trivalent honeycomb**. That control also gives an apparent finite radius, 5.17. A synthetic de Sitter sequence recovers its supplied radius and fourth count to rounding error.

Counting all versions in a closed interval instead gives Σⱼ max(0,2(r−d(i,j))+1). At home 0 these counts are 20, 95, 573, 3,961 and 25,750. Their doubling exponents range from 2.25 to 2.79. A two-dimensional reference disk naturally gives cubic growth before saturation. The [four-volume theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L453) requires a covering and volume weights on a three-dimensional spatial population. Counting these versions supplies neither. The three runs share the same contact graph, so this part is one geometric test.

## The private hands on the same intervals

Give each home its own interval at the indicated local commit counts. Tentatively assign equal proper durations to commits. On the central line of an interval with tips c ± r compare

    flat        F(t) = log[(r+t−c)/(r−t+c)]
    de Sitter   F(t) = log[sinh((r+t−c)/(2R))/sinh((r−t+c)/(2R))].

The latter follows by substituting optical time proportional to exp(t/R) in the first cross ratio, up to an additive constant. Use R = 35.77 from the large count pair, with no hand fit for R. In each case the tested extra assumption is that the phase of a private hand follows increments of F. A uniform phase per commit is the control. This is an exploratory reuse of existing outcomes.

Use consecutive hand reads so that each new reading follows exactly one counted step after reset. From 439 outcomes at counts 45–52 on seed 1804, the even and odd means estimate cos θ and −sin θ, giving θ = 0.528 ± 0.053. For each interval normalize its one-step increments by their average at these same training times, then multiply by θ. At counts 29–34 and 63–68, 1,372 held signs from 755 homes test the probabilities (1+cos phase)/2 on even homes and (1−sin phase)/2 on odd homes.

| Interval | Extra Brier loss over uniform, flat flow | Extra loss, de Sitter flow |
| --- | ---: | ---: |
| (0,96) | 0.00087 ± 0.00055 | 0.00066 ± 0.00048 |
| (24,72) | 0.04831 ± 0.00388 | 0.04520 ± 0.00376 |
| (26,74) | 0.08393 ± 0.00671 | 0.07927 ± 0.00644 |

Uniform loss is 0.11674. Paired errors group outcomes by home across runs, conditional on the angle estimate. Shifting that estimate by one standard error preserves the inner and shifted misses. The outer comparison is weak. For the inner interval the curved formula improves on the flat one by 0.00310. Even **exactly uniform** hand probabilities at the calibrated angle predict a 0.00300 improvement, computed by the squared differences of the forecast probabilities from the uniform ones. Thus the ordering of those two scores alone cannot identify curvature.

## A joint prediction that would discriminate

If an independent clock first supplies central proper time, the central modular weight w(r) = 1/F′(c) is r/2 in flat space and R tanh(r/(2R)) in de Sitter. The true waist area would be 4π w(2r)² in either case. For a dimension-one conformal scalar on that same central geodesic, common calibrated proper gain gives a timelike covariance magnitude proportional to 1/d² in flat space and 1/[4R² sinh²(d/(2R))] in de Sitter. The latter follows from the two inverse conformal factors on the flat kernel. Thus, with those calibrations, one can reserve the covariance comparison

    |W(4r)| / |W(2r)| = (1 − w(2r)/w(4r))/2 = (1 − √(A(r)/A(2r)))/2.

For the last home 0 count pair this **would** predict 0.23790, versus flat 0.25000. No such independent proper-gain measurement is in this test. A gain chosen from the same return amplitudes would make the comparison circular. The [Chime II clock ambiguity](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CLOCK.md), [aperture control](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/APERTURE.md) and [paired experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/PAIRED.md) involve other preparations. None supplies this missing calibration to Unison.

Replay with `python -B -m model.candidate_laws.unison.diamonds.compare` from the repository root.
