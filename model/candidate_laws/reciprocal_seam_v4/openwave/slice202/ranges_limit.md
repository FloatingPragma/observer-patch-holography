# Two more reports rule out a single stationary flat description

**Two other home events obstruct the same exact stationary description in every spatial dimension.** This exclusion needs four receivers. Each can have a different positive constant tick size and an arbitrary home epoch. Only C and N₃ need constant tick sizes. Increasing the number of spatial coordinates cannot rescue the assumption that all receivers stay fixed in one flat inertial frame with journal dependence equal to causal order.

[Two home events](ranges_limit.json) · [Re-extraction and rational checks](ranges_limit.py) · [Seven histories](ranges.md) · [Smaller subset with minimum dimension three](ranges_space.md)

## What the observers compare

Use the same primary, the same previous-version dependency order and the same [stationary comparison](ranges_space.md#the-observation-and-the-comparison). C is observer 0. The other receivers are N₁, N₃ and B, at offsets 1597151106, 1597151113 and 1565594273. The following reports were selected after examining supplier and timing differences. Letters R and S label the home events at the two origins.

| Origin | C | N₁ | N₃ | B |
|---|---:|---:|---:|---:|
| R, 1444937728 | 5475 | 5474 | 5474 | 9201 |
| S, 1451623809 | 2635 | 2634 | 2636 | 6255 |

C first receives B at D = 3728. Each N is one count from C and D−1 from B. On both external reports B's count exceeds C's by nearly D. A stationary flat model would therefore have to place both sources nearly opposite B as seen from C. N₃ is among the earliest for R. For S it loses to N₁ by two counts. We show that the largest possible change is too small even after allowing for how the receivers' clocks might disagree.

## Direction bounds from the two reports

Represent C at the origin with unit ticks. Use the putative model's limiting speed as unit speed. Write L e for B's position with ‖e‖ = 1. A receiver's count n occurs at Tᵢ(n). Epochs are free. At B's count b, C's counts b±D lie in the histories. [The index comparison](ranges_space.md#why-two-spatial-dimensions-cannot-fit-the-additional-event) gives

    D−1 < L ≤ D−|T_B(b)−b|.

For one of the external events with arrival counts a at C and b at B, allow any event time T and position r f with ‖f‖ = 1. Let s = ‖r f − L e‖. Because C's home does not precede this event, T < r. At C we have a−1 < T+r ≤ a. At B compare the preceding count b−1 directly with C's counts b−1±D, also in the histories. This gives T_B(b−1) ≥ b−1−(D−L). Incomparability with that commit requires T+s > T_B(b−1). Therefore

    r > (a−1)/2,      0 ≤ L−(s−r) < D+1−(b−a) = k.
    ‖e+f‖² = [L−(s−r)] [2r+L+(s−r)] / (Lr)
            < 2k [1/(D−1) + 2/(a−1)].

The direction bound for R is ‖e+f_R‖ < .062 using k = 3. For S, k = 109 and the squared bound is below .22402. Write f_S = −c e + w with w perpendicular to e. Hence c > 1−.113 and ‖w‖ < .460 since ‖w‖² = 1−c².

## Clock and position constraints

Write u and v for the positions of N₁ and N₃, with lengths P and Q. Let σᵢ(n) = Tᵢ(n)−n. C's adjacent counts n±1 enclose each supplier's commit n in dependency order. Consequently

    |σ₁(n)| ≤ 1−P,      |σ₃(n)| ≤ 1−Q.

These hold at every n from 1 to 13951, so P,Q ≤ 1. The affine function σ₃ has slope bounded by 2(1−Q)/13950. In particular

    σ₃(5474)−σ₃(2635) ≤ 5678(1−Q)/13950 < .41(1−Q)

when Q < 1. For Q = 1 both sides are zero and the weak bound suffices.

When Nᵢ(n) precedes B(n+D−1), C(n) is incomparable with that B commit. So

    ‖L e−pᵢ‖ ≤ T_B(n+D−1)−Tᵢ(n) < L−σᵢ(n),
    e·pᵢ ≥ L−‖L e−pᵢ‖ > σᵢ(n).

Similarly if B(n−D+1) precedes Nᵢ(n), the projection exceeds −σᵢ(n). These comparisons give e·u > σ₁(2634) and e·v > |σ₃(5474)| ≥ 0. All counts used are covered.

For R, N₃ receives the report by 5474 while C has yet to do so. Thus

    −f_R·v ≤ ‖r_R f_R−v‖−r_R < σ₃(5474),
    e·v < σ₃(5474)+.062Q.

For S, the difference of the two travel distances must exceed T₃(2635)−T₁(2634). A lower bound on the distance to N₁ is r_S−f_S·u. The distance to N₃ is at most r_S−f_S·v + 1/[2(r_S−1)] by resolving the transverse component and rationalizing the square root. The correction is below .001 because r_S > 1317. We obtain

    1 + σ₃(2635) − σ₁(2634)
      < ‖r_S f_S−v‖ − ‖r_S f_S−u‖
      < f_S·(u−v) + .001
      ≤ c(e·v−e·u) + .460(P+Q) + .001.

Since e·v ≥ 0 and c ≤ 1, substitute the projection bounds. The remaining term (1−c)σ₁(2634) is at most .113(1−P). Gathering terms gives

    1 < .41(1−Q) + .062Q + .460(P+Q) + .113(1−P) + .001
      ≤ .983.

The last step maximizes an affine expression on 0 ≤ P,Q ≤ 1. This contradiction uses only norms and inner products. It is independent of the spatial dimension.

Equivalently, keep C's calibration fixed and allow N₃ to vary its tick durations. The preceding inequalities force

    σ₃(5474)−σ₃(2635) > .017 + .522(1−Q) + .347(1−P).

This lower bound describes what the proposed flat stationary model would need from a nonuniform clock. It is not a measured acceleration of the clock. The preceding proof uses no linearity of the B or N₁ clocks. In particular preserving the ordering while arbitrarily relabelling only those two clocks cannot repair the fit.

The long prefixes matter to this particular test. The count 9200 on B is bracketed using C through 12928. The N₃ slope estimate uses 13950 consecutive intervals starting at its count one. A shorter archive could still admit a different test. These are the lengths used in this proof, without assigning a date to the formation of geometry.

## Scope and replay

This result concerns exact reflection of every causal relation and incomparability in a stationary flat description with constant local clock rates. The contradiction makes no claim against a description allowing relative motion, time-varying calibrations, curvature, coarse resolution or a distinction between journal dependencies and all physical signal paths. It does not select which restriction to relax. The [three-dimensional witness](ranges_space.md) remains valid on its own smaller domain. The reports here rule out extending that class to the enlarged domain.

The same manifest and full seven-way replay are specified in [the acquisition notes](ranges.md#replay). The independent extraction verifies the packed file digests before reading the two specific origins. The first origin is also the middle group's recorded extremum. From the RER root run

    m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
    .venv/bin/python -B -W error -m "$m.ranges_limit"
    .venv/bin/python -B -W error -m "$m.ranges_limit" --folder "$folder"
