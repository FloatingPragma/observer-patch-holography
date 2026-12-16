# Can a second conserved energy explain both entropy slopes?

**Two receivers at the same stop give opposite slopes.** Two conserved field measurements recover both. Yet adding any common multiple of the increment energy to a direct local energy assignment misses at least one of the two spherical predictions. The distinction is between a measurable correlation and its proposed spatial interpretation.

[Signed changes](q_joint.json) · [Replay](q_joint.py) · [Independent calculation](test_q_joint.py) · [Paired variances and opposite responses in Lean](QTransport.lean)

## 2a · Simultaneous in the protocol

Use the [two-contact release](q_release.md) on Level 202 r3000, shot 0, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts, matched starts, sharp handoff and free field schedule are the same simulated follow-ups as in the [paired comparison](q_variance.md). Both observers read their first continuing field record after closure. Identifying these appointments with a single physical spatial slice is an extra hypothesis.

| Receiver and signed reading | AD | AC | BD | BC | Calibration on DE |
| --- | ---: | ---: | ---: | ---: | --- |
| Q, 1597177412→1597177456 | 0 | 1 | −1 | 0 | X = 9E/2 |
| B, 1597177784→1597177787 | 1 | 0 | 0 | −1 | Y = (9E+13)/4 |

The nine common backgrounds can shift the central readings. The spacings are invariant. The [separate material pulse](q_aperture.md) tests the response without an entropy fit. B is a participant. Its electric trit alone gives the entropy used here. Including the other stock readings or earlier history at B can resolve additional distinctions.

For the balanced probabilities ((1−p)/2,p/2,p/2,(1−p)/2), the outer-letter probabilities are p and 1−p. At p = ½ the entropy slopes are +ln 2 and −ln 2 nats per unit p. X²+Y² = 1 on every closure. Together they resolve all four words. Each predicts whether the other's answer needs a sign to complete the description.

In particular H(X) + ln 2 ⟨Y²⟩ ≤ ln 4 for any distribution on these words, since splitting X=0 uniformly gives the largest joint entropy for that X histogram. Interchange X and Y to get the second bound. The equal-word reference saturates both, whereas retaining the whole paired history gives only one joint entropy. These are ceilings from the available continuations. Neither counts physical area. The [two conserved totals](q_conserved.md) measured at writes 3 and 4 recover both variances and hence both first derivatives at the reference. The later R trit gives the same Y.

## 2a → 2b · Test one spatial source for both answers

For the free field F let U₀ and U₁ be [centred action densities](face_balance.md) at launch and the first write, and L the same density evaluated on F₁−F₀. The chart sums of U and of L are separately conserved during free evolution. On the balanced family the mean field is independent of p, so the slopes are also those of half the expected densities on independent differences. In units of 1/8748 per unit p they are

| Face | 0 | 1 | 2 | 3 | 6 | 10 | 12 | 13 | 14 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| U₀ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| U₁ | −32 | −34 | 2 | 52 | 2 | 2 | 4 | 2 | 2 | 0 |
| L | 4 | 2 | 2 | 52 | 2 | 2 | 4 | 2 | 2 | 72 |

All unlisted slopes vanish. The replay checks each background. The independent check reconstructs the third row from the two launch curls. L increases on every responding face. Thus a positive multiple could help explain X alone even where the U₁ contribution is too small.

Suppose X and Y give the matter entropy of two spherical regions in the same vacuum rest frame, each with the [nonnegative conformal weight](q_radius.md). Their radii, positions and weights can differ. Use one static nonnegative normalized spatial profile per face with fixed common action transfer. Test one local source on both,

    (1−a) U₀ + a U₁ + β L,         0 ≤ a ≤ 1,   β real.

This includes linear interpolation between the two density readings and a common coefficient on the squared change. Let C bound the absolute U₁ prediction for either receiver. If β is nonnegative the predicted Y slope is at least −C. If β is negative the predicted X slope is at most C. The [checked implication](QTransport.lean) therefore gives an absolute error of at least ln 2 − C on at least one arm. Any independently bounded additional errors subtract from that margin on their respective arms.

| Separate hypotheses at unit action transfer | Lower bound on one slope error, nats |
| --- | ---: |
| [Local scalar optical trace](q_radius.md) in two spatial dimensions | .44216 |
| Same identification in three spatial dimensions | .38575 |
| [Pointlike reciprocal signals](../row_27/q_cone.md), unit duration, energy on the rim supports | .54662 |

A [second finite bound](q_positive.md) covers every fixed positive semidefinite two-time scalar form in this density with unit static normalization, including extrapolation, under the pointlike hypotheses. No radius choice repairs this family on those hypotheses. This statement leaves the [full principal logarithm](q_generator.md), a different algebra of records, spatially extended control, nonlocal stress or an independent source contribution to be tested separately. The sign test needs the derivative profile on the named first interval. Conservation of its sum does not preserve that profile on another slice.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_joint` from the repository root.
