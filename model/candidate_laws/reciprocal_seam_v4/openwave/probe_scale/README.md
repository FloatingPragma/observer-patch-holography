# One charged source at three wave numbers

**Level 1 observers 2, 5, 7 and 4 recover the same signed electric response, 1/108, at π/4, π/2 and 3π/4 per link.** They can distinguish an increase confined to the shortest wave and a change that mixes two waves. The first pulse alone misses the second change completely. The result excludes running of this particular displacement price on the guide. [Row 23](../row_23/README.md) remains open for an effective interaction with a predicted onset at a measured charged scale.

[Experiment](response.py) · [Records and source hashes](response.json) · [Independent checks](response_test.py) · [Registered evolution](../../SPEC.md)

## Which comparison sets the scale?

Use the open path 2→5→7→4 from the Level 1 archive, seed 2026120113. The archive supplies the contact graph and priorities. The launches and fixed exteriors are supplied follow-ups. Each holder counts its continuing records from release, waits included. Priority 1 puts 5–7 first. The disjoint pairs 2–5 and 7–4 follow at priorities 10 and 16. All other contacts and faces stay fixed. Each reading uses fresh copies stopped at the specified count.

First calibrate a discrete spatial ruler with a neutral upper in vacancies on the same path. In path order i = 0,…,3 prepare amplitudes cos((i + ½)k)/√2 for k = nπ/4, n = 1, 2, 3. At release the odd exchange probability on a link is half the squared difference of those two amplitudes. The three probabilities sum to .292893, 1 and 1.707107 respectively. Thus arccos(1 − sum) recovers k independently of any charged response. The preparation supplies the signs. Counting each link equally is the metric convention.

The corresponding normalized **link** patterns q have components sin(jk)/√2 for j = 1,2,3. Indeed the forward difference of the prepared amplitudes is −√(2 − 2 cos k) q. For B the forward difference matrix, B Bᵀ q = (2 − 2 cos k) q. These three columns form an orthogonal matrix Q. They are standing waves of the open path. The scale does not require periodic motion, a fitted speed or a global clock.

## A single impulse contains all three waves

Put a lower at 5 and three identical colours at the other holders. Their charges in thirds are −3 and +1. Initialize each oriented link with the sum of charges to its left, including the left endpoint. Add an integer vector u to these three fields. For each component use the corresponding circulation below in the indicated direction, reversing for negative sign.

    2 → 5 → 21 → 62 → 24 → 2
    5 → 7 → 6 → 20 → 23 → 21 → 5
    7 → 4 → 8 → 11 → 9 → 6 → 7

Each loop uses exactly one active link. Its net divergence is zero at every holder. Other holders can remain vacant. The bypass fields change between settings and stay fixed during a trial. Their registered electric squares give only a common phase. This removes a change in external charge inventory from the [two-pattern comparison](../calibration/SCREEN.md). No equality of preparation work is assumed.

Compare both signs of u = (1,0,0). Its overlap with the three columns of Q is (½, 1/√2, ½). All three have the same charged preparation, detector and calendar in this comparison. The two other unit inputs check whether the waves mix. For a general symmetric linear response, two inputs could miss an arbitrary multiple of the projector onto their common perpendicular. Three independent inputs suffice.

## How the pairs measure a signed price

On each pair after its first visit read the probability m that the lower is on the pair, p that it reached the far endpoint from its launch side, and o that exchange is odd. These are the three columns in each record, in left, middle, right link order. The middle pair reports at count one, the others at count two. Each destination starts empty of the lower before that visit. The other branch has identical colours on this pair and contributes zero odd weight. No intermediate measurement or selection of successful hops enters.

Write D for the diagonal price with the lower at the right endpoint minus the price at the left. Let s be +1 for a rightward transfer and −1 otherwise. Within this two-word block the exchange contribution is g(I − swap) and the other simultaneous exchange acts trivially. Conservation of the block generator gives

    g m = s D p + 2g o,
    D/g = s (m − 2o)/p.

Every deposited p exceeds .2. The dimensionless ratio needs no turn choice. The prices use the common [charge calibration](../slice202/intrinsic.md) of g per matched count, transferred to this guide. Equal count units are assumed.

Moving the lower right increases just that link's field by four. For a fixed symmetric quadratic price Eᵀ K E plus a fixed linear term and any setting-dependent common offset, the three measured gaps obey

    D(u) = D(0) + 8 K u,
    y(u) = [D(u) − D(−u)]/16 = K u.

This identity follows by subtracting the prices at E and E + 4eⱼ for each crossing j. It removes a fixed unknown field zero. It assumes no coupling between the bypass and the internal fields. The registered sum of squares satisfies these hypotheses and gives K = I/108 exactly for any such displacement. The signed response is measurable wherever the transfers resolve. The three y columns determine K without imposing diagonality. Agreement with the declared square is a test of its recovery.

## What could the detector have missed?

The table gives entries of 108 Qᵀ K Q. Both controls use altered diagonal prices solely to test the detector.

| Trial | Long | Middle | Short | Long to short |
|---|---:|---:|---:|---:|
| Registered | 1 | 1 | 1 | 0 |
| Lower launched at 7 | 1 | 1 | 1 | 0 |
| Add (q₃·E)²/432 | 1 | 1 | 1.25 | 0 |
| Add E₂²/432 on the middle link | 1.125 | 1 | 1.125 | −.125 |

For the last control E₂ = ±2 throughout both signs of the first impulse, at every lower position. The added price is a scalar on that entire trial. Even perfect readings of the first impulse would miss the change.

Reserve u = (1,1,−1) for prediction. Take D(0) from the mean of the first reversed pair and add 8 K u. With w² = g² + D²/4, the transfer probability is m(g sin(w)/w)². The middle transfer splits the two outer branch weights. The conservation equation predicts o. At the middle contact the prediction and registered reading agree at .4764327401, changing to .5235672599 for the launch at 7. The simulated and predicted records agree within 10⁻¹² throughout the positive held setting. The response also predicts the held reversal difference.

An independent calculation uses the two complex rotation amplitudes for each block. With ±.00001 absolute error on each m, p and o, the exact path basis and [bounded gain](../slice202/turns.md) in [.78528,.78552], interval inversion places every scaled matrix entry within .005 of its tabulated value, including the other zero off-diagonals. The gain bound uses a 1,200-radian search limit. The error budget is a resolution test on model probabilities.

This comparison separates the electric price from the subsequent response of mobile matter. It gives no physical momentum transfer calibration, no lightest charged threshold and no exclusion for a dressed interaction. A price outside the quadratic class can agree on these finite settings.

## Replay from the repository root

```sh
P=model.candidate_laws.reciprocal_seam_v4.openwave.probe_scale
python -m "$P.response"
python -m pytest -q -o consider_namespace_packages=true --pyargs "$P.response_test"
```

Add `--mounted` to the first command to compare the archived wiring and manifest against the mounted release.
