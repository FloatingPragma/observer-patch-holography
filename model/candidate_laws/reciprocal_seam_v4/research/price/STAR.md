# How much does a filled star tell the receiver?

**The four-holder conversion fixes one sum. Even if the sum is known exactly, the earlier neutral and positive groups can still trade places in the price order.** This comparison keeps the original seven labels. It adds an operation outside v4 and changes total load.

[Conversion reports](../star/readings.json) · [Price calculation](star_bound.py) · [Bounds](star_bound.json) · [Checks](test_star_bound.py) · [Earlier regional comparison](../../../reciprocal_seam/openwave/row_14/recoil_account/README.md)

## Why four holders

Count colours, uppers and lowers as C,U,L. The double counts as one of each weak label. With electric charge Q and the continuous central generator Y of the [booked turns](../../CHARTS.md),

    Q = C − 3L,    Y = 2C − 3(U+L).

A change preserves these two totals exactly iff (ΔC,ΔU,ΔL) = k(3,1,1) for an integer k. Any nonzero k changes load by 5k. Reverse the process to take k positive. At least 3k holders must contain colours and at least k others must hold the weak labels. Equality at four forces four vacancies on one side and three colours plus a double on the other. This is a minimum for changing these counts without external compensation. Preserving the original unsigned load forbids any such change. Colour triality alone would be too weak, since adding a lone upper preserves Q and triality.

At a fixed double position the invariant colour ray is unique. Diagonal SU(3) turns require one of each colour. Exchanging two colour axes while negating the third preserves determinant and requires opposite amplitudes on the exchanged words. Thus the six leaf orders have alternating signs. The weak double occupies the determinant of the two weak directions, invariant under SU(2). Together the two determinants have trivial central action. The test checks all twelve booked pulse directions, with the unsigned sum as a failing control. It does not select which holder carries the double.

## A missing weak index is a physical four-stock comparison

Removing an upper from the ordered five-index determinant leaves three colours and a lower. Removing a lower leaves the three colours and an upper. With the alternating signs these two contractions give the weak part of the dual under the common determinant-one action. For colour and weak blocks B,W, set J = [[0,1],[−1,0]]. Then det(B) W J = J conjugate(W). This is the weak part of the exterior fourth power identification with the dual. It gives a transformation rule. It supplies no freely moving new elementary label.

At centre 0 with leaves 16,3,4, put the remaining lower at 0. The outward sum at 0 is −3, with +1 at each leaf. Even though the total is zero, three equal inward readings minimize the squared electric work and meet all four constraints, with zero external flux. The projected price is exactly 3/18 = **1/6**. Restoring the missing upper to form a double leaves these readings unchanged. A neutral hole can therefore carry a negative portable correction and still have nonnegative total regional price. Treating it like a neutral elementary label of zero electric cost would miss this possibility.

## What the star can resolve

Use the [isolated conversion](../star/study.py), with no other exchanges on its support. Let the portable corrections be c,u,l per colour, upper and lower, and u+l for a double. On any occupied placement they add δ = 3c+u+l. At a terminal count compare the fraction p filled, the change in mean conversion sign ΔX and the change in electric work ΔA on matched copies. For the supplied generator and an isolated work account starting empty,

    p δ = 6g ΔX − ΔA,    g = π/4.

This identifies δ whenever p is positive. The replay checks the raw balance to 2×10⁻¹¹ on 24 noninitial reports, including moving the double and changing the background. The central zero-background test fills with probability .999687 at count two. Count four gives only .000000241, so dividing by p would amplify errors. The residual limit describes numerical agreement. The calculated reports do not independently prove work isolation.

Grant **δ = 0** exactly. Adopt the same additive and nonnegative projected regional account as [the earlier price test](README.md). The single-holder bounds are u ≥ 0, l ≥ −1/6 and c ≥ −1/54. The neutral hole has total H = 1/6+3c+l = 1/6−u ≥ 0. Thus

    0 ≤ u ≤ 1/6,    −1/3 ≤ l−u ≤ 1/18.

The lower endpoint follows from the upper bound on u and the lower bound on l. The upper endpoint uses l−u = −3c−2u. Both are sharp.

| Correction on the region | (c,u,l) | Hole H | Neutral excesses on the earlier nine |
| --- | --- | --- | --- |
| Q/9 − Y/18 | (0,1/6,−1/6) | 0 | −27/1169, −187/1169 |
| −Q/54 | (−1/54,0,1/18) | 1/6 | 7697/21042, 4817/21042 |

The first assignment respects every regional bound since the lower holders require at least L/6 projected work. For the second, C colour holders have outward sum C across at most 3C links and require at least C/54. Both assignments vanish on the complete star and are constant in every fixed Q,Y sector. Even perfect coherent sign readings of these conversions leave them tied.

To force both earlier signs with .000616 field uncertainty and δ = 0, an **independent** lower bound on H above .160581783 would suffice. This threshold is sharp up to rounding. At each H in [0,1/6], c = H/3, u = 1/6−H and l = −1/6 attain the worst difference and respect regional nonnegativity. Merely remeasuring the hole's electric field cannot certify H. A separately calibrated weak turn with no hidden differential work could instead force equal upper and lower corrections. That premise does not follow from a booked turn. No rest mass or OW14 credit is inferred.

Run from the research root. Omit `--mounted` to check only the deposited source.

    m=model.candidate_laws.reciprocal_seam_v4.research.price
    .venv/bin/python -B -W error -m "$m.star_bound" --mounted
    .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_star_bound"
