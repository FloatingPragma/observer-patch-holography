# Two opposite changes on one dated region

**Can the volume be held fixed without knowing a conversion to metres?** For the **mean** of the reconstructed volumes, two opposite signs suffice. No single trial has to keep the same list of payments. The signs for physical volume and permission to apply the entropy bound to this mean still need evidence.

## The records

**2a and 2b · Bounded Level 202, opening 1501.** Use the same 11 grants at 26 and 10 at 144 after the four source grants. Start with (34,1,645), issued by 34 at entry 3865, credit 1931 and received by 57 at entry 3854, credit 1926. Close with pulse 9, issued by 45 at 3873, credit 1935 and received by 66 at 3934, credit 1966. All four dates repeat in each trial. Reconstruct the interval from matched payments and local order. [This opening](../../volume_matching/README.md) differs from the pulse 8–9 region.

| Source change | Payments in interval | Separate issue and receipt events | Largest mutually unordered set of payments |
|---|---:|---:|---:|
| 6 → 7 | 286 → 290 | 564 → 573 | 4 → 4 |
| 15 → 14 | 290 → 287 | 574 → 567 | 4 → 4 |

The first move adds exactly **U** = {(78,2,644), (82,1,640), (111,2,642)} and **e** = (111,1,642). The second removes exactly U. Keeping issue and receipt separate changes the counts while preserving strict inclusion in both comparisons.

The funding homes identify each setting from their own net issues. In the selected books, both {8,53} and {19,78} can distinguish the four settings. Among eligible observers, no individual suffices and 36 pairs do. This assumes the pooled selection of entries by membership in the interval. A listener’s ability to select all those entries alone is untested. [Readings and witnesses](records.json) · [Retrospective protocol](PLAN.md)

## A prediction without the volume scale

Supply probabilities (1,3,1,3)/8 in the order (6,7,15,14). Assume the two proper spatial volume differences are u > 0 and −v < 0, and the means are affine in the exposure. Transfer probability wδ from 6 to 7 and (1−w)δ from 15 to 14, with w = v/(u+v). Then the mean volume change is exactly zero. With equal positive volume per ticket w = 3/7. An observer can also obtain w independently by comparing the two volume differences.

Each transfer has regional Shannon entropy derivative −ln 3 per unit probability. If this is the varying entropy and the reference is stationary for this mixture at fixed mean volume, write a = η(A₇−A₆), b = η(A₁₄−A₁₅) for the normalized differences of an independently defined boundary area with η > 0. Then

    w a + (1−w) b = ln 3,    so max(a,b) ≥ ln 3.

Any function only of the measured width gives zero twice. A constant area per ticket also gives zero in the combination with uniform ticket volume. The strict order count changes by 43/7 in that combination. A positive change alone does not calibrate an area.

**Allowing error.** Reverse the transfer by δ = 1/8 toward the rarer alternatives. Each pair has total probability ½. With h the binary entropy in nats, concavity gives

    ΔH = [h(¾−w/4) + h(¾−(1−w)/4) − 2h(¾)] / 2
       ≥ [ln 2 − h(¾)] / 2 = g ≈ 0.065406.

The two chords contribute at least wg and (1−w)g. If the reference is within s of the ceiling and residual volume error can raise that ceiling by at most d, then g ≤ s + d + max(a,b)/8. In particular width requires s + d ≥ g. This finite test needs a bound on the ceiling shift, even if the volume mismatch is small.

## What would a contribution from each ticket require?

Suppose volume and normalized area add with fixed positive volume and nonnegative area per ticket. Put v = V(U), u = v + V(e). Then w < ½. The area combination is w Aₑ − (1−2w) Aᵤ in normalized units. Stationarity forces **Aₑ ≥ (2 + V(e)/v) ln 3 > 2 ln 3**. A passing control at equal volume assigns each member of U an area of ln 3 and e an area of (10/3) ln 3 in these units. This constructed control shows what the test can distinguish. It supplies no physical assignment.

## Holding each funding probability fixed

An exploratory check uses all eight settings at the [original exposure](../README.md) with t = ½. Each pair now has mass ¼. The complete selected records coincide for 2 and 3. Groups {7,53,578} and {8,11,111} each separate all seven visible classes. Add a signed transfer (1−2w)δ from 2 to 3. It exactly cancels the change in the first switch probability and leaves all other individual probabilities fixed. Any area or volume determined by these regional records is blind to this extra transfer, as is the regional entropy. The derivative test is unchanged. For the finite test use δ = 1/16 and g/2. The joint probabilities for all pairs of switches cannot also stay fixed along this direction.

The [Lean lemmas](VolumeBracket.lean) check compensation, the bound from the two chord inequalities, the exceptional ticket and the sign test for the [other pulse region](../../volume_matching/paid_cut/matched_emission/bundle/README.md). They do not derive entropy identification, stationarity or an admissible volume constraint. The [fixed-volume results](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FixedVolumeRulers.lean) do not authorize replacing a fixed volume in each realization by a fixed mean. The next measurement is a spatial volume comparison independent of membership on these same four settings, followed by an independent transverse reading. No gravity strength or galactic excess follows yet.

Run `python3 -I -S -B compensate.py` here. [Reader](compensate.py)

The [branchwise survey and finite stock](matched_survey/README.md) test volume matching for each source pair and compute the actual stock slack at the supplied odds.
