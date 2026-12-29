# One observer identifies a change at a distant catcher

Observer **32670721** compared the payments it made through one door under two equally funded preparations. Initially it paid 15 times in each. When the outside neighbour of station 33358336 began forwarding part of what it received, the observer paid 348 times on one preparation and 355 on the other. Reflecting the placement of the sources reversed the difference. The signs and relative sizes of these two differences identified **which of five remote stations** had the changed neighbour, without a measured distance, a conversion to seconds or knowledge of the observer's absolute gain. [Native journals](books.json.gz) · [Independent reader](read.py)

A [two-receiver follow-up](TWO_RECEIVERS.md) removes the single-change assumption and measures all six return fractions on a new apparatus, including a third fraction introduced only in the held trial.

## The two measurements

**2a and 2b.** Number the six working stations around the ring from 0 to 5. Observer 0 in this ring is physical register 32670721. On its continuing local book count just the payments it makes to its own exterior neighbour. That neighbour confirms each receipt. The other five ring stations in order are 33358336, 33363969, 33360896, 32674305 and 32676864. All begin with a resident. The mounting permits the six ring stations and the selected exterior neighbours to pay. The farther collectors accumulate their deposits. Each source mixture is admitted as one batch. The bank retains every holding, door and journal between the six batches on a mounting.

Earlier returns with all exterior neighbours held gave rates of 7/40, 3/40 and 2/40 at this one observer for a grant placed one, two or three ring contacts away. Thus one grant at 1 and four at 3 should give the same result as five at 2. Repeat with 5 and 4 in place of 1 and 2. In the third comparison grant once at 0 and four times at 2, against four at 1 and one at 3. Its calibration also uses the measured local value 18/40. All three comparisons balance on the initial mounting. These are contact labels. No identification of a hop with a physical length is needed. [Source mixtures and controls](PLAN.md) · [Original single-source measurements](../../README.md)

| Exterior neighbours allowed to forward | Copies of each five-grant mixture in its batch | First contrast | Reflected contrast | Contrast including a local source |
| --- | ---: | ---: | ---: | ---: |
| None | 40 | 0 | 0 | 0 |
| Only at the observer, 0 | 816 | 0 | 0 | 0 |
| Only at 1 | 816 | −7 | +7 | −56 |
| Only at 2 | 816 | −33 | +9 | +24 |
| Only at 3 | 816 | +16 | +16 | 0 |
| Only at 4 | 816 | +9 | −33 | 0 |
| Only at 5 | 816 | +7 | −7 | 0 |
| At 1 and 5 | 693 | 0 | 0 | −49 |
| At all six | 770 | −9 | −9 | −33 |

Each entry is a difference of actual payments. Each member of a pair receives the same funding. For instance, at 1 and 5 both remote comparisons give 315 against 315. The third gives **581 against 630**. For the separate mounting at the receiver alone the first two give 360 against 360 and the third gives 720 against 720. Reversing both the batch order and the scan order reproduces every total. The exact local issue and receipt sequences reproduce on bounded physical Level 202 collars of widths four and six for each programme. All 108 blocks close with the active sites back at their opening holdings and doors. The six ring observers' exterior payments also match the forecast in every block. [Acquisition](acquire.py)

## What can be located?

Let G be the earlier near-boundary response, measured in payments per door per admitted grant. Each forwarding neighbour returns a measured fraction r = 1/3 on a full turn. A single changed neighbour at k acts like admitting these returned grants at k. For a signed mixture w, the change at observer 0 is

$$
\Delta W_0=\frac{rG_{0k}}{1-rG_{kk}}\,(G w)_k.
$$

All terms in front of the last factor are positive for any return fraction between zero and one, excluding zero. The two near-calibration values of that last factor for the two remote source differences therefore specify the ratio and signs that the observer should see after an unknown single change. The five remote sites give different answers. Equal total funding cancels an additive reference per grant, and a common positive detector gain cancels in the ratio. Individual source strengths use the enrolled common grant unit. Opening the neighbour of the observer itself scales its whole row. No mixture comparison balanced on the original row can distinguish that change from a change of the detector's gain.

Symmetric forwarding at 1 and 5 explains why a third measurement helps. The two corresponding columns enter equally by reflection. On every remote source s, the original paid balance gives $G_{1s}+G_{5s}=3G_{0s}$. On a grant at 0 the sum is $3G_{00}-1$. The change scales the response to every remote source by the same factor, while the local source breaks the equality. The control at 1 and 5 tests this prediction on the same observer. Other combinations of forwarding neighbours can share readings. The single-change identification is conditional on its stated menu.

## What could look like an electric potential?

If the grants sampled one fixed radial profile at fixed physical separations, a gain and a common additive reference could be chosen separately on each mounting. Every initially balanced equal-dose mixture would still balance. The all-forwarding apparatus instead gives **531 versus 540** on each remote comparison. The native boundary response predicts both absolute counts. A source-dependent reference, a physical boundary field or a change in the physical separations would require a further measurement. This test concerns the paid response of a finite apparatus. OW-20 requires electric work at an independent range and an independently predicted coupling.

There is also an instructive ambiguity on a *single* mounting. Suppose the symmetric positive rates G directly gave a zero-reference inverse distance. Every four Euclidean positions would satisfy Ptolemy's inequality for $d_{ij}=1/G_{ij}$. It follows by inverting three points about the fourth and applying the triangle inequality. Positive factors assigned to the individual sites cancel in the three two-distance products. All 15 four-station sets violate the inequality on each of the original near, far and single-forwarding mountings. Allowing the zero of the response to move changes that conclusion.

For the two uniform mountings write a, b and c for the rates at one, two and three contacts. After adding a common reference B, put $d_1=1/(a+B),\ d_2=1/(b+B),\ d_3=1/(c+B)$. A three-dimensional construction exists if $d_3^2=d_1^2+d_2^2$ and $d_2^2\le3d_1^2$. Place the six sites on a circle of radius $d_2/\sqrt{3}$ in projection and alternate their heights between $\pm\tfrac12\sqrt{d_1^2-d_2^2/3}$. The reader brackets exact roots of the equality by rational bisection and checks the inequality throughout the final brackets. B is about 0.090283 for the near mounting and 0.084286 for the far one. Thus an inverse-distance fit can describe either set on its own. The equal-dose test reveals the change of profile between them. An independently ranged set of sources and an identified electric probe would decide whether the fit has physical meaning. [Earlier independent-ruler control](../../../../../radial_origin/independent_ruler/README.md)

Run `python3 -IBS read.py` for the journal and geometry comparisons. Run `python -IB acquire.py` with the simulator environment to reacquire both collars.
