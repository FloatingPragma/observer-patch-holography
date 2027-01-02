# Four yes-or-no answers recover the order information

**2a and 2b · bounded Level 202, opening 1512.** Keep the [23 possible exterior payments](MOMENTS.md#what-the-observers-report). Each observer in a group lists the incoming doors from **outside** in order, omitting all internal receipts. Pool those lists by worker. No relative order between workers and no gap lengths are supplied. Given the original setting, these reports predict all the internal receipt totals. Can the observers recover the order as well?

## Which bit to ask for

Ask **“Did the first new receipt enter through slot 0?”** An empty book answers no. Use the original enrolment, the exterior entry lists and the following answer only for the indicated group.

| Centre | Ask worker |
|---|---:|
| 0, 7, 18, 19 | No extra question |
| 3 | 127 |
| 8 | 117 |
| 1, 9 | 25 |
| 2, 6 | 5 |

This resolves the ordered lists of **all** local receipts up to clearance, hence the [full signed distinctions](MOMENTS.md#what-the-observers-report) given the original setting. Equal answers and entrance lists give identical books throughout the menu. The reverse is a projection. Even the four workers are necessary **in number** if each group can use one fixed question of the form “first at slot i?” at a member. For groups 3, 8, 1 and 6 the sets of workers with any sufficient first-slot question are pairwise disjoint. Selection and checking used the same archive. This is a finite compression result.

## Five differences which survive removing the entrance information

Index the original settings by $j=2m+[d=3]$ in the [mask and donor convention](MOMENTS.md#one-opening-at-a-time). At a given j let the residual be the conditional entropy of the complete receipt lists given the exterior entry lists for that group. Keep all 23 conditional probabilities positive. They can differ by setting. A group is active exactly when two payments give identical entry lists and different books. In each example the entire multisets of receipt slots still agree at every member. The first difference in the last column is on the named worker's **first receipt**.

| j | All active centres | Group tested | Two outside homes | Witness |
|---:|---|---:|---|---:|
| 0 | 3 | 3 | 203 and 205 | 127 |
| 2 | 3 and 8 | 8 | 195 and 197 | 117 |
| 13 | 9 | 9 | 199 and 201 | 10 |
| 10 | 1 and 9 | 1 | 199 and 201 | 25 |
| 14 | 2 and 6 | 2 | 207 and 215 | 5 |
| 15 | None | | | |

Start with positive setting weights and transfer probability from setting 15 to each of the other five shown, holding the exterior distribution at each setting fixed. For entropy conditioned on **both** setting and entry lists, the derivative is simply the difference in residuals. The displayed five-by-five table on centres 3, 8, 9, 1 and 2 is lower triangular with strictly positive diagonal. The four groups with no extra question have identically zero responses. These statements use support alone. If some probabilities approach zero, there is no uniform error margin.

## Why the zeros matter

Five independent responses might appear to pass the [six-moment condition](MOMENTS.md#six-moments-for-arbitrarily-placed-balls). But the five source vectors in six dimensions leave at most a line of coefficient vectors orthogonal to all of them. Every ball with zero response to all five must lie on this one line. Each regional gain must be fixed and nonzero.

Proportional vectors here describe **the same ball**. In flat space normalize the coefficient of $r^2$ to −1. The other compact coefficients give twice the centre vector and $b^2$ minus its squared distance from the origin, hence the radius b. In a regular positively curved patch normalize the four cosine and sine coefficients to unit length with the sign fixed by the positive uniform integral. They give the centre directly, and the constant coefficient is $-\cos(hb)$, fixing the radius. Thus even **two** of the four silent groups identified independently as distinct balls contradict this reading on the stated branch. A common spherical exterior would already [limit the rank to three](DISPLACED.md#when-a-single-shift-is-enough).

The four enrolled sets are distinct. Their identification with different physical balls is a further assumption. The test excludes interpreting the remaining order entropy alone as the specified compact response under that identification. Exterior ordering, noncompact contributions, other regional observables and independently justified boundary corrections remain possible. No conclusion about the existence of an excess gravitational source follows from this menu alone.

[Exact replay](entrance.py) · Run **python3 -IBS entrance.py**.
