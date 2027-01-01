# One payment at 23 restores the earlier response

**2a and 2b · Bounded Level 202, seed 1486.** Compare two stops of a funded history, with one extra unit at 8 between them. On the later copy, add one unit at 23 and let the workers finish. All six last directions return to their earlier values. In a fresh test the workers reproduce **every outlet count** from the earlier copy. Without the restoring unit the test differs on 316 of 320 comparisons.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=restored-bill) · [Earlier copies](FOREST.md) · [Later copies and controls](after_grant.json.gz) · [Native acquisition](after_grant.py) · [Reader](grant_pair.py)

## Which copies can be compared?

Use the [59](shift59.json.gz) and [83](shift83.json.gz) histories, with $m$ the corresponding spacing. At 8 count payments from 19. Use the earlier stops at $t=24,25,26,27$. On the continuing history give 8 the scheduled unit at receipt $m$. Take new copies at $t+m$. At every stop verify that 23 has received the same number of payments from 40. These counts specify local events. They do not assign an elapsed duration.

Hold the sponsors on the copies and complete all outstanding payments. On one later copy add one unit at 23 and finish again. On a control omit it. Test each copy with one unit apiece at 8 and 23 and compare all 18 outlet counts. Both paces and priorities give the same 320 matched results. Both traversal orders agree. The 80 openings and four cuts give equal counts by design. Cuts along one history are correlated. These follow-ups check the earlier prediction that the 320 [allowed lists](FOREST.md#why-there-are-exactly-320-possibilities) would each occur once after the grant. The restoring operation was tested after inspecting that comparison.

## Why the response returns

By [order independence](DISCHARGE.md#why-the-two-stages-matter), calculate the later list by starting at the earlier discharge and supplying $m+1$ units to 8 and $m$ to 23. Outside payments never return to the six workers except through the specified inputs. For every earlier list the reader checks that four units apiece restore all next doors after discharge. Both spacings leave three pairs after removing these groups of four. The scheduled grant at 8 leaves the equivalent of **four at 8 and three at 23**. Adding the missing unit at 23 restores the earlier next doors at reserve. The issue counts and earlier writings remain in the books.

## A test with just the two stops

Before adding the restoring unit, let 23 read its own last payment. It went to 38, 10 or 40. The paired counts are

| Earlier / later | 38 | 10 | 40 |
|---|---:|---:|---:|
| 38 | 0 | 54 | 34 |
| 10 | 0 | 0 | 88 |
| 40 | 88 | 34 | 22 |

The one-stop frequencies agree exactly. The pairs already distinguish the order. Moreover **every nonconstant real score of this one direction has negative covariance**. Subtract the score of 40 and write $x,y$ for the other two. Multiplying the covariance by $320^2$ gives $-7744(x^2+y^2)+1792xy$, strictly negative away from the origin. A stationary positive self-adjoint transfer between these observations would require a nonnegative result. This excludes that identification of this driven comparison, even if the observer keeps only a bit. A reversible operation on the responses need not give positive correlations. This test supplies neither an energy scale nor a test of free evolution.

Run `python3 -IBS grant_pair.py` here. With simulator dependencies `python3 -IB after_grant.py` checks the new copies against the archive.
