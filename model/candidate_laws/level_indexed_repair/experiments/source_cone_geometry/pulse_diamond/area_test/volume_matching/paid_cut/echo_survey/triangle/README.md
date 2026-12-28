# Can three cut observers use their echoes as a triangle ruler?

Each pair of observers completed a two-way exchange from its enrolled cut receipt. Observers 312 and 444 disagree about their mutual round-trip count: 312 counts two receipt credits, while 444 counts four. Both count five to 724, and 724 counts five to each. The same six readings occur on source placements 10 and 11.

| Caller → responder → caller | First request received at responder (entry / credit) | First reply at caller (entry / credit) | Caller credits |
|---|---|---|---:|
| 312 → 444 → 312 | 4101 / 2049 from 511 | 4081 / 2039 from 371 | 2 |
| 444 → 312 → 444 | 4081 / 2039 from 371 | 4107 / 2052 from 511 | 4 |
| 312 → 724 → 312 | 3883 / 1940 from 641 | 4087 / 2042 from 371 | 5 |
| 724 → 312 → 724 | 4081 / 2039 from 371 | 3885 / 1941 from 813 | 5 |
| 444 → 724 → 444 | 3878 / 1938 from 813 | 4109 / 2053 from 515 | 5 |
| 724 → 444 → 724 | 4107 / 2052 from 511 | 3885 / 1941 from 813 | 5 |

**2a · The measured interval.** The callers start at local entry / credit 4076 / 2037 for 312, 4098 / 2048 for 444 and 3874 / 1936 for 724. Their first request issues are one entry later at the same credit in all cases. The responder generates a separate answer only after a positive incoming request. Its first outgoing answer follows one local entry later at the same credit. The caller needs a positive return to close the comparison. All six return carriers, entries, credits and ports match between placements. [Dated tickets and candidate reply paths](records.json)

Each responder's first outgoing reply lies on a forward paid path to the caller's accepted return. Persistent copies can also travel by other paths. In table order, the possible numbers of responder credits from hearing the request to issuing a contributing copy are {0,1}, {0,1,2}, {0}, {0,1,2,3,4,5}, {0,2} and {0,1,3}. The reader enumerates paths that leave the responder and reach the accepted return without revisiting that responder. The two placements agree on all these source tickets. Subtracting a later copy's waiting time from the caller's interval would also require relating the two observers' clock units.

**2b · What would a stationary distance predict?** Give each home one positive scale $u_h$ per receipt credit. Suppose the complete round-trip time on each side, after this scaling, is equal when measured from either end. The 312↔444 comparison requires $2u_{312}=4u_{444}$. The other two sides require $5u_{312}=5u_{724}$ and $5u_{444}=5u_{724}$. No positive scales meet all three equations. Multiplying each two-way reading by half a common speed leaves the contradiction intact. This excludes a stationary reciprocal side ruler made solely from these three constant clock scales and the measured full trip counts. Predicting a physical area would require an independent treatment of paths, waiting and directions.

**Preparation and controls.** The original eleven-plus-ten grant sequence begins each of the six separate single-request trials. After its clearance, the laboratory admits one unit at each of 312, 444 and 724 per continuation. All six replies require the first three-unit package. Their stop conditions are local receipts; the later funding serves to bound any missed events. A blank at each placement shows zero carried marks. Low action bits at every home and every enrolled stage's stop dates match across the six trials and their blank at fixed placement. [Plan](PLAN.md) · [Two-home survey with funding omissions and direct reference neighbors](../README.md)

Run `python3 -I -B measure.py` here to reproduce the native books using NumPy and the C toolchain, and `python3 -I -S -B verify.py` to check the receipts from the saved books with the standard library. [Native meter](measure.py) · [Readback](verify.py)
