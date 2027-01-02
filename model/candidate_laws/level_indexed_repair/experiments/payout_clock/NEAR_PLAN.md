# Can a delay at the switch hide a price for later visits?

**2a and 2b · level-indexed repair v0.1 · complete Level 4.**
Follow-up after seeing the [long returns](RING_PLAN.md).
The final law remains open.

The four postings at 4468 followed the forecast on the
long routes. But suppose door 0 at 4466 adds a fixed delay
relative to door 2. A change in that delay can offset
a change in the price of revisits on **both** long trees.
Each tree makes 766 more repeat visits than either loop.

Before running the short comparison, keep the same setup,
switch, controls and full predictions as in the long test,
replacing only the five lists with `nearby.json.gz`.
The decompressed SHA-256 is
`6834fdaf3e607443aaa853529dd0042865975a7c605e0a24b3d4a88fd7eaf2c6`.

| Route | Payments | Once | Twice | Three times | Predicted return at 4468 |
|---|---:|---:|---:|---:|---|
| Reference | 14 | 11 | 1 | 0 | Fixed through 4427 |
| Short loop | 12 | 9 | 1 | 0 | 4471 then issue |
| Long loop | 16 | 13 | 1 | 0 | 4427 then issue |
| First tree | 14 | 2 | 4 | 1 | Both before issue |
| Second tree | 14 | 3 | 2 | 2 | Both before issue |

Each tree should now make only five extra repeat visits.
If the predicted orders hold, subtract the two constraints
to eliminate the unknown switch delay. With first visits
priced at one and later ones at b, predict that
$761|b-1|<4$ is necessary. Test sufficiency too. This
requires a stable delay difference and common prices
across the two sizes. No claim about physical seconds.
