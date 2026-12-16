# Does the full local history pick out the ball?

**No fixed schedule through write four gives the predicted ratio 4/5.** Only one schedule has positive entropy slopes for both source changes. Its ratio is .548102071. Fitting the rim or mixing two observation schedules can make a shape comparison pass.

[Calculation](history_shape.py) · [All 31 pairs of slopes](history_shape.json) · [Direct branch checks](test_history_shape.py) · [Profile and area calculation](profile_area.py)

## 2a · Keep every string

At Level 202 entry 1235 use [the same six-holder releases](local_price.md), manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Either 1370901768 or 1370899718 reads vacancy or upper on a fixed nonempty subset of local counts 0…4, from just before B. Include the disturbance of every measurement. Keep the whole string. Use separate copies per holder and schedule.

For each possible string with blank probability p on the uniform twenty-word input score −ln p. Its change of expectation K is the Shannon entropy derivative at that reference. The finite entropy change also subtracts relative entropy to the blank, whose first derivative is zero. Divide the high-minus-low scores by C=1/2048. The [two matched changes](crossing_bit.md) F and R have (c,2b)/C equal to (1,0) and (0,1).

The runner checks each effect on the full four-dimensional family. Its probability change is a c + d (2b), with exact rational a,d identical at both holders. Through four writes all effects are dyadic with denominator dividing 2²⁰. Zero blank support means a zero effect. Group equal blank probabilities only when evaluating the sum, using interval logarithms. Eight schedules give two zero slopes, 22 give opposite signs. For **0,1,3** the following rows and their bitwise complements give the entire table.

| String | p | a | d |
|---|---:|---:|---:|
| 000 | 1/5 | −25/16 | 13/32 |
| 001 | 3/20 | 33/16 | −21/32 |
| 010 | 3/40 | −23/16 | 63/128 |
| 011 | 3/40 | 15/16 | −31/128 |

Thus A=K(F)/C=(25 ln(8/3)−33 ln 2)/8 and B=K(R)/C=(21 ln 2−13 ln(8/3))/16. The predicted margin .8K(F)−K(R) is .0000253201 nats. On independent copies, 2³⁸ per holder, change and input sign would give simultaneous 99% Hoeffding errors below .00000719 per difference, using range ln(8/3) on eight means. These are calculated predictions and a sampling requirement.

## 2b · A radius and a schedule can each absorb the mismatch

Suppose the [measured action profile](../row_23/neutral_stress.md) supplies point weights for a common flat vacuum ball, and the [one-write guide calibration](../row_27/guide_scale.json) gives physical squared radii (7,1,1,7)h²/4 at slots 2…5 about the 34 midpoint. With x=r/h and x²≥7/4, the [ball kernel](offset_balls.md) and a common positive conversion require

    K(R)/K(F) = 1 − (3/4)/(x²−1/4).

At x=2 this gives 4/5, or 11/15 if the same pitch is laid out straight instead. Neither agrees. With x fitted to B/A the bent assignment gives 1.381906952. The field calibration alone supplies no proper radius.

For a separate control choose schedule 01 with probability w and 013 otherwise, independently of the source, and retain the schedule label. Its own entropy stays fixed. Schedule 01 gives (−L,L/2) with L=ln(7/3). Thus w=(.8A−B)/[1.3L+.8A−B] ≈ .044961075 reproduces 4/5 with positive slopes. This is a tuned detector. A physical implication needs an independently identified regional register, geometry and normalization.

## Move the observation to the next holder

On fresh copies apply the **same schedule** at 3 instead of 2, or at 4 instead of 5. Use the full string with its own uniform-launch probabilities at that holder. Let X and Y be the changes in K(F) and K(R) on moving inward. The [equal enclosing radii test](profile_area.md) needs X>0 and either 2Y=X or Y=X according to the measured distances. **Ten schedules have X=Y=0. All 21 others give opposite signs.** For example, 013 gives (X,Y)/C = (−3.236423,1.002392). The same neutral turns give the same result across the three listed registrations. Errors under .00001 nats per K suffice to retain the opposite signs in all 21 cases.

The runner uses the actual rational F and R inputs and independently tests the two matched directions invisible to the site profile. At 3 and 4 **every** schedule reading both 0 and 4 detects a further direction in the entropy slope. For the remaining 23 schedules the entire history law depends only on c,b, and interval evaluation gives 125Y+42X≤0. Even a common source-independent lottery among these 23 with the schedule label retained obeys this inequality.

**Timing control.** The two hidden responses for 014 and 034 are opposite multiples of one vector, as checked on the two-dimensional kernel. Mix them to cancel it, then add 124 to set Y/X. The resulting probabilities in order 014,034,124 are (.513359854,.122540726,.364099420) for 1/2 and (.512121715,.122245178,.365633107) for 1, rounded. Both give X>0. Tuning separately can reproduce either ratio. One common such procedure gives identical shifts on every registration. This tests a proposed identification of the local history entropy with the regional modular reading. The latter requires its own algebra.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.history_shape`.
