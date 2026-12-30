# A separately purchased ruler tests the photon mass interpretation of the static counts

**At six source stations, the independently priced ranges give a middle response larger than any positive mixture of free-space Coulomb and Yukawa potentials predicts from its two neighbours.** This holds at all four survey budgets on both symmetric mountings, on complete Level 1 and bounded Level 202. The registered boundary response still predicts the single-launch counts. This tests which field description these receipts support and which definition of distance it uses. [Six-station prediction](../README.md) · [Survey specified before acquisition](PLAN.md) · [New bilateral books](books.json.gz)

### The observers and their two purchases (2a and 2b)

Station 0 here is 32670721, the local source on the ring. Moving one, two and three places gives receivers 33358336, 33363969 and 33360896. The earlier measurement counted each receiver's outward payments per individually cleared grant from station 0. The new survey restores the same source-off opening and lets one of the six stations buy a whole batch at once. All stations can spend until clearance. Six buyers give six columns. The blanks have no receipts. Each buyer's and receiver's own credits and debits date its book. The payees confirm every ring issue and each ring receiver confirms its payers. The native acquisition checks equality across collars of 18 and 24 contacts and checks every used sink edge against the physical drain rule.

Use the geometry team's squared work distance. If funding buyer j with N grants adds C(i,j) issues at station i, then $3N d_{ij}^2=C(i,i)+C(j,j)-C(i,j)-C(j,i)$. The batches share the apparatus with the static releases. Their work prices are acquired separately, with no fit to the measured static rates. [Geometry team's ruler](../../../../../source_cone_geometry/free_release/ticket_times/in_flight/README.md) · [Acquisition](acquire.py)

| Level 202, 96 grants per buyer | Three squared ranges from 0, in units of 1/288 | Second and opposite ranges relative to the adjacent one | Ratios inferred from the static 3D Coulomb fit |
| --- | --- | --- | --- |
| Exterior neighbours initially vacant | 189, 281, 310 | 1.2193, 1.2807 | 1.6050, 1.8911 |
| Exterior neighbours initially funded | 190, 283, 311 | 1.2204, 1.2794 | 1.5726, 1.8636 |
| Only 0's exterior neighbour initially funded | 191, 282, 309 | 1.2151, 1.2719 | Earlier held rate excludes this fit |

### Can adding massive components reproduce the middle reading?

At the three purchased ranges $r_1<r_2<r_3$ compare the measured static rates $g_1,g_2,g_3$. Test any common offset plus a nonnegative mixture of kernels $f_\mu(r)=e^{-\mu r}/r$ with $\mu\ge 0$, including zero. This is a specific free-space potential model for one source with common receiver gains. The derivative magnitude is $(1+\mu r)e^{-\mu r}/r^2$. Relative to the massless derivative its prefactor decreases with range. Thus the fraction of the full decrease occurring between $r_2$ and $r_3$ is largest for the massless component. Each component obeys the same inequality, so any positive mixture obeys it after summing. A common offset cancels. [Static field kernel](https://hep.physics.illinois.edu/home/serrede/P436/Lecture_Notes/P436_Lect_21.pdf#page=8)

$$g_2\ \le\ g_3+(g_1-g_3)\frac{1/r_2-1/r_3}{1/r_1-1/r_3}.$$

At dose 96 the Level 202 near rate is **0.075000** against an upper prediction of **0.0724142**. The far rate is **54/385 ≈ 0.140260** against **0.133486**. Even allowing each of the three rates to change independently at fixed purchased ranges, the maximum error must reach at least half the excess. The reader verifies the sign exactly by comparing rational squared expressions at all four budgets (24, 48, 96, 192). The bound fails for the measured rates on 23 of 24 panels. The remaining panel, the single returning neighbour on Level 1 at dose 24, lies below the upper bound and still differs from a pure Coulomb response.

The [other range calibration](../work_ruler/README.md) lets each grant clear separately and restores the residents between launches. On the same near mount the original cycles give squared ranges 11/20, 3/4 and 4/5. They put the second station at 1.1677 adjacent ranges, against 1.2193 on the 96-grant batch at Level 202. No common change of scale aligns both independent ratios on any of the 24 batch panels. On these symmetric restored cycles $d_{0i}^2=2(G_{00}-G_{0i})$ exactly, so their distances and payment rates are algebraically related. Their successful forecast of work at two fresh catchers concerns the measured guide and returning boundaries. It is consistent with the free-space exclusion.

### Can the work distances themselves be Euclidean positions?

The fifteen squared distances on each of the 24 panels have Euclidean affine dimension five. To reduce it to three requires an error in at least one squared distance greater than **10% of that panel's largest squared distance**. For the exact check, let D contain the squared distances. On zero-sum vectors, the centred Gram form is $-D/2$. On the four-dimensional span of the differences 0−2, 0−4, 1−3 and 1−5, exact elimination gives $-v^TDv>5\epsilon\|v\|^2$ with $\epsilon=\max(D)/10$. Changing every off-diagonal entry by at most $\epsilon$ perturbs the form by at most $5\epsilon\|v\|^2$ because each row has only five such entries. The Gram form stays positive on that span. A separate test on the whole zero-sum space gives five positive directions even at 8% error. These percentages concern squared work distances among the six surveyed stations.

An electromagnetic model on a bounded domain can have a different Green function. A curved geometry or another independently calibrated physical ruler can give different ranges. The earlier [zero-mass support implication](../../mass_support/README.md) uses a specified ring operator; the present comparison tests its proposed free-space interpretation on the measured ruler. Neither these static rates nor the work ranges alone identify the mass of a propagating photon.

Run `python3 -IBS read.py` for the exact comparisons and `python3 -IB acquire.py` for the two-level native replay.
