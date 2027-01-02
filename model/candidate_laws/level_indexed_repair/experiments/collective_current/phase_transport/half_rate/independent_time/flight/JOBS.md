# Can a larger burst take longer?

**2a and 2b · OW-27 · same [five releases](README.md).** On both Level 202 placements we can drop the assumption of a fixed total delay on each direction. Allow an arbitrary constant flight price for every directed link and let each station respond differently to one, two or three jobs. **The measured comparisons force its handling times to agree across the job counts tested there.** Two particular handling differences survive on Level 5.

Keep the exact intake coincidence assumption and 80-intake cutoff of the [passage calculation](README.md). Add 65252 and 65163 (1616 and 1993 on Level 5), closing one more circuit. Count every job in the sending burst, including those addressed outside the panel. The reader checks that this count equals the size of the preceding intake for the matched payments, and that the jobs and matched intakes survive priority reversal.

Write $f_{uv}$ for travel from $u$ to $v$, with no reciprocity assumption. Suppose an intake followed by $b$ jobs at $u$ gives one burst after delay $h_{u,b}$. The same delay applies to all its outgoing payments. The duration equation for each link now uses $h_{u,b}+f_{uv}$. Work separately in each release.

| Panel | Number of settings | Matched payments | Directed flights | Handling prices | Rank modulo two in each |
|---|---:|---:|---:|---:|---:|
| Bounded Level 202 | 10 | 13,219 | 34 | 35 | 39 |
| Complete Level 5 | 5 | 5,899 | 34 | 37 | 39 |

Payments count each priority pair once. As before the rank of the integer constraints on durations over the reals is at least the displayed rank. The equations permit
$$
 h_{u,b}=H_u,\qquad f_{uv}=D+\phi_v-\phi_u-H_u.
$$
These span 30 dimensions, with 15 independent $H_u$, a scale and 14 independent shifts. The graph is connected with both directions on every link. The reader verifies an equal-price solution with the ordered intakes. Thus a small open set of these 30 parameters is feasible. On Level 202 there are at most $34+35-39=30$ dimensions left, proving the formula. In particular a fixed extra price per additional job at 65180 would fail.

On Level 5 use baseline handling and flights of 16. Increase the one-job handling price alone from 16 to 17 at 2045 or at 1948. Each change has a consistent increasing assignment of dates. Both stations also use other job counts. The two deviations are independent modulo the earlier 30 dimensions. Since $34+37-39=32$, these are the only possible exceptions. Both stations are leaves of this panel. Neither enters the circuit comparisons. The first ten primary returns through 2045 use **two** jobs there, so these exceptions also leave the early midpoint intact.

The common handling price at a station and its absolute flight times remain free. The argument allows dependence on burst size. Dependence on payload, door or a longer local history would require another test. It dates no event by the simulator's service order.

Run `python3 -IBS jobs.py` with the [reader](jobs.py) here.

## What could 65180 see?

Place the 15 observers at rest in a flat comparison chart. The reader checks two sets of positions on the same 17 reciprocal pairs. All links have length one, with unit light speed and handling one, so all intake-to-receipt intervals on those links are two. In the planar arrangement, 65180 sees 65157 and 65171 separated by 120 degrees. Placing only 65157 one unit above 65180 gives 90 degrees. Both descriptions preserve every tested edge delay and local intake. Their predicted direct ranges between 65157 and 65171 are respectively $\sqrt3$ and $\sqrt2$. A calibrated bearing or direct range there could distinguish them. The comparison concerns just this panel, with no assumption that all other contacts on the sphere have these lengths.
