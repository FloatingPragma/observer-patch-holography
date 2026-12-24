# Can receivers measure the response on one ordinary release?

[Hinge Pairs](README.md) · [Plan and initial failure](LINK_PLAN.md) · [One release](link_single.py) · [One contact](link_pair.py) · [Independent comparison](link_response.py) · [Tests](test_link_response.py)

**Yes.** With contacts and the first two arrivals matched, the observers can recover the common integer gain and the response at every home. Every five-sided ring gives a calibration. On both Hinge Pairs and [Hinge Corners](../hinge_corners/README.md) the resulting predictions agree with all **13,600** later totals per law. The final law remains open.

**2a and 2b · OPH-09 and OPH-11.** All homes compare received integers. Supply the grouping into arrivals and the two lanes that face one another. Within a lane the three slots can be shuffled independently. A gain in this experiment converts packet values. A response is a dimensionless coefficient. Neither measures proper duration. To infer a clock rate we still need independently matched events and a test that separates travel from local delay.

## 2a · One ordinary release

Call the sum of the three words received at $i$ from $j$ on the first arrival $x_{ij}$. Write $u_i=\sum_j x_{ij}$. Let $y_{ij}$ be the sum received **at $j$ from $i$** on the second arrival times the sign heard there from $i$ on the first. The launch counts are positive so that sign removes the orientation. With gain $G$ and response $h_i$ the [rule](kernel.py) gives

$$
y_{ij}=2G h_i u_i-G x_{ij}.
$$

Indeed the two internal directions around the corners contribute opposite totals on the first delivery. So does each extra pair. The sum of the three corner means is therefore $h_i u_i$. Reflection doubles this sum and subtracts the input on the chosen side. This proof uses equal local weights across the three corners and the specified launch. It needs no relation between $h_i$ and the number of repairs.

1. For two inputs $x_{ij}\ne x_{ik}$ divide the negative difference of the replies by the input difference. This gives $G$. On a ring of five homes the two incoming signs at some home must differ. Otherwise the common incoming sign would have to alternate on an odd cycle since the two readings of each side have opposite signs. Thus each of the twelve original rings supplies a comparison. The reader needs no ring labels. It checks all unequal inputs and requires one positive integer gain.
2. Share that gain. On each contact estimate $h_i=(y_{ij}+G x_{ij})/(2G u_i)$. A tree contains at most two sides of any triangle. Thus the sum of the three launch counts at any home is 6, 8 or 10. The three magnitudes entering $u_i/G$ lie between 6 and 10. Even the two smallest together exceed the largest, so $u_i$ cannot vanish. Require all three estimates to agree.
3. At a home with three equal inputs, matching replies give only one equation for the two local parameters. Keep that ambiguity until another home supplies $G$. A damaged reply that disagrees with the other comparisons fails the test.

The [trial](link_trial.py) gives the reader only two deliveries from a fresh release on each level. It withholds arrivals 3 to 10. Both kernels execute the full repair and compare the update with an independent packet calculation at each delivery. After scoring, the measured gains are 315 on Hinge Pairs and 5 on Hinge Corners. The respective rates agree with $1/(5+2r_i)$ and $1/5$, where $r_i$ counts reversed sides. The launch totals provide a separate check of that count. No rate was selected from a list.

| Level | Tree root | Opening | Homes with a direct gain comparison | Withheld totals correct per law |
|---|---|---|---:|---:|
| 0 | 0 | 14130274 | 17 of 20 | 160 |
| 1 | 12 | 14130275 | 77 of 80 | 640 |
| 2 | 7 | 14130276 | 304 of 320 | 2,560 |
| 3 | 5 | 14130277 | 1,181 of 1,280 | 10,240 |

Tree priority is reversed on Levels 1 and 3. [Hinge Pairs receipts](link_single.json) and [Hinge Corners receipts](../hinge_corners/link_single.json) give the digest of each kernel trace and the number of opposite comparisons around each original corner.

## 2b · What if only two neighbours can confer?

Without the shared gain, change the opening. Give each home a sign and multiply each side by the signs of both ends. All corner votes stay fixed because each home appears twice in each affected ring. The same repairs therefore occur, even though the signs the receivers hear can change. Run the entire rule on every opening. The sign choices belong to the controller.

Across these preparations plot $y_{ij}/x_{ij}$ against $u_i/x_{ij}$. The slope gives $2G h_i$ and the intercept gives $-G$. For just one side, reverse one outside neighbour at each end on the second preparation. The [absence of triangles](../hinge/packet_clock/SYNDROME.md) ensures that the two changes can be made together. The shared input stays fixed and both totals change. Repeating an unchanged exposure fails to identify the slope.

**Four preparations suffice for every contact at once.** Give any two homes sharing a neighbour different colours. Each has at most six such conflicts. Seven colours suffice by greedy assignment. Use the columns $(1,\pm1,\pm1,\pm1)$ from the three bits of each colour. Any three different columns are independent because a line through two cube vertices contains no third vertex. The common sign of the central home in each row cancels from the ratios. If $u_i/x_{ij}$ were constant the three columns of the neighbours would be dependent. This proves identifiability on every side. The two directions must agree on gain. Each of the three sides must give the same coefficient for a given home.

## 2a · A second derivation from three arrivals

The earlier [panel comparison](link_response.py) needs more exposures. It uses a gain supplied by a [differential measurement](../hinge_corners/read.py) on the first preparation. It tests a different relation by predicting the third total after sign averaging.

Divide arrival $t$ by $G^t$ for this derivation. Write $q$ for launch sums, $U_t$ for external totals, $m_t$ for sums of corner means, $H=\mathrm{diag}(h_i)$ and $A$ for the signed incoming adjacency. The [two-step rule](README.md) gives

$$
m_0=q,\quad m_1=HAq,\quad m_{t+2}=2HA m_{t+1}+m_t,
$$
$$
U_0=3q,\quad U_1=Aq,\quad U_{t+2}+U_t=2A m_{t+1}+6m_t.
$$

The second identity follows by summing the external slots of the two-step rule. This is the recurrence used by all three predictors, with powers of $G$ restored in integer units. In particular

$$
U_2=(3I+2AHA)q,\qquad U_3=(A+6HA+4AHAHA)q.
$$

Use sign columns orthogonal for any two homes within four contacts. The controller colours the fourth power of the contact graph greedily, then takes distinct columns of a Walsh matrix for the colours. There are at most $3+6+12+24=45$ conflicts per home, so at most 64 exposures suffice. Changing signs conjugates $A$ by the diagonal sign matrix. On each walk the intermediate signs cancel. Averaging the second reading at $i$ therefore keeps only paths back to $i$. Averaging the third times the first sign received from $j$ keeps only paths ending at $j$ in row $i$.

Let $s_i=\sum_{j\sim i}h_j$. Then $\overline{U_{2i}}/q_i=3-2s_i$. With $\gamma_{ij}=\overline{A_{ij} U_{3i}}/q_j$,

$$
\gamma_{ij}=1+6h_i-4(h_i s_i+h_j s_j-h_i h_j).
$$

A walk of length three to an adjacent home must backtrack since there is no four-cycle. Subtract the walk that backtracks twice from the two lists. Reversal of one side contributes a minus sign. Thus $\gamma_{ij}-\gamma_{ji}=6(h_i-h_j)$. Knowing this difference leaves a common shift. Its derivative in either equation is $6-4(s_i+s_j)+4(h_i+h_j)>0$ for positive rates and measured $s_i+s_j<3/2$. Solve the resulting quadratic exactly and reject a missing compatible rational root.

## 2b · Held predictions on other openings

Keep the same levels and roots, with ordinary tree priority. Each row below covers 2,550 contacts. The first mode used 16, 32, 32 and 32 exposures. The second used four on every level, with another opening to check the first contact separately in two exposures. For both, a separate sign mask uses the low bit of the generator at opening plus 1,000. Predict all nine subsequent totals on that release using only its first delivery, the measured coefficients and the supplied contacts.

| Calibration | Openings in level order | Correct on each law | Misses with constant $1/5$ on Hinge Pairs | Misses with constant $1/5$ on Hinge Corners |
|---|---|---:|---:|---:|
| Three arrivals | 14130266 to 14130269 | 15,300 | 15,005 | 0 |
| Two arrivals | 14130270 to 14130273 | 15,300 | 15,011 | 0 |

The first forecast at Level 0 failed on both laws. Taking slot zero at three different neighbours can select the same corner repeatedly. On Hinge Pairs it gave 9 at home 0 instead of 8. Sum all slots at one neighbour instead and require agreement across neighbours. The first three levels of the longer comparison are replays after this correction. Level 3 and the two shorter protocols used fresh openings. Counts of homes affected by the slot mistake are retained. The withheld totals concern the same repaired memory under changed signs. They do not test transport to an unknown medium.

Each receipt under [Pairs](link_panel.json) or [Corners](../hinge_corners/link_panel.json) hashes the concatenated binary SHA-256 digests of the kernel traces in row order followed by the held release. The four-row receipts for [Pairs](link_short.json) and [Corners](../hinge_corners/link_short.json) insert the separate exposure for the first contact before the held release.

```sh
for mode in single short panel
do
  python -B -m model.candidate_laws.hinge_pairs.link_trial --mode "$mode"
  python -B -m model.candidate_laws.hinge_pairs.link_trial --mode "$mode" --control
done
```
