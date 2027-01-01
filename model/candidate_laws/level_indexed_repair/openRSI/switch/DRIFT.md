# How well must the two registrations agree?

**2a and 2b · [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · bounded Level 202.** Observer 16 wants to know both dates of a transaction at 29. The [wider calibration](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/local/transfer/README.md) supplies the measured premise. This test changes the preparation between registrations and gives the sharp uncertainty from that change. It concerns two local counts, with no conversion to duration.

## A deliberate change of preparation

Use the first source and launch 0 of the 48-unit q97 panel. Keep the 72 settings with 29 registered (R). With 75 registered (Q) use just the 36 settings in which 14 waits until U58, with weight two each. They share the same distribution of starting count $r$ and intervening receipt $w$ but have **different** distributions of the grant choice $x$ at 14. The goal is the dates in R. No matching of trials between histograms is used. This is reweighting of the measured panel.

In R, read $r=R91$ and $s=R92-r-1=x+w$. At 29 the receiving date is $r+1+x$ and the replying date is $r+1+s$. In Q take $a,b,c$ as the changes from Q87 to Q89, Q92 and Q94 on 16's book. Predict $r=239+[a\ge6]$. Count $w=0$ if $(a,b)=(6,11)$ or if $b\le10$ and $c=16$, otherwise one. This is the prior calibration, with the same cut and placements.

Within each $r$, let $b_0,b_1,b_2$ be R masses by $s$, $T$ their sum and $z$ the unknown R mass with $w=1$. Use masses relative to the entire batch. The four masses of $(x,w)$ in order 00,01,10,11 are
$$
 b_0,\quad z-b_2,\quad T-b_0-z,\quad b_2 .
$$
Hence $z\in J=[b_2,T-b_0]$. The [replay](drift.py) verifies that every elementary $(r,x,w)$ occurs, so every compatible split is attainable by mixtures of the measured preparations.

With exactly matched $(r,w)$, substitute the Q mass of $(r,1)$ for $z$. On the separate Q batch this predicts the following R counts, confirmed on 29's original records.

| Arrival at 29 | Reply on same credit | Reply one higher |
|---|---:|---:|
| 240 | 2 | 14 |
| 241 | 6 | 30 |
| 242 | 4 | 16 |

## Sharp allowance for differences

Let Q have masses $q_0,q_1$ at this $r$. The contribution to twice the total variation distance between the underlying $(r,w)$ distributions is
$$
 |z-q_1|+|z-(T-q_0)|.
$$
Write $I$ for the closed interval between $q_1$ and $T-q_0$, in either order. The expression equals $|T-q_0-q_1|+2\operatorname{dist}(z,I)$. The **least possible mismatch** between the two distributions is therefore
$$
 \sum_r \left(\tfrac12|T-q_0-q_1|+\operatorname{dist}(J,I)\right).
$$
The groups can be minimized independently. Given a mismatch budget, keep all $z_r\in J_r$ whose contributions sum to at most twice that budget. The four-mass formula gives the exact resulting set of arrival and reply distributions for these summaries. The minimum tests compatibility. It cannot establish an upper bound on the physical mismatch.

When Q is compatible at zero mismatch, changing $z_r$ moves mass only between the two arrival dates for the **same** issue $r+2$. Different groups thus move mass on disjoint pairs of cells. The total variation change of the predicted date distribution is **exactly** $\sum_r |z_r-q_1|$, the mismatch in $(r,w)$. There is no amplification. This equality would not in general hold after dropping the issue date.

In the 72-copy example the R summaries permit $17\cdot21=357$ integer splits. One replacement in 72 permits five of them. Between **59 and 61** replies have an intervening payment, including both extremes. This allowance is a specified sensitivity test. The 72 measured cases themselves have 60. Run `python3 -IBS drift.py` to check every split and the unequal-group formula on small counts.
