# Can 18's three contact directions describe a local collision?

**2a and 2b · q97, seed 1477, bounded Level 202.** If the ordinary work distances give the three local directions, a reading of one arrival and two departures as a collision with a resting target would leave at least **70%** of the sum of the three momentum magnitudes unbalanced. This holds even with arbitrary positive magnitudes. It tests an assignment of physical directions. The paid comparison itself records no collision.

## Which measurements enter

Use the [7 then 20 series](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/../README.md). With six grants distributed as $(3,3,0)$ or $(4,1,1)$ at 5, 12, 25, receiver 18 first sees the target from 7 at credit 54 or from 35 at credit 56 respectively. The routed replacement repeats the first result. Stop after the first arrival on each preparation. Use the [ordinary sales](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/PLAN.md) on separate copies of that cut.

For $i,j$ among 18, 7, 35 and 9 let $H_{ij}$ be the excess issues in $j$'s book when $i$ buys $N$ grants, relative to clearing the same cut with no purchase, divided by $3N$. Define the squared work distance
$$D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}.$$
For the last three sites write $r_i=D_{18,i}$. Convert to unit vectors $u_i$ pointing away from 18 by requiring the Gram matrix
$$
 G_{ij}=\frac{r_i+r_j-D_{ij}}{2\sqrt{r_i r_j}}.
$$
This uses the Euclidean cosine rule on finite work distances. Identifying these bearings with local momentum directions requires a separate physical calibration.

The [replay](recoil.py) counts the issues from the [four local books](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/sky.json.gz), checks each blank and prefix against the [target release](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/../books.json.gz) and tests positive definiteness. The following are lower bounds rounded down on the fraction of momentum missing, with the corresponding angular thresholds shown approximately.

| Grants per buyer | Credit 54 | Credit 56 | Thresholds in degrees |
|---:|---:|---:|---:|
| 40 | 0.70670889 | 0.70670889 | 44.968, 44.968 |
| 720 | 0.70044811 | 0.70042050 | 44.463, 44.461 |
| 2880 | 0.70010000 | 0.70007282 | 44.435, 44.433 |

The routed replacement gives the same Gram data as the first preparation at each budget. At 40 even the other preparation gives the same data. The comparison concerns the indicated finite budgets and those cuts. It makes no estimate of a continuum error.

## Sharp spatial momentum test

Let $p_i$ be the magnitude on each contact. The arrival carries momentum $-p_i u_i$ and a departure carries $p_i u_i$. With one arrival, two departures and no initial target momentum, the residual divided by the sum of magnitudes is
$$
 \left\|\sum_i w_i u_i\right\|,\qquad w_i=p_i/\sum_j p_j.
$$
Thus every choice of incoming contact has the same test. Minimize its square $w^\top G w$ at fixed sum one. For $\mathbf1$ the column of ones, the minimum occurs at
$$
 w=\frac{G^{-1}\mathbf1}{\mathbf1^\top G^{-1}\mathbf1},\qquad
 h=\left(\mathbf1^\top G^{-1}\mathbf1\right)^{-1/2}
$$
where $h$ is the minimum norm. All three weights are strictly positive in each case. For example with off-diagonal entries $a=G_{23},b=G_{13},c=G_{12}$ in one-based order, the first component of $\operatorname{adj}(G)\mathbf1$ is $(1-a)(1+a-b-c)$. The replay uses rational enclosures of all three entries and the determinant.

There is also an exact error test. Write $e=\sum_i w_i u_i/h$ at the minimum. Each $u_i$ has projection $h$ on this unit vector. Moving every axis by less than $\arcsin h$ keeps all three projections strictly positive. At exactly that angle the three unit directions
$$
 (u_i-he)/\sqrt{1-h^2}
$$
lie in one plane and balance with the same weights. This proves sharpness for independent angular corrections and spatial balance. A common rotation changes nothing. The corrected vectors need not satisfy a further mass or energy test.

A moving target, another recorded recoil or a different direction measurement could change the inference. [The two-track clock prediction](COLLISION.md) needs independent evidence for such a launch. To replay the exclusion run `python3 -IBS recoil.py` in this directory.
