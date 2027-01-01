# How far does a free neighbour move between two receipts?

**[PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · 2a and 2b · 1 January 2027.** Observer 7 has two possible timings for the same three identified receipts. On the calibration below one relative displacement test separates them, even with different clock rates over the two gaps and imperfect triggers. Three independent launches would also recover the full dimensionless tidal tensor for a constant, trace-free tide. The archived receipts fix the events of the proposed test. They contain no such displacement measurements.

## The three events and the two timings

Use the [registered 54 and 7 comparison](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/local/README.md) on bounded Level 202, seed 1477, q97. Keep the 48-unit setting at 33, the two short sources, both launches and the grants at 48, 75 and 81 after U52. The source copies agree. The [two calendars](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/issue_pair/reverse/INTERVAL.md) admit all 1,386,072 matched payments across the 36 settings counted without duplicate sources. For these contacts the unshifted calendar has unit gaps. The other lengthens the 16–7 flight by $d=1-1/1536$ in each direction and delays the two corresponding receipts. At 7 the proposed gap pair becomes $(1+d,1-d)$.

| Credit at 7 | Sender, door, payment number | Report of 54 | Unshifted date from first receipt | Shifted date from first receipt |
|---|---|---|---:|---:|
| 261 | 0, 2, 105 | 146 | 0 | 0 |
| 262 | 16, 2, 83 | 146, 148 or 149 | 1 | 3071/1536 |
| 263 | 18, 0, 75 | Same as at 262 | 2 | 2 |

The middle report has counts 10, 18 and 8 over these settings. Within each launch the prefixes of the journal at 7 coincide through 261. Grouping by the middle report gives just three prefixes through 263. These are deterministic comparisons. Receiver 7 sees the reports. The two proposed columns require extra calibration.

## One comparison with margins

Use a freely falling reference and one nearby test body initially coincident with it, moving apart with nonzero relative velocity. At the three receipts let 7 obtain their signed separation vectors $X_0=0,X_1,X_2$ in one parallel transported orthonormal frame. Require the local reading at each contact to sample this same free motion. Define the **remaining displacement fraction**

$$
R=\frac{\|X_2-X_1\|}{\|X_2\|}.
$$

Use the [first-order relative acceleration law](TIDAL.md) $X''=-EX$ in the reference body's proper time. For this test require the following independent bounds.

* The two mean rates of reference proper time per proposed calendar unit are positive and their ratio lies in $[1/2,2]$.
* Let $L$ be the proper span of the three triggers in that comparison. Samples preserve order. Each of the first and middle sampling delays differs from the last delay by at most $L/32$. A constant delay cancels. The sampled span $T$ can differ from $L$.
* Throughout this span $T^2\|E\|\le1$ in operator norm. Include the errors of the small-separation approximation, position readout and frame comparison in a combined error at most $1/32$ on $R$.

Then the following statements concern the **observed** fraction. They do not require a calibrated absolute speed, launch direction or time unit.

| Proposed timing | Required reading |
|---|---:|
| Unshifted | Greater than $1/7$ |
| Shifted | Less than $1/12$ |

A threshold of $1/8$ separates the predictions. A reading in the excluded interval would challenge both sets of assumptions.

### Proof

Write $p$ for the sampled time fraction at the middle reading and $r=1-p$. Before trigger errors, the unshifted last gap occupies at least $1/3$ of the total. In the shifted case it occupies at most $2/3073$. Including delays gives

$$
r_{\rm unshifted}\ge (1/3-1/32)/(1+1/32)=29/99,
\qquad r_{\rm shifted}\le (2/3073+1/32)/(1-1/32).
$$

Use the normalized proper coordinate $u$ from zero to one during sampling. Set $A(u)=T^2 E(u)$ and $K=\sup\|A\|\le1$. The Green function of $-\partial_u^2$ with zero endpoints is $G(u,v)=\min(u,v)(1-\max(u,v))$. Thus

$$
X(u)=u X_2+\int_0^1 G(u,v) A(v)X(v)\,dv.
$$

The integral operator has norm at most $K/8$ because $\int G(u,v)dv=u(1-u)/2$. Hence $X_2$ cannot vanish for a nontrivial motion and $\sup\|X\|\le8\|X_2\|/(8-K)$. The reverse triangle inequality now gives

$$
|R-r|\le\frac{4K}{8-K}\,p r\le\frac47(1-r)r.
$$

At $r=29/99$ the increasing lower bound, less $1/32$, is $44951/313632>1/7$. The shifted upper bound $11r/7$ plus $1/32$ is less than $1/12$. For example, errors of at most $\epsilon\|X_2\|$ on both measured separation vectors give ratio error at most $(2+11/7)\epsilon/(1-\epsilon)$. Taking $\epsilon=1/128$ suffices in the absence of other errors.

**Controls.** In zero tide at constant rate and common delay the fractions are $1/2$ and $1/3072$. With an unrestricted late-to-early rate ratio of 3071 even the shifted calendar gives $1/2$. A delay of $dL/2$ at the middle event alone on the unshifted calendar can imitate the shifted result at a constant rate. Both assumptions have observational consequences.

## Which existing readings can play this role?

Test the specific proposals that a fixed signed displacement along a fixed axis is counted either by each local credit at 7 or by each new unit of the report from 54. Subtract the first reading. On the 26 settings with a changed report these lists are proportional to $(0,1,2)$ and $(0,1,1)$ respectively. The inferred fractions are $1/2$ and zero. Neither unit choice affects them.

**These two interpretations cannot describe two such free releases on the same trigger history**, even if their launch velocities differ, each has its own allowed delays and the reference clock has arbitrary positive rates. Let $r_0$ be the last gap fraction before sampling delays on that common proper clock. With the same tide and error bounds as above, the first list requires

$$
r_0\ge(1/2-1/32)(7/11)(1-1/32)-1/32>1/4.
$$

The second requires $r_0\le (1/32)(7/3)(1+1/32)+1/32<1/8$. The ten unchanged cases have zero final displacement on the second proposal, so this instrument cannot form that fraction. This exclusion concerns the two proposed conversions. A reported payment may simply carry an earlier count, with no interpretation as free motion.

## Three directions recover the tide and the time fraction

For three relative launches on the same reference history put their separation vectors in the columns of $Y(u)$. Keep $Y(0)=0$ and require $Y(1)$ invertible. The observable matrix

$$Q(u)=Y(u)Y(1)^{-1}$$

is independent of the invertible matrix of launch velocities in the linear model. A fourth release must obey $X_1=Q(p)X_2$. This is a held comparison. One must provide the three directions and verify that changing the launch leaves the tidal history and trigger times unchanged. The 18 grant settings at a given launch do not supply them.

For variable trace-free $A$ the same Green function gives an approximate clock with **no term linear in the tide**. In the integral equation for $Q$, write $Q(v)=vI+[Q(v)-vI]$. The trace of $v A(v)$ vanishes and $\sup\|Q(v)-vI\|\le K/(8-K)$. Thus

$$
\left|\tfrac13\operatorname{tr}Q(p)-p\right|
\le\frac{K^2}{2(8-K)}p(1-p)\le 1/56.
$$

The traceless response also carries information. To first order $Q(p)-pI$ equals $\int G(p,v)vA(v)dv$. The same bound before the last inequality holds for the operator norm of the remainder. This estimates a weighted integral. Additional regularity would be needed for a pointwise measurement. An operator-norm error in measured $Q$ adds at most that error to the trace estimate.

**Exact inversion for constant symmetric trace-free $A$.** In an eigenvector of eigenvalue $k$, the eigenvalue of $Q(p)$ is

$$
q(p,k)=S_k(p)/S_k(1),\qquad
S_k(u)=\begin{cases}
\sin(\sqrt{k}u)/\sqrt{k} & k>0,\\
u & k=0,\\
\sinh(\sqrt{-k}u)/\sqrt{-k} & k<0 .
\end{cases}
$$

On $0<p<1$, $|k|\le1$, this is strictly increasing in both arguments. For $p$ use the explicit derivative. For $k$ differentiate $(-\partial_u^2-k)q=0$ at fixed boundary values. The derivative solves the zero-endpoint problem with strictly positive forcing $q$. The Green kernel $S_k(\min(u,v))S_k(1-\max(u,v))/S_k(1)$ is positive in the interior.

For a proposed $p$ invert each measured eigenvalue in $k$ where possible. Every inferred $k$ decreases strictly with $p$, so at most one $p$ gives zero sum. Reject inconsistent data, including a nonsymmetric $Q$ or absence of an admissible root. Otherwise the observed eigenvectors and recovered eigenvalues determine $T^2 E$ in the transported frame, including both transverse components with a specified propagation axis. Repeated eigenvalues cause no choice of the tensor. The physical units of $E$ still require $T$. Near coincident sampling times or nearly dependent launches, the inverse can be poorly conditioned. This exact inversion makes no finite precision claim.

**Two directions can fail.** In the first two axes a flat solution at $p=1/2$ agrees with $A=\operatorname{diag}(1/2,1/2,-1)$ at $p=\sqrt2\arcsin(\sin(1/\sqrt2)/2)$. Both return half the final displacement. The third direction returns less than 0.42 in the second model. Dropping trace freedom also destroys uniqueness with three directions, since replacing the last eigenvalue by $1/2$ makes the three ratios equal.

Run **python3 -IBS relative.py** to verify the [archived contacts](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/local/books.json.gz), rational margins and numerical controls. The latter use a supplied rotated constant tensor with eigenvalues $3/4,-1/4,-1/2$, four time fractions and a held fourth direction. Add **--orders** to repeat the two complete calendar checks. This is a conditional comparison for the tidal measurement. No test body, duration calibration or quantum tidal detector has been identified on these records.
