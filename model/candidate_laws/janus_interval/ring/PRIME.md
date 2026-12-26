# Can a single preparation serve every source time?

**On both small charts the answer is yes at the level of second moments.** In Janus Interval the observers predict the later ring readings from two words per home and, when present, the sign, place and onset of one local intervention. On eighty homes a change of preparation reduces the worst relative error in the shape of the proposed quiet spectrum from 28.2 to 7.4 percent. On twenty homes that error rises slightly. These errors are calculations under the stated draws.

[Janus](../../janus/README.md) is the reference candidate. The final law is open. This experiment supplies a preparation, extra communication and a proposed normalization. The [cost of that normalization](BOUND.md) rules out extending this preparation unchanged to all sizes.

[Plan](PRIME_PLAN.md) · [Local operation](law.py) · [Forecast](prepare.py) · [Records](prepare.json) · [Checks](test_prepare.py)

The [fourth moment audit](FOURTH.md) rejects a stronger interpretation of these same records, including the comparison that homes 0 and 3 can make on two consecutive readings.

## 2a · What the two readings require

The [earlier test](ORDER.md) found that cancelling the return of a source by a second action could never represent one initial intervention at any nonzero gain. Here the readings have no memory filter. Let $J$ be ring adjacency, $D$ the diagonal of ring sizes and $P=D^{-1}J$. Use the [area convention](README.md) $D/6$. On a nonconstant mode $e$ of unit area norm let $Pe=\beta e$, $\beta=\cos\theta$ and $z=\beta^2$. Both charts have $0\le z<3/4$ by the [rational check](test_order.py).

An intervention adds opposite reports of magnitude two. Write $d$ for the signed unit difference of the two destination rings. The first change of incoming means is $2D^{-1}d$. Iterating the measured recurrence gives the change of mode reading at lag $r\ge1$,

$$
\frac{e^T d}{3}\frac{\sin(r\theta)}{\sin\theta}.
$$

Try the same quarter of this response as in the earlier test, per unit $e^T d$. For two free readings at $t,t+r$ consider the ordered moment

$$
C_{t,t+r}=\frac{g(z)}6\cos(r\theta)-i\frac{\sin(r\theta)}{12\sin\theta}.
$$

The real part is a prediction about the preparations below. The imaginary part is a proposed interpretation of the response. The two consecutive readings have determinant $g^2(1-z)/36-1/144$. All later readings obey the same real recurrence. Equivalently the two exponentials have coefficients $g/12\pm1/(24\sin\theta)$. Thus positivity for every length requires and suffices that

$$
g(z)\ge f(z)=\frac{1}{2\sqrt{1-z}} .
$$

Equality gives the quiet spectrum in this normalization. The original launch $g=1$ also passes positivity on these charts. To reduce the excess using just one exchange, ask for the pointwise least affine majorant on the full interval $[0,3/4]$. Its two endpoint values are forced from below. Convexity makes their chord sufficient,

$$
g(z)=\frac12+\frac23 z,\qquad
4(1-z)g(z)^2-1=\frac{z(3-4z)(5+4z)}9 .
$$

Choosing this interval, the gain and the affine class is part of the design. None was inferred from the new readings.

## 1 · How the homes prepare the reports

For each directed contact take the opening first sign $x$, the opening verdict $w$ in that slot and the sign $s$ comparing that request with the next one. Conditional on any incident direction the eight triples have equal probability under independent native draws. The [enumeration](test_prepare.py) sums over all opening requests, poles and next requests with the exact Janus weights. This conditional statement also works along the three successive slots. Fresh requests in the shared hand give independent triples across the directed contacts. The replay seeds are deterministic.

Let $U$ reflect incoming reports about their mean at each ring and send them back. It is orthogonal. At the first exchange prepare

$$
\eta=U a+U^T b,\qquad a=(3s+4x+w)/6,\quad b=2s/6.
$$

The transpose reflects the outgoing list at each ring and reverses the exchange. Both operations use current reports. On a given ring each entry carries $3a$ on the incoming side and $3b$ on the opposite outgoing side, packed as $3b(5+3a)$. Its fourteen possible signed values fit in one digit. After two local relays the homes add the reflected contributions at receipt four. There is no angular shift at this receipt. Thereafter use the ordinary [balance operation](README.md) alone.

The coefficients follow from the covariance. With one sign shared by the two lists and only that sign in the reverse list, require the total squared coefficient norm $5/6$ and the inner product $1/6$. A common integer denominator must be divisible by six since its square is divisible by six. At six the forward and reverse coefficients of the shared sign multiply to six in numerator units. The sum of all four squares is thirty. Up to signs and relabelling the two solutions are $(3,4,1,2)$ and $(2,4,1,3)$. The former has seven distinct forward values and the latter eight.

After exchange $k\ge1$ the denominator divides $3\cdot15^k$. Each reflection multiplies the maximum magnitude by at most three. The first scaled result is bounded by $15\cdot3(4+1)=225$. The width bound $6\cdot45^k$ leaves room for one later addition of magnitude two, since $5+6/3^k\le6$ for $k\ge2$. The preparation uses 2,880 extra transmitted digits per release on twenty homes and 60,480 on eighty, counting all three destinations.

### Check the fluctuations

The directed covariance is $(30I+6(U^2+U^{-2}))/36$. It commutes with $U$. For the map $T$ summing incoming reports and dividing by the square root of each ring size, $TT^T=I$ and $TUT^T=B=D^{-1/2}JD^{-1/2}$. The wave recurrence gives $TU^rT^T=\cos(r\arccos B)$, also for negative $r$ by transposition. Thus projection gives $g(B^2)$ at equal times and $g(B^2)\cos(r\arccos B)$ at lag $r$. Area normalization supplies the factor $1/6$. The [integer matrix check](test_prepare.py) verifies invariance, the projection and lag one independently.

For each nonconstant mode take the ratio $R=g/f$. With one free overall multiplier the least worst error is $(\max R-\min R)/(\max R+\min R)$, by balancing the two extreme errors. The middle column averages over modes with multiplicity.

| Homes | Launch | Largest excess | Mean squared error | Worst error with free multiplier |
| ---: | --- | ---: | ---: | ---: |
| 20 | Original | 0.959592 | 0.757984 | 0.045549 |
| 20 | Prepared | 0.132941 | 0.010107 | 0.046600 |
| 80 | Original | 0.991079 | 0.730771 | 0.281790 |
| 80 | Prepared | 0.167206 | 0.008439 | 0.073510 |

An additional check after the plan uses one reading per ring at receipt six, before any kick can arrive. Subtract the degree weighted mean to obtain $v$. The predicted means of $v^TDv$ and $(Pv)^TD(Pv)$ are the sums over nonconstant modes of $g$ and $zg$. For either weight $h$ the standard error is at most $\sqrt{2\sum h^2/N}$ under $N$ independent launches. Indeed the statistic is a quadratic form in independent fair signs. Only off-diagonal entries contribute variance, at most twice the squared matrix norm obtained by summing all squared entries. The nonzero eigenvalues are those of the corresponding projected covariance.

| Homes | Launches | First sum measured | Prediction and error bound | Second sum measured | Prediction and error bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 16 | 5.629 | 6.433 ± 0.689 | 0.786 | 0.865 ± 0.111 |
| 80 | 139 | 25.049 | 24.722 ± 0.472 | 4.498 | 4.651 ± 0.155 |

These are descriptive standard errors. The finite releases do not measure each modal variance precisely.

## 2b · What the receivers can predict together

Use the contact chart and the first two words at every home. Write $I$ and $O$ for means arriving and leaving. The two starting columns are $Ia+2POb-Ib$ and $2PIa-Oa+Ob$. They follow by summing the two reflections. Propagate by the ring recurrence. Each reader measures the incoming mean independently from its relays at receipts six through twelve in steps of two, ending at six on the smaller chart. For example, homes 0, 4, 12, 16 and 8 compare the same pentagon on eighty homes.

There are sixteen passive launches per chart. On eighty homes choose the first 41 dipoles joining distinct components in slot then home order. They span all zero-sum sources. Repeat this design on fresh launches at each onset. The controller reads the change of its first request in the preceding two words. Its neighbours can compute that sign from their direct copies. Give the predictor this signed intervention without any later balance data. It requires no matched launch. The separate ordinary controls use the first four passive bookings per chart.

| Homes | Intervention | Means predicted | Changed from silence | Angular answers | Contradictions with ordinary launch | With silence | With reversed kick |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | None | 960 | 0 | 0 | — | — | — |
| 80 | None | 15,360 | 0 | 3,840 | 193 | — | — |
| 80 | Six | 39,360 | 6,184 | 9,840 | 527 | 19 | 37 |
| 80 | Eight | 39,360 | 2,438 | 9,840 | 539 | 7 | 15 |
| 80 | Ten | 39,360 | 480 | 9,840 | 529 | 0 | 0 |

All means matched exactly, counting every copy. The prepared prediction excluded none of the observed first replies under the [angular test](README.md). These are support checks with ties. The last kick changed readings at twelve, when there is no further angular reply. The sum of squared directed reports changed only at interventions. For updated entries $u,v$ and sign $m$ its change is $4m(u-v)-8$. It rose 113 times and fell ten times. This accounts for external changes of that quadratic sum. Its physical energy scale is unknown.

The preparation makes the same ordered two-point formula possible at every tested onset. The delivered records remain classical and the quiet spectrum is still missed. Neither an operator algebra nor a conversion from comparison counts to proper duration follows. OPH-11 stays open.

## Replay

Use the [pinned environment](../README.md#replay). Python checks schedules, packet copies and local readings. The independent [Collider replay](collider.mjs) recomputes the directed sums on the whole chart and checks the authored words and relays.

~~~sh
python -B -m model.candidate_laws.janus_interval.ring.prepare
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/ring/test_prepare.py
node model/candidate_laws/janus_interval/turn/collider.mjs "$LDC/docs/kernel" --rings-only
~~~
