# How far must the senders be?

Receivers 0 and 319 read the same active commitments on each settled Level 2 sphere of Unison Spindle and its Loom control. They choose a home and compare versions 1, 9, 17, 25, 33 and 41 there. They count events, pairs at one home and first arrivals between homes. They can trace every contribution back to its sender.

**Even with a separate gain for each centre, sender and count, at least $1042/1875$ of the weighted volume over the 40 gaps must come from senders more than three contacts away.** This is necessary if the gains stay fixed and the six readings fit a fourth power of duration within one sixth. The bound is attainable at every centre. On the longer L2-6093 records, two successive intervals of 79 gaps exclude every such choice of gains at each centre.

[Plan and prior exposure](LOCALITY_PLAN.md) · [Calculation](locality.py) · [Exact receipt](locality.json) · [Independent checks](test_locality.py)

## 1 · Substrate

[PR #1407](https://github.com/FloatingPragma/observer-patch-holography/pull/1407) gives the [clock comparison](MIXTURES.md) and [pair conventions](PAIRS.md). The external exploratory pilot `oph_spindle_volume_locality_pilot.py` and its accompanying design supply the choices of windows, radii and candidate transitions. The checks here reproduce those choices on public data.

The [delivery reader](certificate.py) verifies the files and both receipts against the [Spindle](../manifest.json) and [Loom](../../unison_loom/manifest.json) manifests. Their SHA-256 values are respectively `ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767` and `e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`. The [active reconstruction](../../unison_loom/journal_range.py) uses the same four parents at every write and matches the final active digest at both receivers. It covers the whole history, including silent updates.

| Booking in each law | Active writes | Comparisons here |
| --- | ---: | --- |
| L2-6093 | 165 | Common and long |
| L2-7093 | 87 | Common |
| L2-8093 | 66 | Common |
| L2-9093 | 44 | Common |

Each comparison requires at least $1+mk$ writes. All eight deliveries have the same labelled imports, including self and three reciprocal neighbours. We calculate once on that shared graph. The histories give no independent statistical trials of the geometry. The sorted neighbours match the [Level 2 sphere](../../../law_support/chime/sphere.py). Levels 1 and 3 supply graph controls alone.

## 2a · Observer measurements

Let $d(i,x)$ count the fewest contacts from the centre $i$ to the sender $x$. Put $t(i,x)=\max(1,d(i,x))$ to keep the tips open. A version is a journal label. No duration per version enters the counts.

Between two tips at $i$ separated by $z$ gaps, the earliest offset at $x$ is $t(i,x)$ and the latest is $z-t(i,x)$. Self imports fill unused steps. Thus the event and local pair counts for $x$ are
$$
 E(z)=[z+1-2t(i,x)]_+,\qquad P(z)=E(z)(E(z)-1)/2.
$$
Here $[s]_+=\max(0,s)$. An event sent to $y\ne x$ first reaches it after $d(x,y)$ imports. Both endpoints must lie inside. With $H_x(r)$ the number of homes at distance $r$ from $x$ on the whole graph, the sender receives credit
$$
 A(z)=\sum_{y\ne x}
 \frac{[z+1-t(i,x)-d(x,y)-t(y,i)]_+}{H_x(d(x,y))}.
$$
Each recipient enters once regardless of path multiplicity. Restricting the shell before dividing would change the reading.

## 2b · Shared evidence

Write $N_{ixc}$ for one of these counts. At each centre form
$$
 V_i(z)=\sum_{x,c}w(i,x,c)N_{ixc}(z).
$$
Allow any nonnegative real gains, arbitrarily correlated and chosen with the complete record. Fix them across the compared intervals. Repeated parents then give the same reading $S=V_i(k)$ on each part and $L=V_i(mk)$ on the whole.

Let the positive durations be $a_1,\ldots,a_m$ and $b\ge\sum_j a_j$. Require $|V-C_i\tau^4|\le C_i\tau^4/6$ with the same $C_i>0$ on all $m+1$ readings. Either zero reading fails. Each $a_j^4\ge6S/(7C_i)$, so $L\ge5C_i b^4/6\ge5m^4 S/7$. Hence
$$
 S/L\le B_m=7/(5m^4).
$$

A zero long count has zero short count by inclusion. Omit those columns. The ratio $S/L$ averages the remaining column ratios with weights $wN_{ixc}(mk)/L$. If every ratio for $d(i,x)\le R$ is at least $\rho>0$, then $S/L\ge(1-f_R)\rho$, where $f_R$ is the share of weighted long volume from senders beyond $R$. Thus $f_R\ge\max(0,1-B_m/\rho)$. These shares concern sender distance in the import graph. The nested tails overlap and cannot be added.

### Versions 1 to 41

| Parts × gaps | Radius | Minimum in the ball | Required share beyond the radius |
| --- | ---: | ---: | ---: |
| 5 × 8 | 3 | 3/595 | 1042/1875 |
| 4 × 10 | 3 | 2/119 | 1727/2560 |
| 2 × 20 | 6 | 18/203 | 19/1440 |

The first row uses the five intervals of #1407. The others require extra readings of the same histories. Each minimum is a local pair ratio at the stated radius. All three rows hold at all 320 centres and on both graph controls (80 and 1,280 centres). The receipt lists each channel minimum with a centre and sender. Its `outside_by_radius` starts at radius zero.

**Equality for each partition separately.** Use two local pair sources at distances $R$ and $k/2$. The latter supplies zero short pairs and positive long mass. Allocate $B_m/\rho$ of unit long volume to the former and the remainder to the latter. Divide each allocation by its long pair count to obtain its gain. For example, at centre 0 the first row uses senders 12 and 6 with gains $7/9375$ and $521/495000$. This gives $S=B_m$ and $L=1$. With unit parts, $b=m$ and $C_i=6/(5m^4)$ the readings meet opposite ends of the tolerance band. Different partitions use different gains. Strict positivity of every gain preserves the lower bounds and rules out these sparse examples.

### Finite diameter theorem

On any finite connected reciprocal graph with self imports and at least two homes, let $e=\max_x d(i,x)\ge1$ and let $D$ be the diameter. For two parts set $Q=2e+D$, $u=k+1-2e$ and $v=2k+1-2e$. For $k\ge Q$ and $u\ge2$,
$$
 S/L\ \ge\ \min\left\{\frac uv,\ \frac{u(u-1)}{v(v-1)},\
                 \frac{k+1-Q}{2k+1-Q}\right\}.
$$

Indeed $g(s)=(k+1-s)/(2k+1-s)$ decreases with the cost $s$. For events $s=2t(i,x)\le2e$. For local pairs the ratio is $g(s)g(s+1)$. For every individual arrival $s=t(i,x)+d(x,y)+t(y,i)\le Q$. All factors are positive on this domain. Averaging with the long contributions preserves the bound, first within the arrival channel and then across gains.

At fixed $s$ the derivative with respect to $k$ is $(s-1)/(2k+1-s)^2$. All costs here exceed one. The factors, their positive products and the minimum increase with $k$. A bound above $7/80$ therefore excludes every row at that centre for all larger available windows. This analytic bound need not be attained. At fixed diameter all delays are bounded, so doubling a large window gives roughly twice as many event or arrival slots and four times as many local pairs. The fourth power requires much faster growth.

### L2-6093 in each law

The measured diameter is 23. Compare versions $1,1+k,1+2k$.

| Eccentricity | Centres | Last tested witness before exclusion | Excluded from |
| ---: | ---: | ---: | ---: |
| 21 | 200 | 71 | 72 |
| 22 | 60 | 75 | 76 |
| 23 | 60 | 78 | 79 |

For $k=71,72,75,76,78,79,82$ the excluded counts are respectively 0, 200, 200, 260, 260, 320 and 320. At each remaining centre one farthest sender with unit local pair gain works for unit halves. The permitted scales are exactly
$$
 [6S/7,6S/5]\ \cap\ [6L/112,6L/80].
$$
At centre 0, sender 208 is 23 contacts away. At 78 gaps its counts are 528 and 6105, so 455 works. Only 60 centres admit a witness there. At 79 the limiting counts are 561 and 6328, with $80S>7L$. The theorem excludes every row individually. Failure of one calibration alone would be insufficient. The comparison makes no claim of a first failure over all shorter lengths.

At 82 the farthest pair attains the global lower bound $666/7021$. Replacing one sixth by $\epsilon<1$ gives $16\rho\le(1+\epsilon)/(1-\epsilon)$, so the relative error somewhere is at least $(16\rho-1)/(16\rho+1)=3635/17677$. For the same sender and centre, a cubic target with scale 780 and unit halves passes at one sixth. This is a single calibrated control.

The test constrains these stationary readers of the supplied intervals. Gains that change by version can give different short readings or put extra weight on a cut. Different membership rules remain open. No continuum limit, physical dimension or clock calibration follows. The final law remains open.

## Replay

From the repository root with its model dependencies installed, compare the printed receipt and run the direct checks.

~~~sh
m=model.candidate_laws.unison_spindle.counted_time
d=model/candidate_laws/unison_spindle/counted_time
python -B -m "$m.locality" | cmp - "$d/locality.json"
python -B -m pytest -q -W error "$d"
~~~
