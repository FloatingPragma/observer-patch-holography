# How fast could the relay clocks be running?

**A half-write uncertainty permits slow expansion and contraction.**
It leaves a finite limit even if each sender and relay starts its
clock at a different epoch. On Spindle L2-7093, any expanding
comoving interpretation of the twelve directed lags as direct
light times within that tolerance needs $HP<0.079753$.
Contraction needs $|HP|<0.127211$. This uses reciprocal propagation
alone. No positions or dimension enter the limits.

**The direct modular conversion fails this comparison.**
The period bounds on the four larger histories would require
hand turns too small to explain even the 93 relay signs alone.
The [static test](RELAY_GEOMETRY.md) uses stationary observers.
The test here uses comoving clocks and no static redshift.
Neither test establishes that the first field dependence times
a light ray. Unison Spindle is the reference law.
The final law has not been found.

[Reader and exact certificates](relay_period.py) · [Lean implications](RelayPeriod.lean)
· [Offset and hand checks](test_relay_period.py) · [Origin measurements](ROUND_TRIP.md)
· [All lag tables](relay_range.json)

## 1 · Which events do the observers compare?

Use [the Spindle bookings](manifest.json), LF manifest SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Receivers 0 and 319 compare the same deliveries on each larger
sphere. The four smaller histories have no eligible triple
under the [selection rule](ROUND_TRIP.md). Keep the exact
[loop footprints and emission dates](RELAY_GEOMETRY.md).
Station 0 in each table denotes the sender. It is a table
index. Stations 1, 2 and 3 are the relay witnesses in decision
order. The sender's first loop report has local date zero.
Each relay emits at its first marked loop report, one label
after its own decision.

The lag $d_{ij}$ is the shortest number of corner steps from
station $i$ to $j$. Reversing the chosen setting changes the
conditional means at the predicted label in all 48 directions.
Those first differences are too small to resolve directly.
The physical hypothesis allows each directed light arrival
anywhere within half a write of that label, independently.
It assumes immediate emission at the stated event, one fixed
comoving point per station and one common proper period $P$
per local write in a given history.

## 2b · Eliminate the unknown time origins

Take the exponential scale factor $e^{Ht}$ and light speed one.
Use periods as time units and write $h=HP$. Home $i$ assigns
epoch $\delta_i$ to its own date zero. For $h\ne0$ define
$u_i=e^{-h\delta_i}>0$ and $a_i=e^{-h t_i}$ for emission date
$t_i$. If $j$ receives at its local date $t_i+\ell_{ij}$, the
integrated comoving length in units of $P$ satisfies

$$
hD_{ij}=a_i(u_i-u_j e^{-h\ell_{ij}}).
$$

The return direction has its own emission date $t_j$. Impose
$D_{ij}=D_{ji}$. With $z=e^{-|h|/2}$ and $\sigma$ the sign of
$h$, a directed lag is in $[d_{ij}-1/2,d_{ij}+1/2]$. Thus
$a_i=z^{2\sigma t_i}$ and the smallest allowed ratio obeys

$$
\frac{u_j}{u_i}\ \ge\
L_{ij}=\frac{a_i+a_j z^{2\sigma d_{ij}+1}}
             {a_j+a_i z^{2\sigma d_{ij}-1}} .
$$

Indeed the two arrival factors independently range between the
two powers of $z$. Reversing the direction gives the upper limit
$1/L_{ji}$. Every intermediate ratio is possible for this pair
by continuity. The two travel times then have the same sign
by the integral equation. Their sum in periods is
$\ell_{ij}+\ell_{ji}>0$, so both are positive.

Multiply around a directed cycle. All the epoch factors cancel,
requiring $\prod L_{ij}\le1$. Conversely, if every cycle passes,
let $u_j$ be the greatest product on a path ending at $j$,
including an empty path of weight one. Deleting a cycle can only
increase that product. Three edges therefore suffice on four
stations. Appending edge $ij$ gives $u_j\ge L_{ij}u_i$.
[Lean](RelayPeriod.lean) checks the ordered algebra of the pair
and the cycle. This constructs compatible epoch offsets for
pairwise reciprocity. It leaves the triangle inequalities and
a spatial embedding to a separate test.

### A bound over every rate

For a cycle subtract the product of denominators from the
product of numerators. Multiply by a power of $z$ to clear
negative exponents. A positive polynomial value excludes
that clock rate. For the ruling cycle below substitute
$z=t/(1+t)$ and multiply by $(1+t)^n$ where $n$ is the degree.
The nonzero coefficients in ascending order are positive and
then negative. Dividing by the power at the first negative
term leaves a strictly decreasing function on $t>0$ with one
zero. This excludes every faster rate, including arbitrarily
large ones.

The [reader](relay_period.py) bisects the root in $z$ to an
interval of width $2^{-42}$ with rational arithmetic. At the
larger endpoint every directed cycle passes. At the smaller
one the named cycle fails. The [independent check](test_relay_period.py)
constructs the four epoch factors and intersects both directions'
distance intervals at the feasible endpoint. It also checks
failure at the other endpoint without expanding a polynomial.
For the decimal bounds use $-2\log z=4\operatorname{artanh} w$
with $w=(1-z)/(1+z)$. Sum the positive series through power 15
and bound the tail by $4w^{17}/(17(1-w^2))$.

| Booking | Sender and relays | Expansion cycle | Upper $HP$ | Contraction cycle | Upper $\lvert HP\rvert$ |
|---|---|---|---:|---|---:|
| L2-6093 | 317, 26, 230, 38 | 123 | 0.110875 | 123 | 0.221925 |
| L2-7093 | 37, 153, 65, 314 | 123 | 0.079753 | 0123 | 0.127211 |
| L2-8093 | 299, 218, 314, 128 | 132 | 0.130904 | 013 | 0.186485 |
| L2-9093 | 288, 149, 80, 229 | 023 | 0.109199 | 0213 | 0.150867 |

Each cycle closes back to its first index. For example, on
L2-7093 the bound on expansion uses the sequence
$153\to65\to314\to153$. The pairwise limits are sharp to the
displayed precision. Any required embedding can only reduce
them. The [explicit charts](RELAY_GEOMETRY.md) at $h=0$ and
$h=\pm0.0001$ pass the arrival tolerance. A choice between
these charts does not follow from the lag tables.

## Could the light simply have arrived earlier?

Drop the half-write tolerance. Keep the emission dates, comoving
points and common period. Suppose the field response can lag
direct light on every route by any amount between zero and $w$
writes. Thus $\ell_{ij}\in[d_{ij}-w,d_{ij}]$ in receiver labels.
Clock origins remain arbitrary. Test $k=|HP|\ge2.99$, which
includes the ordinary direct modular value $\pi^2/(3\log 3)$
and faster conversions.

On L2-7093 take just the three relay stations 153, 65 and 314.
Their emission dates are 12, 18 and 20. The consecutive lags
around that cycle are 6, 6 and 2. In the lower ratio for each
directed edge put

$$
n=\min(\sigma t_i,\sigma(t_j+d_{ij})+\mathbf1_{\sigma<0} w),
\quad
m=\min(\sigma t_j,\sigma(t_i+d_{ij})-\mathbf1_{\sigma>0} w).
$$

The numerator is at least $e^{-kn}$ and the denominator at
most $2 e^{-km}$. Hence $\log(u_j/u_i)\ge k(m-n)-\log 2$.

| Direction | Allowed delay $w$ | $20(m-n)$ from 153 to 65 | 65 to 314 | 314 to 153 |
|---|---:|---:|---:|---:|
| Expansion | 4.65 | 27 | 27 | −40 |
| Contraction | 2.65 | 67 | −13 | −40 |

In both cases the sum of the three log ratios would be at
least $0.7k-3\log 2>0$. It must be zero. Therefore at least
one of the six directed readings on these pairs must allow
**more than 4.65 writes** of waiting in expansion or **more
than 2.65** in contraction. The contradiction uses an upper
bound on waiting, even allowing a negative local date
difference across distinct clocks. It imposes no bound if
the waiting time is unrestricted. It concerns a proposed
earliest response, which could be much earlier than the first
effect an individual detector resolves.

## 2a · Compare the clock hands independently

Use the [same hand origins and free turns](relay_hand.py)
through active write 44. There are ten completed sender readings
and 93 completed relay readings. Intervals ending later and
private seals have no part in this comparison. The stations
are comoving, so all have proper period $P$ on the tested map.
Use $|H|P=2\pi\theta/\log 3$ as the proposed direct conversion,
with the absolute rate in the contracting control. On each
booking take its own upper limit from the table. Since
$\log 3/(2\pi)<0.175$, every low angle is below 0.02291 radians
for expansion and 0.03884 for contraction. The ordinary hand
uses $\pi/6$.

Keep the pulses, link transport, read and reset calibration,
and the high to low frequency ratio. Use the [512-cell
probability enclosure](RETURN_REDSHIFT.md) from zero through
the angle limit. For each sign divide its ordinary probability
by an upper bound on the probability of that answer anywhere
in the interval. This permits even a different constant angle
for every exposure. The product has expectation at most one
under each tested law because each denominator dominates that
law's conditional probability. The angle calculation is in
floating point. A separate path reconstruction and a direct
sweep check the enclosures.

| Direction | Lower log score on 93 relay signs | Lower log score on all 103 signs |
|---|---:|---:|
| Expansion | 10.11 | 10.76 |
| Contraction | 8.99 | 9.50 |

Use the two directions and both panels as four retrospective
tests. Each exceeds $\log 80$, with nominal joint error at most
0.05 for this fixed family. The panels share observations.
The bound tests the conversion **together with** comoving
placement, the arrival windows and the hand model. The same
signs fit a calibration assigning the ordinary angle at a
small supplied $|H|P$. If physical light can arrive arbitrarily
earlier than the first field dependence, the half-write
constraint is unavailable and these rate limits need not apply.

The [repeated transmissions](REPEATED.md) allow an arbitrary
wait before each launch and a fixed delay at each receiver.
They use opposite arrival orders and allow unequal clock periods.

~~~sh
python -B -m model.candidate_laws.unison_spindle.relay_period
python -B -m pytest -q model/candidate_laws/unison_spindle/test_relay_period.py
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/RelayPeriod.lean
~~~
