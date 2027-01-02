# Can the same clocks make 8 free or supported?

**2a and 2b · Bounded Level 202, seed 1486.** Yes on the observed interval, even with a strictly positive pulse. The two descriptions below give **the same proper reading at every registered payment and issue in all eight books**. The potential timing measurement at 21 and 38 gives the same positive slope in both. They disagree on the motion of 8, on the first optical arrivals on its links and on how long those arrivals wait before registration. One common detector rule suffices for both descriptions.

This establishes an ambiguity in the [two deadlines](DEADLINES.md) for small slopes. The same argument need not work for a stronger field or a longer watch. We give a test using two existing payments from 19, with additional calibration.

## The shared protocol

Use the [verified schedules](COLLAPSE.md#replay-and-limits) on all 992 settings. Keep the light speed, clock units, opening, grants, local handling time 1, recovery and sponsor periods 4, and cut before 800. Use the same proper unit at every station. Times on separate clocks below have assigned origins. A test of intervals need not identify the origins.

Take $\ell=1/4$, $p=3/8$, $0<q<1/64$ and the longitudinal locations

| Station | 19 | 8 | 21 | 38 | 23 | 10 | 3 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Initial $Z$ | $\eta$ | $-\ell$ | 0 | $-q$ | $-q-p$ | $-q-\eta$ | $2\eta$ | $-q-2\eta$ |

Choose $\eta=0$ for the [original placement](COLLAPSE.md#a-placement-with-fixed-waits-on-the-measured-pair) or $\eta=q$ for **eight distinct positions**. Assume isolated directed light signals, with no activation of other stations on the ray. The other seven observers stay supported. In one account 8 also stays supported. In the other, release 8 at early rest and keep it geodesic, neglecting recoil and all other forces.

Use the [same plane convention](RADAR.md#why-a-finite-echo-carries-the-past-pulse) with $u=t_{\rm chart}-Z$, $v=t_{\rm chart}+Z$ and $ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)$. Set onset at $u_0=4(82+4s)-1-1/4$ for the shift $0\le s\le17$. Write $S'=1/F$, $J'=1/F^2$ and normalize S and J to the identity through onset. Use $F=1$ before onset, $0\le F'\le b\le10^{-6}$ throughout, and $F'=b$ from $u_0+1$ on. For example, take $F'=b\min(1,\max(0,u-u_0))$. The positive preparation has $b>0$. A flat blank has $b=0$.

At a supported site the proper reading is $t=S(u)+Z$. At free 8 it is $t=J(u)-\ell$ and $v=t-\ell$ by the early rest condition. The same S, J, profile and apparatus apply to both accounts. Distinct proper clocks follow their respective worldlines.

## Which detector rule to use

Let $n$ denote an integer issue date in the [nominal forecast][fit]. The earlier [schedule proof](COLLAPSE.md#why-early-intakes-do-not-advance-every-response) establishes the following facts.

* All issues retain their integer dates except possible advances $0\le a<2q$ on 38 to 23. All 38 to 21 issues retain their dates.
* Both directions on 21 and 38 and the link from 23 to 38 use constant proper waits $1-d$ after direct arrival, with $d$ the distance. Keep these links as they are. The locations are unchanged.
* All other registrations are at $n+1$, except for common advances at receivers 8 and 23. On 38 to 23 use the original integer n, even if the actual issue is at $n-a$.

For each of those other links take the first arrival reading r on the receiver's proper clock. Set $n=\lfloor r\rfloor$ and register at

$$
 n+1-g_j(n).
$$

Here $g_j=0$ except at $j=8,23$. To reproduce the original registered readings there, use the two reference advances

$$
 g_j(n)= 2d_*-\{S(S^{-1}(n-z_*)+2d_*)-(n-z_*)\},\qquad
 (z_*,d_*)=
 \begin{cases}(0,\ell)&j=8,\\(-q,p)&j=23.\end{cases}
$$

These are the [original schedule's](COLLAPSE.md#a-placement-with-fixed-waits-on-the-measured-pair) two advances even when $\eta=q$. This is a supplied calibration for the exposure. It may be precomputed. The gate consults only the incoming link, the receiver's clock and its schedule. It reads no motion flag, sending timestamp, future record or scheduler step. A signal held until registration has no earlier effect on the credit, stock or memory.

## The gates always have time

For $y-u_0\le475$ put $D(y)=S^{-1}(y)-y$ and $h(y)=S(J^{-1}(y))-y$. Both vanish before onset. Since $J\le S$ and F is nondecreasing,

$$
 0\le D'(y)=F(S^{-1}(y))-1\le F(J^{-1}(y))-1=h'(y).
$$

The derivative of $1/F(J^{-1}(y))$ is $-F'(J^{-1}(y))\ge-b$. Equivalently $J(u)\ge u_0+(u-u_0)/(1+b(u-u_0))$ after onset, so the inverse exists on this interval. Integration gives, for $x=(y-u_0)_+$,

$$
 0\le D(y)\le h(y)\le \frac{b x^2}{2(1-bx)}<0.113 .
$$

In particular, through proper date 800 free 8 has $u=J^{-1}(t+\ell)$ and
$u-(t+\ell)=h(t+\ell)+D(t+\ell+h(t+\ell))<0.226$.
It stays between $Z=-\ell-0.113$ and $-\ell$, away from the other sites. The earliest onset is 326.75. The bounds cover all required inverse arguments, including the extra 0.113 and all original advances, since $800+\ell+0.113$ and $799+3/8+2p$ are below $326.75+475$.

* **Supported ends.** On a link of length $d\le p$ from $Z_i$ to $Z_j$, a send at $n-a$ has first arrival $n-a+d-g$, where $g$ is the loss in the S increment on a phase flight of length $d+Z_i-Z_j\in[0,2d]$. Over this flight $1-1/F\le475b$ by the same bound in J coordinates, since $J\le S$ and S increases at most by the phase length. Thus $0\le g<0.001d$, including the corresponding reference loss $g_j$ on its reference length. The only possible advance a is on a link with $d=p$ and $a<2q$. Consequently $n<r\le n+p$.
* **Free 8.** Each neighbour has position $z\ge0$ and initial distance $d=z+\ell$. On the downward ray from that neighbour $v$ is constant. On the upward ray to it $u$ is constant. The two first arrival readings are therefore
  $$
  r_{\rm in}=S^{-1}(n-z)+2z+\ell=n+d+D(n-z),\qquad
  r_{\rm out}=S(J^{-1}(n+\ell))+z=n+d+h(n+\ell).
  $$
  In either direction $n<r<n+p+0.113$.

Every gated arrival therefore identifies its intended n. Every registration is strictly later. It follows that all recorded orders and priority reversals, grants, reports and response dates satisfy the earlier schedule in both accounts. Indeed we have verified every incoming date for that schedule and the local eager service rules are unchanged. This covers the 2,976 stopped purchase tallies as well, since they test available credit at the same recorded cuts. It makes no optical prediction for separate mounted transfers on a stopped copy.

There is also a version requiring no advance table. Set $g_8=g_{23}=0$ in **both** accounts. These two stations then register at the nominal dates. Their responses remain unchanged because handling finishes by the nominal response, which is already the recovery deadline after the first issue. The backlog rule at 23 is unchanged. All other dates stay as above. This version changes the two stations' registration readings relative to the first construction and again gives identical readings between the two motion choices.

## A comparison at 8 that can separate them

The [three late transfers](TAIL_METER.md#determining-the-slope) still identify b in principle from proper readings on 21 and 38. Their waits are constant, and the [checked issues](collapse.py) occur after the start of the linear tail. This inference concerns those supported clocks. For unit transfer use the [early pairs](RADAR.md#putting-the-clocks-in-comparable-units) along 19, 8, 21 and 38. The first two sends from 19 to 8 occur at 0 and 4 and register at 1 and 5, before onset. Both motion choices have early rest and fixed registration there. In an experiment verify the early conditions and clock stability independently. Changing the unit rescales b inversely. In particular b times any converted proper span is invariant.

Use the payments from 19 to 8 on triples **152 and 198**. These are selected by the [same books](DEADLINES.md#which-events-provide-the-deadlines). In the proposed schedule 19 sends at 604 and 788, both after the start of the linear tail even at the last shift. Denote the measured proper send span by H. The predicted value is 184. At emission reading t write $u=S^{-1}(t-Z_{19})$ and $d=Z_{19}+\ell$. The derivative of the first arrival reading with respect to t is

$$
 \frac{F(u)}{F(u+2d)}<1\quad\text{at supported 8},\qquad
 F(u)>1\quad\text{at free 8}
$$

for $b>0$. These follow by differentiating $S(u+2d)-\ell$ and $u+2Z_{19}+\ell$ respectively. On the tail $d\log F(u)/dt=b$. Consequently the supported first arrival span is less than H and the free span is at least $(e^{bH}-1)/b$. This uses the longitudinal placement and initial rest. Changing the bearing or the source history can change the test.

Measure those two first arrivals on a separately calibrated channel, or independently bound the **change** in proper wait at 8 between them. The two required changes for the same registered span differ by more than

$$
 \frac{e^{bH}-1-bH}{b}\ \ge\ \frac{bH^2}{2}.
$$

An absolute bound on each candidate change smaller than half the displayed difference separates them. Include errors in registration, clock conversion, slope and exposure before applying it. At $b=10^{-6}$ and $H=184$ the last lower bound is 0.016928 in these units. No synchronization of origins is needed. The same gate in the two accounts waits different amounts on different first arrivals. Orders and registered intervals alone cannot certify this drift bound.

Run `python3 -IBS star.py` for [rational controls](star.py) and `python3 -IBS collapse.py` for the underlying archive replay. The controls check the uniform margins, the two placements, the clock conversion and the discrimination bound. The geometry, proper times and detector behaviour are conditional. No measurement of free motion or stress is inferred from the gates.

[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/fit.py
