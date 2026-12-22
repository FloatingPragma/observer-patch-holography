# Can both observers receive the other's last packet in an expanding universe?

**2b · A test from each receiver's clock.** In the settled L2-6093
history, observers 0 and 319 both finish active write 165. Each
records the other's complete active packet at local write 178.
Those are two pairs of local labels. Their clock origins need
never have agreed. On the proposed round scale, if both observers
follow the expansion, these receipts bound the expansion per period
to **less than 0.000116** at the centres of their patches.
Identifying one ordinary modular increment directly with the
de Sitter clock would give **2.995**. The two predictions are
incompatible on this assignment.

[Observer records](manifest.json) · [Reader](inboxes.py) ·
[Per-receiver evidence](inboxes.json) · [Independent checks](test_inboxes.py)
· [Lean implication](Fringes.lean) · [Clock and field calibration](RECIPROCAL.md)

## What did each observer receive?

**1 · Settlement and 2a · measurements.** The [packet reader](../../archived_laws/unison/observer.py)
checks the active histories and the [local seals](../../archived_laws/unison/versions.py).
Each seal commits to the set of newly received origins at every
delivery write. Recover the two arrivals from the verified
[flood routes](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/delivery.py) and check the distances again
by growing a separate set of reachable addresses. Examples from
the last active packets of L2-6093 follow.

| Origin | Local write | Closing report | Last relay | Receiver | Arrival | Receiver's last arrival from anyone |
|---|---:|---|---:|---:|---:|---:|
| 319 | 165 | Edge 441 reads −0.144111 | 3 | 0 | 178 | 188 |
| 0 | 165 | Edge 1 reads −0.807788 | 317 | 319 | 178 | 186 |

The values help identify the packets. A seam has two witnesses.
The evidence for a delivery is the sealed arrival of the complete
origin record. Neither value alone proves when a new signal
had to leave. The physical hypothesis under test is that the
newly committed origin packet can influence the receiver only
after that origin commits it. An address that represents a
nonlocal code could invalidate this placement.

## A test without synchronized origins

Use units with light speed one. Test two free, comoving observers
with a common proper period $P$ per write, including delivery.
Their offsets are unrestricted. Take the origin of observer 0
as the reference epoch **for this chart**. Adopt the
[gauge area](SPACING.md) and [round directions](SHELL.md) there.
The initial radius in periods is
$a=\sqrt{6\sqrt3 F/(16\pi)}$ for $F$ homes. Write $L$ for the
initial straight separation divided by $P$. The metric scale and
the identification of addresses with physical places are supplied.

In a spatially flat expanding [de Sitter slicing](https://arxiv.org/pdf/hep-th/0110007)
put $h=HP$ and measure chart time $t$ in periods.
The metric divided by $P^2$ is
$-dt^2+e^{2ht}d\mathbf x^2$.
Every receiver can translate $\mathbf x$ by its own comoving
position. In that receiver's view, the range on the chosen slice
is $e^{ht}\|\mathbf x_j-\mathbf x_i\|$ in periods. Every freely
comoving neighbour recedes at the same fractional rate. This is
the expanding three-dimensional interpretation being tested.

For any increasing optical time $f$, let both origins send at
their own label $T$ and receive at their own label $T+d$.
Let the other clock start $\delta$ periods later than observer 0.
Even allowing a direct light path with no relay costs, both
inequalities have to hold.

$$
L\le f(T+d+\delta)-f(T),\qquad
L\le f(T+d)-f(T+\delta).
$$

For $\delta\le0$ the first right side is at most $f(T+d)-f(T)$.
For $\delta\ge0$ the second is. Zero offset attains both bounds.
Thus optimizing over offsets gives an exact criterion for these
two direct paths. With $f(t)=-e^{-ht}/h$ it is

$$
L\le \int_T^{T+d} e^{-ht}\,dt
= e^{-hT}\frac{1-e^{-hd}}{h}.
$$

At zero expansion the limit is $d$. The integral decreases strictly
with positive $h$ here. The Lean theorems
**Spindle.Inbox.two_deliveries** and **Spindle.Inbox.de_sitter**
prove the offset elimination and substitution. The association
of labels with events, the metric, area, numerical inputs and
reported root approximations remain separate.

## How much freedom do the detectors have?

At the two patch centres the separation is 6.482 periods on L1
and 12.744 on L2. Also allow fixed comoving locations anywhere
in the two closed angular triangles. Project each unit corner on
the normalized difference of the centres. The projections have
opposite signs on opposite patches. A normalized convex combination
of each triangle's vertices stays at least as far along its side
of this axis. This gives a lower separation bound of 4.7801 on
L1 and 10.9881 on L2. The nearest pair of actual vertices gives
an attainable separation of 4.7810 and 11.0476 respectively.

The table gives the limiting $HP$, rounded. The patch column
uses the lower separation bound, so it is an upper limit on what
can work. The vertex column is a concrete placement.

| History | T | d | Centres | Any patch location, upper limit | Vertex control |
|---|---:|---:|---:|---:|---:|
| L1-6092 | 25 | 6 | fails even at zero | 0.008121 | 0.008115 |
| L1-7092 | 6 | 6 | fails even at zero | 0.025362 | 0.025342 |
| L1-8092 | 18 | 6 | fails even at zero | 0.010832 | 0.010824 |
| L1-9092 | 9 | 6 | fails even at zero | 0.018986 | 0.018972 |
| L2-6093 | 165 | 13 | 0.00011591 | 0.00098038 | 0.00094893 |
| L2-7093 | 87 | 13 | 0.00021260 | 0.00179841 | 0.00174071 |
| L2-8093 | 66 | 13 | 0.00027418 | 0.00231953 | 0.00224511 |
| L2-9093 | 44 | 13 | 0.00039364 | 0.00333082 | 0.00322392 |

**Controls.** At $HP=0.0001$ all eight vertex pairs admit both
direct transmissions. A nonexpanding chart does too. On L2-6093
even moving emission back one write, keeping receipt fixed and
allowing both full patches gives $HP<0.001417$. The ordinary
conversion $HP=2\pi u$ with $u=\pi/(6\log 3)$ misses every pair
even with these allowances. The [fast alternatives](WINDING.md)
make this problem worse for free comoving observers. Passing a
direct two-packet test does not supply the intervening relay
timetable, continuous moving clocks or a measured expansion rate.

## What would a stationary observer see instead?

**2a · Predictions for a new measurement.** The fast timetable
uses accelerated homes on a static shell. One can centre a radar
chart on each of them while retaining **all** of the other
proper clock rates. Take $K=2\pi u$, $\sinh\chi=Ka$ and
$N=1/\cosh\chi$. Here $K$ is the elapsed *central static time*
per write in horizon units. The shell proper period satisfies
$HP=NK$. These homes do not follow the comoving trajectories above.

Give each receiver a sky direction $\mathbf v$ in its local
orthonormal frame, radar range $\rho$ in periods and radar time
$s$ on its own clock. The [static optical geometry](SHELL.md) is
hyperbolic. Centre its polar coordinates at that receiver.
For outward unit vector $\mathbf n_i$, the hyperbolic cosine
rule gives the lapse relative to that receiver,

$$
A_i=\frac{1}{\cosh(K\rho)+\tanh\chi\,
(\mathbf n_i\cdot\mathbf v)\sinh(K\rho)}.
$$

In the receiver's coordinates the metric is

$$
ds_{\rm physical}^2/P^2=A_i^2
\left[-ds^2+d\rho^2+\frac{\sinh^2(K\rho)}{K^2}d\Omega^2\right].
$$

At the receiver $A_i=1$. For a stationary target $j$ on the same
shell, let $\gamma$ be the angle between their two supplied
directions in the original chart. A direct echo with zero
turnaround delay gives

$$
\rho_{ij}=\frac2K\operatorname{asinh}(Ka\sin(\gamma/2)),\qquad
\tan\alpha_{ij}=N\cot(\gamma/2).
$$

Here $\alpha$ measures the bearing away from the inward direction.
Substituting $\mathbf n_i\cdot\mathbf v=-\cos\alpha$ gives
$A_i=1$ at the other clock as required. The reverse measurement
gives the same delay. Independent tests compute the retarded
direction by projection in the hyperboloid embedding.

| Prediction from observer 0 on L2-6093 | Ordinary | F30 |
|---|---:|---:|
| Immediate echo from 319, local periods | 4.86555 | $2.644\times10^{-6}$ |
| Bearing of 319 from inward, radians | 0.03253 | $3.263\times10^{-9}$ |
| Largest such angle among all other homes | 0.48500 | $5.283\times10^{-8}$ |

All these ranges stay constant in this stationary interpretation.
The nearest and furthest directions are confined to part of the
sky. Having the receiver at the coordinate origin does not make
it a freely comoving centre of expansion. The [travel control](WINDING.md)
permits waits. No archive supplies the immediate echo or these
bearings. A return measured twice with controlled turnaround,
and an independent check of the target clock, could test this
difference. The records so far select neither expansion nor
a gravitational field equation.

## Reproduce

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.inboxes"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_inboxes.py
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/Fringes.lean
~~~
