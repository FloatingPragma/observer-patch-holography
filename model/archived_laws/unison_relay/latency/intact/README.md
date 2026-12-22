# Time an intact return with a later detector

**A double comes home intact, leaves again and is read after it
meets a vacancy.** On two ordinary Relay paths the later sign,
measured across controlled repeats, resolves the earlier round trip
to within 0.00035 nominal periods of two. The final interval is
fitted independently. This separates the intact phase from the
meeting in that timing model. The [split-clock test](../split/README.md)
finds a shorter fit at 5. [Additional measurements](../gates/README.md)
exclude it when the timing transfers across settings.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Training records](returns.npz)
· [Receipts](receipts.json) · [Withheld records](held.npz) ·
[Receipts](held_receipts.json) · [Inversion](inverse.py) ·
[Forecast](forecast.json) · [Check](check.json) ·
[Independent tests](test_intact.py)

## 1 · Follow one load and the same hand

In the [inventory](../carrier/README.md) the twenty previously
timed first returns all involve neutralization before detection.
Of the 64 intact returns with a later active read on four panels,
two have their first read on write three and a first leg consisting
of a single axial contact. Its port is 1. The departures are at the
origin's first slot and the arrivals at the other home's last slot.
Selection on the earlier paths and port labels is retrospective.

| Opening | Intact closes from origin through write two | Third write | First read |
|---|---|---|---|
| 202612393 | 0 → 1 → 0 | 0 → 4 | 4 |
| 202612444 | 5 → 19 → 5 | 5 → 15 → 10 | 10 |

The two reciprocal codes on every crossing before the last are
68 and 52. The double swaps with a single and the [hand](../../law.py)
crosses with it. On the last crossing the codes are 58 and 22.
Both loads become single. The hand crosses and is read at that
write's close, then reset. No detector read it on the first two
writes. This tracks a localized distinction through a particular
interaction. It establishes neither its rest energy nor its
long-term stability.

## 2a · Which rotations can the detector distinguish?

The acquisition ran 108 training and 36 withheld full L0
settlements, with 432 active writes and 2,880 seals. It checked
both service orders and delivery at all twenty homes. The only
controlled inputs are the initial hand phase in quarter turns
and the terminal detector uniform. Each threshold uses 18
bisections on complete histories. Slots, contact words, opening
offers, closing and loop readings and every other sign through
the third write match the original. These are repeated settings
on two paths. A single unassisted sign does not give this precision.

Use the agreed contact words, addresses, offer readings and slots.
The [clock inversion](../../elapsed/INVERSE.md) assumes the
registered detector, port and link operations and free frequencies.
Let $F$ denote a free turn and $U_k$ the ordered operations on
the hand after the turn in write $k$. On the first write the
pulse and link are both axial. Each commutes with $F$. Thus

$$
 U_3 F(y) U_2 F(x_2) U_1 F(x_1)
 = U_3 F(y) (U_2 U_1) F(x_1+x_2).
$$

Fit $x=x_1+x_2$ and $y$ independently on $[0,2.1]^2$, using
three input phases, threshold padding of $10^{-9}$, 144-bit
interval arithmetic and subdivision to depth 15. The increments
must be independent of the preparation phase and final uniform.
No division of $x$ between legs is identifiable. Both (0.5, 1.5)
and (1, 1) give the same predictions.

| Origin | Intact round trip $x$ | Third interval $y$ | Predicted fourth threshold | Measured fourth bracket |
|---|---|---|---:|---|
| 0 | 1.999960 to 2.000089 | 0.999948 to 1.000061 | 0.3599470014 | 0.35994338 to 0.35994721 |
| 5 | 1.999915 to 2.000345 | 0.999755 to 1.000061 | 0.4807269223 | 0.48072433 to 0.48072815 |

Intervals are rounded outwards. Both withheld brackets contain
the prediction at (2, 1) and overlap the independent sinusoid
prediction. A [second reader](../../trace.py) following all hands
without detector signs or closing meters agrees on all eight
thresholds. Dropping the crossing of the hands at the even
encounter while retaining the recorded contacts gives a constant
threshold across all four phases, about 0.28427 and 0.24295
respectively. Both miss every measured bracket. Injecting an
intact duration of 1.99 in the reader puts both inferred intervals
below 1.991. These two controls test the inference only.

## 2b · Can the earlier trip fit a static geometry?

Every home uses the reference $\pi/(6\ln3)$ per active write.
The detector records its own sign. The path comparison uses
the agreed journal after delivery. The first two intervals
start and end at the same home. Assume two wall periods there,
including preparation to the first close. Assume the hand
measures proper time on the intact excursion, with the operations
at the positions in the above product. An arbitrary distribution
of turns between noncommuting contacts needs a separate test.

**Scope of the time scan.** The third interval ends at another
station. To check larger offsets retrospectively, the [tests](test_intact.py)
repeat the same inversion on three more squares, shifting each
axis by 0 or 2.1. For a term $c\exp(ux+vy)$ this multiplies
$c$ by $\exp(u\Delta x+v\Delta y)$ and preserves all derivative
bounds. Every added square is empty. The stated results therefore
hold throughout $[0,4.2]^2$.

For example, suppose all stationary wall rates agree and a
[previous neighbour import](../../../unison/versions.py) is a
causal dependence in that geometry. The last detector is one
hop away for 4 → 0 and two for 10 → 15 → 5. Thus the respective
clock offsets of the detector ahead of the origin are at most
one and two periods. The terminal interval spans at most three
wall periods. If that interval also measures proper time and the
maximum lapse $M$ is at most 1.1, then $x\le2.2$ and $y\le3.3$.
Alternatively impose the finite scan limits directly. Unbounded
terminal rotations remain outside this test.

**One-way optical distance.** Under the [static clock
inequality](../../elapsed/GRAVITY.md) the intact trip obeys
$x\le2M\sqrt{1-d^2}$ for a fixed station at the first close.
For $M\le1$ the distance $d$ is less than 0.006299 and 0.009199
wall periods respectively. Neither a speed nor a positive lower
distance follows from the trips. Adjacent home patches even
permit coincident points on their common edge.

For a further conditional test, put the homes at their *face
centres* on the round chart. Both angles are
$\theta=\arccos(\sqrt5/3)>41.81°$. Adopt the earlier
[radar hypotheses](../../elapsed/GRAVITY.md#two-returns-to-home-0).
The 84° difference can be covered by three arcs no longer than
$\theta$. With monotonicity and the triangle inequality,

$$
 1-\delta < D(144°)-D(60°)\le 3D(\theta)=3d .
$$

Common delay then requires $M>1.060639$ from home 0 and
$M>1.060615$ from 5. Conversely, $M\le1$ requires excess far
delay $\delta>0.98110$ and $\delta>0.97240$ respectively.
These are necessary bounds with the stated calibration.
The same argument works at any separation above 28°. Allowing
arbitrary points in adjacent patches removes that premise.
No interior rate or detector delay was measured here.

## Replay

From the repository root use

~~~sh
p=model.candidate_laws.unison_relay.latency.intact
python -m "$p.inverse" train
python -m "$p.inverse" check
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/intact
~~~

For new acquisition in a disposable checkout use the same module
prefix with **runs**, the local Large Defect Collider checkout
path and **train**. Compare the forecast before using **held**
in place of **train**. The drivers replace their archives.
