# Can two local readings date a signal with no duration label?

**2a · Observer measurements.** On Level 1, homes 5 and 6
compare their two spinning probes. Either probe alone can
turn many times during a release. Their joint record picks
one interval. It predicts the sign difference between a
blank and a pulse at the [field receiver](README.md).
The experiment supplies common start and stop events
for each batch. Each observer uses its own calibration.

At the stronger interaction the [report](../__main__.py)
gives these calculated intervals in accumulated phase
of the first electric step on the ordinary background.

| Receiver | Sender | Choices at 5 | Choices at 6 | Joint interval | Reserved phase |
| --- | --- | ---: | ---: | --- | ---: |
| 12 | 25 | 28 | 19 | 1.986753 to 1.986997 | 1.986875 |
| 25 | 12 | 28 | 19 | 2.178003 to 2.178247 | 2.178125 |

The choices of exposure and the window use exploratory
calculations. On Levels 2 to 4 the witnesses are 4 and 5.
For both couplings and directions the interval width is
below 0.00037. The receiver can separate the two messages
by more than 0.08 in mean sign on at least one axis.

## Read the two hands

Use the [settled preparation](../README.md). Leave the
three signal faces free. Also leave the first spin of
neutral slot 8 at the first witness and colour slot 0 at
the second free to change parity. Each retains one
occupation. These homes have no direct contact with each
other or the active faces. Check all other occupations
and exterior links as in the [detector protocol](../DETECTION.md).
Their projection removes all net hops. An exchange that
returns the occupations contributes on a single edge.
The diagonal interaction reaches one contact. No term in
the projection connects the witnesses with one another
or with a moving face. The three evolutions therefore
factor up to the common monitoring error.

At each witness take the [five comparisons](../WORK.md)
for its own component. Call its local tick length $t$.
With one other circulation setting record the decrease
$\delta_1$ of the ordinary reversal when a face through
the witness carries one unit. The ordinary first step
price in radians per tick is $P=3B\delta_1/(5C)$.
This follows from the [face calibration](README.md).

In the ordinary and flipped basis the projected generator
in ticks relative to the ordinary diagonal is

$$
 H=\begin{pmatrix}0&tu(a-\lambda M)\\
 tu(a-\lambda M)&D\end{pmatrix}.
$$

The other occupations have total mixing $-2S+M$ on the
weighted star. The self term of the occupied orbital
cancels by normal ordering. An incident hop meets an
ordinary neighbour only in the flipped component. Its
exchange contributes $2t\lambda W/3$ to $D$ and zero to
the off-diagonal. Thus $D=2tM(a-\lambda M)+2t\lambda W/3$.
Since $B=2tMa$, $C=4t\lambda M^2$ and $C_Z=4t\lambda u^2$,
the eigenvalue difference is

$$
 \Omega=\sqrt{D^2+(B-C/2)^2 C_Z/C}.
$$

The [reader](hands.py) computes $s=\Omega/D$ and
$\nu=\Omega/P$. Launch the positive $Y$ spin. On separate
copies read $Y,X$. At an unknown duration $q$ in first
step units their means are $\cos(\nu q),\sin(\nu q)/s$.
The observer scales the second sign by $s$ and keeps
every compatible turn on $0\le q\le 2.5$.

## Rule out a second turn on the whole window

Enclose each scaled observation by a disc about the
reported centre. For a disc of radius $e<1$ meeting the
unit circle the angular error is at most $\arcsin e$.
For each hand take an upper bound on this radius over all
possible signs. Include the uncertainty of $s$ in the
second sign. Write $u,v$ for the central speeds, faster
first. For two possible durations differing by $d$,

$$
 |ud-2\pi j|\le c,\qquad |vd-2\pi k|\le b.
$$

Here $c$ is twice the first angle bound plus 2.5 times
the width of the first speed interval. Use the second
hand for $b$. For $d\ge0$ test every integer $j$ from
one through $\lfloor(2.5u+c)/(2\pi)\rfloor$. Each must
satisfy the exclusion

$$
 2\pi\,\mathrm{dist}(jv/u,\mathbb Z)>b+cv/u.
$$

The smallest excess exceeds 0.009 radians on these
preparations. Only $j=0$ survives, so $d\le c/u$.
The reader rejects a tie or an empty intersection.
The [tests](test_timed.py) also try commensurate speeds,
opposite errors at 160 delays and direct evolution of
the occupied Wilson determinants.

## 2b · Shared events and scope

The [receiver](timed.py) divides the joint interval by
its own calibrated step price. This gives a range of
equivalent local ticks. The forecast adds the radius
of that range times the generator norm to the amplitude
error. The reserved calculation uses the hidden exposure.
These comparisons assume repeatable preparations with
the same two flags across independent copies. The signal
and both hands share the finite monitoring bound for
at most five generator units. A failed check scores zero.

At each appointment the 1798 calibration means use
68546 independent copies each. The four witness means
use 1753019 each at error 0.003. The four field means
use 246519 each at error 0.008. The three risks add to
0.01 by the [phase count bound](../../settling/phase.py).
The calculated witness intervals include twice the
sampling and monitoring radii. They use no sampled tape.

[Unison Rise](../../../../../../unison_rise/README.md)
checks alternating replies in a settled journal. Here
both hands observe a common interval without exchanging
start and stop replies. A proper-time comparison needs
independent local events and travelling instruments
on this same law. Repeating the test with the two
witnesses moving relative to the receiver would test
whether the same geometry predicts all three readings.
