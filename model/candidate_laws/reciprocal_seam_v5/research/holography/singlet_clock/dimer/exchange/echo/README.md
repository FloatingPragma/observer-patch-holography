# Can a sender time a flight from electric work?

**2a · Yes on two prepared junctions.** The sender launches
one charge and later asks if it came back. A phase chosen
at the other tip makes the reflected signal visible at the
sender. Change a single link's initial field and repeat.
The phase change times the interval between the two passages
of that link. The reader needs two local field differences
and the sender's counts. It receives no path lengths, sealed
priorities or dates.

Both [location clocks](../CLOCKS.md) agree with the phase
intervals on every tested flight. Leaving out the price
on inactive contacts gives one third of the time and fails
every charged comparison. The neutral returns but gives no
field clock. These results time local events in the release
calibration. The electric conversion and the preparation
are inputs. The phase measures a change in link work and
gives no absolute rest energy.

[Plan](PLAN.md) · [Flight](echo.py) · [Simulation](experiment.py)
· [Counts](counts.json) · [Reader](read.py) · [Checks](test_echo.py)
· [Clock comparison](audit.py) · [Three senders](CIRCUIT.md)

## Two tags and one final question

Use the [homes, links and opening](../README.md#which-holders-take-part)
of Level 202 job 20261216-v5-r13952-02. The manifest SHA-256 is
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Every ordered pair of tips takes a turn. Launch a single of
charge $-3,+1$ or zero in thirds at the sender among vacancies.
Keep the sealed list on the whole junction. The continuations
use [Collider columns](../../columns.json) on fresh copies.

Each tip counts services of its own contact. Call the sender's
first service zero. On each of its first $K$ services it adds
phase $x$ on occupancy **after** the exchange. After service
$K$ it asks only whether it holds the single. Independently
the mirror adds a factor $b$ on occupancy after each service.
Compare no change ($b=1$) to a sign ($b=-1$). A second device
absorbs a hit at the mirror instead ($b=0$), counting it as
failure at the sender. Use separate copies. No internal label
or intermediate site is read. The phase operations are supplied.

For each $K=1,\ldots,6$ in the sign scan take $G=2K+1$
equally spaced $x$ around the circle. From the final yes
rates form

$$
 Z_K=\frac{\sum_x e^{iKx}[p_1(x)-p_b(x)]}{G(1-b)} .
$$

Suppose the unique path has $d$ contacts. Each contact serves
once per list of $m$ comparisons. Between consecutive path
contacts, the delays in opposite directions add to $m$.
At the far tip the mark must wait one list before leaving.
Thus the first round trip takes $md$ comparisons from the
first service to the last, or $d$ sender intervals. Missing
a required transfer costs a list. A visit down a side branch
also costs at least a list. The argument concerns the first
possible signal on this tree.

There is no mirror effect before $d$. At $K=d$ the final
amplitude is a polynomial in $e^{ix}$ of degree at most $d$.
Only the path that always stayed at the sender can have degree
$d$, since the sender has only one contact. Call its coefficient
$S$. The only amplitude affected by the mirror is the direct
round trip $R$. It has degree zero and visits the mirror once.
The discrete sum therefore selects exactly $R\overline S$
for either device. Each required hop and stay has nonzero
amplitude here. This derives the first nonzero bin without
assigning a time origin to the mirror. Copying all positions
after every comparison erases the phase contrast.

## A work difference times two passages

Orient a path contact along the outward journey. On sharp
copies, place the mark on either end with the same exterior
account. Record the link values $f,f'$ and form the work
difference $W=(f'^2-f^2)/18$. Repeat with the launch field
on just this cut increased by one for the negative or neutral,
or decreased by three for the positive. Supply the changed
boundary account. The charged work difference changes by
$1/3$ in both cases. The reader uses the four measured
integers. Omit the sender's own contact, where the stay
amplitude of the reference would change.

Between outward and inward visits the direct amplitude
pays an extra phase rate $W/6$ relative to the reference
by the [electric rule](../../../../../../SPEC.md#release-and-detection).
At each crossing, after removing the initial link phase,
the transfer amplitude is

$$
 i g \frac{\sin w}{w}\exp[-i(g+W/12)],
\qquad g=\pi/4,\quad w^2=g^2+(W/12)^2 .
$$

The inward crossing has the same mean price in the original
reference. Both real sine factors are positive over the
fields tested. For a gap of $T$ comparisons there are $T-1$
interior prices and two half prices. There is no further
encounter of this contact with the mark. The direct path
leaves by the next contact before a repeat. All other
dynamics are unchanged, including stays at the third arm.
Writing $Z,Z'$ for the two fringes gives

$$
 \arg(Z\overline{Z'})=(W'-W)T/6\pmod{2\pi}.
$$

Keep every interval in $[0,90]$ consistent with the angle.
The charged rate difference is $1/18$ radian per comparison.
There is no wrapping ambiguity over this range. A neutral
has zero work change and retains the whole range.

## Held times and controls

For each crossed link use the two [separate clocks](../clocks.py)
on the deposited junction at the outward and inward events.
Hold both sets of readings out of the phase inverse. The
controller matches the two stops to the direct visits on
fresh copies, using the release rule. No detector observes
the path of an interfering copy. Each location bank alone
identifies the same local count at every stop. With cuts
numbered from one, the predicted interval at cut $j$ is
$m(d+1-j)$. Under the periodic order the intervals at
cuts two and $d$ therefore sum to the full sender interval.

| Seats | Sender intervals | Interior and far intervals | Full interval | Largest half width, sign | With absorber |
|---|---:|---|---:|---:|---:|
| 7 | 4 | 9, 6, 3 | 12 | .01089 | .02177 |
| 10 | 6 | 15, 12, 9, 6, 3 | 18 | .07287 | .14573 |

Both charged preparations and all six orientations on each
junction agree. All 192 charged intervals include the held
difference and exclude either one-count shift. The maximum
absolute midpoint error is below .032. All 48 full intervals
exclude either shift too, with midpoint error below .043.
The two devices share the same held clocks. On the changed
release only the active visits pay the link price. The
interior now contributes $d-j$ prices plus the same two
halves. All 96 charged comparisons admit $T/3$ and exclude
$T$. All 144 neutral comparisons including controls retain
the whole range.

## Sampling and scope

The counts use grouped binomial draws with $N=2^{36}$ copies
per terminal phase setting. These large counts are simulated
from computed probabilities. The squared weights for either
quadrature sum to $1/[G(1-b)^2N]$ across individual trials.
For at most 1,024 scans, Hoeffding and the union bound give
a disk radius

$$
 \epsilon=\sqrt{\log(4\cdot1024/.005)/[G(1-b)^2N]}+10^{-10}.
$$

For a resolved disk use angular error
$\arcsin(\epsilon/|\widehat Z|)$ and add the two errors.
Keep unresolved answers. Each clock histogram uses $2^{20}$
copies. Bound each home fraction by
$\sqrt{\log(2\cdot2400/.005)/(2\cdot2^{20})}+10^{-9}$.
There are 756 scans and 2,112 clock marginals. Together
the intervals have at least 99% sampling coverage. The
additional terms allow for numerical error and rounding.
The checks compare the complete generators and the individual
path factors with the Collider calculation.

The three instruments share the release calibration. This
tests whether the electric phase counts waits on the same
events. Turning these counts into proper time would require
an independent duration on the same source variation. The
[velocity experiment](../../../../common/settled/velocity/README.md)
uses the greatest speed on a line. A return across a junction
also includes the service order at its centre.

With the [module prefix](../../README.md#reproduce) run

```sh
python -m "$m.guides"
python -m "$m.exchange.echo.experiment"
python -m "$m.exchange.echo.audit"
```
