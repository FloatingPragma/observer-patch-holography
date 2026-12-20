# What reaches the opposite observer?

**Observer 11 can respond to a choice at 2 on its very next active
write.** A copy of 2's entry needs five imports to reach 11.
A 3+1D chart fits the import order exactly on five writes and
excludes that response if interpreted as the entire causal order.

[Law](README.md) · [Order and intervention plan](CONE_PLAN.md) ·
[Chart reader](chart.py) · [All counts](chart.json) ·
[Fresh trial plan](SIGNAL_PLAN.md) · [Reproduction](REPRODUCE.md)

## 2b · A chart a receiver can construct

Start with the [32 ordinary histories](fit.json.gz). Each receiver
verifies the same list of measurements and comparisons. Each active
[commitment](../unison/versions.py#L95) includes its own previous
prefix and that of each of its three neighbours. Propagate these
references one entry at a time. Two events are ordered here when
the earlier commitment enters the later one. A silent hand still
has a journal entry. This order omits the internal appointments
that produced each entry.

From the off-diagonal parent matrix take the three leading
nonconstant eigenvectors and normalize the rows to unit vectors
$n_i$. The eigenvalue is $\sqrt5$. The dot products at minimum
import counts zero to five are respectively

$$
1,\quad \sqrt5/3,\quad 1/3,\quad -1/3,\quad -\sqrt5/3,\quad -1.
$$

These numbers follow from the parent matrix alone. The reader
checks them on each verified history. In a five-write window let
$j=-2,-1,0,1,2$ index the local versions about the middle label.
A retrospective flat chart uses

$$
\eta_j=0.75j,\qquad T_j=\tan\eta_j,\qquad
X_{ij}=n_i/\cos\eta_j .
$$

A receiver can translate by its own position at a chosen event
and read a direction and length to each other event in that chart.
The sign of the squared interval follows from the sign of
$n_i\cdot n_k-\cos(\eta_j-\eta_l)$, since both cosines in the
denominator are positive. The angles by hop count lie on the
required sides of the four thresholds. All 1,940 comparable and
3,010 incomparable pairs per window agree, strictly off the light
cone. Eight histories give 63 overlapping windows. The test concerns
one recurrent import rule. Overlapping windows are dependent and
their flat charts are local.

### Why a plane fails in this class

Assume one flat direct light-cone chart, in which causal pairs
are exactly the ordered pairs. Allow arbitrary event positions
and times. Each first event precedes every last event except its
unique antipode. Remove an event with maximum chart time among
the first events. Each remaining first event is at or before
**every** last event in chart time. For its incomparable antipode,
the omitted event supplies this time bound. A common time cut
therefore exists.

For each possible deletion the [finite check](chart.json) gives
four middle homes. The three candidate lists are
$(0,8,11,19)$, $(0,9,10,17)$ and $(1,7,10,18)$.
For every nonempty proper subset of the chosen four, one remaining
first event reaches exactly that subset and one last event is
reached by exactly that subset. This supplies the hypothesis of
[Loom.Diamond.no_plane](../unison_loom/Diamond.lean#L89).
Thus three spatial dimensions are necessary and sufficient for
this particular flat representation. No equal-rate premise enters
the lower bound.

### What the clocks leave free

The flat chart measures unequal proper intervals along straight
segments between successive entries of one home, about 3.220
and 0.856 in chart units. A constant unit conversion fails.
With $X=n\sec\eta$ continuously along the home, proper time is
$\sec\eta\,d\eta$. A conformal multiplier
$(\gamma/0.75)^2/(1+T^2)$ on the metric gives the same proper
interval $\gamma=\pi/(6\ln3)$ per write. This is a supplied
calibration. A home clock has no measured global time origin.

For any number of writes take a round spatial two-sphere, or its
equator in a round three-sphere. The shortest angular distances
are identical. Use a comoving proper period $\gamma$ and a scale
$a$ such that each integral of $d\tau/a(\tau)$ over a period lies
in $[0.74,0.78]$. The reader checks all 303,800 pairs, including
217,020 comparable pairs, for increasing, constant and decreasing
scales. Raising the upper step to $\pi/4$ would admit an antipode
at four steps. Neither the third intrinsic direction nor the sign
of expansion follows from these records of order. A launch timed
0.04 period after an entry would distinguish the two constant end
scales at the nearest neighbour, since $0.96(0.74)<0.72973<
0.96(0.78)$. This needs subperiod launch and arrival clocks.

## 1 and 2a · The comparison that changes the interpretation

Change one first detector outcome outside the strict pairs on each
of the 47 eligible occasions in the eight longer histories. Use
two complete fresh settlements per comparison. Sixteen give a
different next visit list or contact word somewhere. Five change
a word beyond one import even after matching by partner.
[Outcome pairs](draw_read.json)

Repeat those five with ordinary detector uniforms. At the one
selected site substitute an analyser aligned with the calibrated
incoming hand or orthogonal to it. The rays are supplied from the
opening calibration, with no later readings. The instrument changes
one recorded sign. All five contrasts recur.
[Selectable settings](axis_read.json)

For 202612765 the sign at 2 changes the priority of the comparison
2–3. At 3 the first two partners are 4 then 2 on plus, 2 then 4 on
minus. Changed comparisons continue along 3–4, 4–0, 0–6, 6–15,
15–10 and 10–11 within the same write. At 11 the partner list
stays 12, 10, 16. The three local words change from 40, 40, 40
to 40, 28, 10. A word records both incoming and outgoing loads.
The last reported load at 11 changes from one to zero.

### A prediction without matching the original offers

Compute the next priority order from the first records and ballots.
At any serviced edge let the incoming loads be $a,b$. A fair split
has mean $(a+b)/2$ at either end for every incoming history.
As the order is fixed before the fresh draws, applying that averaging
map to conditional means gives the exact subsequent means, even
for dependent neighbours. The [reader](signal_mean.py) needs
neither later offers nor the next visit list. It predicts every
next visit list in [384 full settlements](signal.json.gz).

| Load reading on write two | Predicted plus less minus | 192 paired differences, mean ± one standard error |
| --- | ---: | ---: |
| 4 at its first contact | 3/8 | 0.34375 ± 0.03437 |
| 11 at its third contact | 51/1024 | 0.05208 ± 0.01608 |

The [measured differences](signal_read.json) at 11 consist of ten
increases and 182 ties. This establishes a dependence of a
distribution under the two prescribed apparatus settings. The
averaging calculation is a prediction. Every observation comes
from the [complete settlement driver](signal_runs.py).

The [moving clock comparison](CLOCK.md) tests an alternative
schedule with several local contacts within each period.
A physical timing model must include the ordered local
appointments, signal transfers and their durations. An import
count is a clock for copying records. Taking its cone as a bound
on all influences fails on this preparation. The result supplies
no speed in physical units, superluminal signal or change of
physical volume.
