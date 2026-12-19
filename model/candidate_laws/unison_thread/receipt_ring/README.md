# How much time could the journal have spent off a direct path?

**Five receivers together exclude a direct Euclidean interpretation of every terminal packet delay as pure flight.** Allow each its own steady clock period and arbitrary offset. At least one directed delivery needs an excess of at least **0.381966… mean periods** above the direct distance in travel-time units. The lower bound is sharp in this endpoint model. It does not say how far the message actually went, or how much time a material relay spent processing.

[Reader](read.py) · [Six receipts with 30 local chains](receipts.json) · [Tests](test_ring.py) · [Integer identities](geometry.py) · [Lean algebra](Slack.lean)

## 1 · Which histories?

This is a retrospective test of the [paired clock runs](../paired_clock/README.md) on [Thread](../law.py). L2-1612001 and L3-1613001 each have pp, pm and blank arms. The preparation conditions opening loads, ballots and offer orders through 67, then allows free repair until consent. The arms reuse draws. The test uses all six settlements without treating them as independent trials. No new simulation or random-start frequency estimate enters here.

## 2b · Which records agree?

Use the five homes at original corner 0 in the order shown. Each receiver starts with its own terminal packet at its last active write T. The table gives the first local receipt of each of the five packets at receiver 0. The other receivers see cyclic shifts of this row, aligned with their own packet at T.

| Level | Origins in order | Receipt writes at 0 | Last receipt from anywhere | Empty check and seal |
|---|---|---|---:|---:|
| L2 | 0, 16, 32, 48, 64 | 72, 73, 74, 74, 73 | 95 | 96 |
| L3 | 0, 64, 128, 192, 256 | 70, 71, 72, 72, 71 | 117 | 118 |

These times agree across arms within each level. The topology and delivery rule fix the differences from T. The electrical setting can affect the stop in principle. After T no fresh field measurement is taken. Each delivery commit advances the [Spindle hand](../../unison_spindle/law.py) with low phase π/6 and high phase (3+√5)π/12. The reference modular increment is π/(6 log 3). The owner reads the hand at seal. There is no separate sign at each intermediate receipt. The seal sign can change between arms.

[Thread delivery](../../unison_shuttle/records.py) verifies each receiver's own inbox, including the contact histories through T, the other active readings and the common digest. [Delivery replay](../../chime/delivery.py) gives the newly arrived origin handles at each write. The [local chain](../../unison/versions.py) commits to those sets, the final private sign and the common active digest. The reader checks all 30 chains against the raw runs, independently deriving distances by graph search and recomputing those commitments. Swapping two arrival times while preserving packet counts or flipping one private seal sign breaks the match. The commitments establish sets per write. They give no order inside each set and no unique relay when routes tie.

**Receiver 0 alone** can read its receipt row and calculate the other rows under the delivery rule. It does not receive the others' private signs or terminal chains. The full check uses the five owners' records side by side. Any one row alone fits zero delay on a Euclidean line, for example with positions 0, 1, 2, −2, −1 and equal clocks for the row at 0.

## 2a · Does the terminal delay time a material exchange?

For an active commit a home takes its preceding version and those of its three neighbours. Induction gives the first ancestry of the full version at origin i and write t at home j on write t + graph distance, within active service. Reading the payload requires the supplied lossless handle convention. A digest alone would be insufficient. At T a separate flood propagates the terminal origin handles. Each forward step costs one local delivery write. This instantiates the read order in the [consensus paper](../../../../paper/reality_as_consensus_protocol.tex) (`thm:journal-ball`, `prop:receipt-order`). The shared-order corollary there names Spindle. Here the corresponding reference rule is checked on Thread. Contacts, shared meters and consent can carry some information before a full version arrives. See also [247's available prefix](../paired_clock/LOCAL.md) and [the order comparison](../radial/TIME.md).

The control uses **only the active packets delivered to 0** in pp, checking both endpoint words 68 and 52, appointment slots and hand disclosures for the eight 0 → 3 → 2 → 3 → 0 trips on each level. Homes 0 and 2 have graph distance two. The first trip has transfers on 2, 3, 4, 5. Home 2 takes the excess on 3, while 0's full launch version first enters its ancestry on 4. Home 0 takes it back on 5, while 2's full reply enters on 6. On the four shorter trips each take precedes the corresponding full version by one write. On the four longer trips only the close labels coincide. On L3 the trip at 12, 13, 18, 19 has zero intervening contact slots at 3 on both legs. A commit and a hand turn still intervene. The durations of those operations remain uncalibrated.

Thus the terminal receipts cannot supply the independent **upper** bound on nonflight time below two A intervals needed in [the material delay argument](../paired_clock/Delay.lean). That argument still allows every half-flight time between zero and one A interval. The [two shared events comparison](../../../../paper/screen_microphysics_and_observer_synchronization.tex) (`prop:clocks`) requires matched events. Sending and receiving a packet are different events. The [clock and echo comparison](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) (`prop:cap-echo`) uses a calibrated light echo. A delivery write does not establish one.

## Sharp endpoint bound

Use cyclic indices 0 through 4. Let $k_{ij}$ be the measured number of receipt writes, one between neighbours and two across diagonals. Suppose a stationary chart assigns each home a position $z_i$ in any Euclidean dimension, a time $t_i$ for its own T, and a positive period $p_i$ for its first two delivery intervals. Express lengths in travel-time units at a common speed. Normalize the mean period to one. Allow independent nonnegative residuals on all 20 directed deliveries, including routing, processing and readout delay. The comparison is

$$
t_j+k_{ij}p_j-t_i=\|z_i-z_j\|+h_{ij},\qquad 0\le h_{ij}\le H.
$$

This model only constrains endpoints. No assumption of simultaneity, equal periods or symmetric residuals is needed. It treats receipt labels as exact in this clock model. Arbitrary signed rounding errors, drifting periods, moving homes or a different optical metric would require separate bounds.

Write $\phi=(1+\sqrt5)/2$. The minimum possible $H$ over all dimensions is $2-\phi$. A regular unit pentagon with equal periods and offsets attains it, with zero residual on sides and $2-\phi$ on diagonals. An actual route along two sides already accounts for that much excess over the chord. This example needs no processing delay.

### Proof

Let $x=t+p/2$, $y=t+p$, $r=p-1$, and define

$$
X_i=|x_{i+1}-x_i|,\quad Y_i=|y_{i+2}-y_i|,\quad
a_i=(r_i+r_{i+1})/2,\quad b_i=r_i+r_{i+2}.
$$

Combining both directions on each pair gives $X_i,Y_i\le H/2$. The side and diagonal lengths obey $s_i\le1+a_i-X_i$ and $d_i\ge2+b_i-H+Y_i$. Write $S=\sum s_i^2$, $D=\sum d_i^2$, $V=\sum r_i^2$.

Let $L,N$ denote the Laplacians of the side and diagonal cycles and $P$ the orthogonal centering projector. The identities $L+N=LN=NL=5P$ and $L^2=4L-N$ give

$$
\sum X_i^2+\sum Y_i^2-V/4=\|Lx+Ny\|^2/5,\qquad
4\sum a_i^2=4V-r^TLr\le3V.
$$

Indeed $r=2P(y-x)$ and $5L-5P=L^2$ is positive semidefinite. For each Euclidean coordinate use

$$
\phi^2L-N=\phi\big(L-(3-\phi)P\big)^2.
$$

Summing gives $D\le\phi^2 S$. [Integer arithmetic](geometry.py) verifies these matrix identities, separating the rational and irrational coefficients using $\phi^2=1+\phi$.

Suppose $H<2-\phi$. Use $(a_i-X_i)^2\le2a_i^2+2X_i^2$, the zero sums of $a_i,b_i$ and the tangent of the square at $2-H$ for diagonals. Then

$$
S\le5-2\sum X_i+8\sum X_i^2+6\sum Y_i^2
\le5+(4H-2)\sum X_i+3H\sum Y_i,
$$

$$
D\ge5(2-H)^2+2(2-H)\sum Y_i.
$$

Since $H<1/2$, $H\phi^2<1$ and $2(2-H)>3$, these bounds force $D>\phi^2S$, a contradiction. [Lean](Slack.lean) checks the pair inequalities, the bounds for individual squares and the final aggregate implication given the summed inequalities. The matrix checks and the argument joining them to the data are separate.

At the endpoint $H=2-\phi$ both coefficients $2-4H$ and $2(2-H)-3H\phi^2$ are still positive. Equality forces $\sum X_i=\sum Y_i=0$. Both cycles are connected, so $x$ and $y$ are constant. The periods are equal and the offsets coincide. All sides must then attain one and all diagonals must attain $\phi$ to satisfy $D\le\phi^2 S$. This equality case would require an independent upper bound at the optimum before it could identify a pentagon in the records.

The same terminal times admit zero residual along unit arcs of a circle of circumference five. A short line with arbitrary delays also fits. The observations constrain the direct Euclidean timing interpretation. They leave dimension, expansion, curvature and gravitational response open.

## Reproduce from the repository root

```sh
d=model/candidate_laws/unison_thread/receipt_ring
python -m model.candidate_laws.unison_thread.receipt_ring.read \
  ../runs/thread-clock-161 ../runs/thread-clock-161-blank | cmp - "$d/receipts.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Slack.lean")
```

The first command with Python needs the six raw runs and checks their pinned manifests. The tests use only the compact evidence and code.
