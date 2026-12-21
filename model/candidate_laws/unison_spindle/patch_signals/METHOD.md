# What can two patches distinguish?

[Readings and replay](README.md) · [Replication plan](PLAN.md)

The derivations use the Unison Spindle instrument and its matched
Unison Loom control. The final law has not been found. The two
experiments have different disclosure rules.

## 1 · Substrate

### What can the unknown transfer change?

An opening contrast is the difference of the two offers. The
[loop reader](../field_return/survey.py) uses the first contrast
divided by $\sqrt{12}$ as the angle at each contact. A gain is
the change of the lower address's load. Given those gains the
reader predicts the loop means before each update and the
electric means after it. Use the nominal law step $h=1/3$.

The [two patches](apparatus.py) take the corners within two
steps of 0 and 3. Their centres are twelve steps apart on the
address graph. A loop uses incoming links at its corner. A link
update uses its previous value, electric memory, gain and the
loops at its two ends. A change can therefore reach at most
one more corner per update with all other gains fixed.

For the clock comparison the last possible panel follows three
updates. To read a loop at radius two, keep all initial links
touching radius five or less. Keep first gains touching radius
four or less and second gains touching radius three or less.
These bounds allow one shell per remaining update. Fill the
other entries with zeros. Each mask uses 230 first contrasts,
170 first gains and 110 second gains. Their incident homes and
the homes at the measured corners lie in disjoint sets of 160
on the two sides. Random padding and a full traversal test this
restriction. It concerns data used in the forecasts. Both
observers receive a larger history.

### Why does the opening sign stay fair?

In the signal comparison mark the internal contacts at the
source whose incoming total $n$ is even. For comparison bit $b$
the lower outgoing load is

$$
 \lfloor n/2\rfloor+(n\bmod 2)b.
$$

Flipping every marked contrast leaves this result fixed. By
induction over the first appointments it also leaves eligibility
and unmarked decisions fixed. At each subsequent appointment
the same electric reading enters both offers and cancels in
their difference. With the same subsequent noise the new field
therefore changes neither transfers nor the stopping decision.
The hand gives no feedback to this allocation. This argument
uses the law's exact comparison, with no ties. The replay checks
the observed decisions and the reversed first allocations.

Given independent symmetric opening contrasts, their relative
signs and absolute sizes leave one fair sign on the marked
set. The two assignments above have the same calibration
information, including the stop condition. This justifies
keeping histories that reach 31. Only one assignment supplies
readings. A reversed assignment is a prediction.

At label one every changed link has both ends within radius
two of the source. At label $t$ a changed incoming link can
have an end at most $t-1$ steps farther out. After the first
update its nearer end is at most $t-2$ steps farther out.
The receiving corners lie at radius ten or more. Hence no
loop mean there can change before label nine and no internal
electric opening mean before ten. These are lower bounds.
The reader checks the corresponding zero differences.

## 2a · Observer measurements and effective quantum fields

### A clock with the last gain hidden

Write $u$ for the predicted four real loop components at label
three. At four, let $(a,b)$ be the two complex traces predicted
with zero third gain. The actual extra generator is the gain
times $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. It commutes
with every block of the update. A reverse traversal conjugates
the extra phase. Thus the later means lie among

$$
 (a e^{ik/9}, b e^{-ik/6}),\qquad -d\le k\le d,
$$

where $k$ is the signed sum of the last gains and $d$ is the
corner degree. Allowing every integer independently at each
corner enlarges the possible set.

The [reader](clock.py) subtracts $u$ at each corner and
searches the convex hull of these differences for a point
near zero. It takes 48 Frank-Wolfe steps, normalizes the
result and weights each direction by its positive minimum
projection. The guarantee uses only the final weights $w_c$.
Recompute the margin directly over the vertices $v_{ck}$,

$$
 g=\sum_c\min_k w_c\cdot(v_{ck}-u_c).
$$

For $g>0$ choose four when $w\cdot(y-u)>g/2$. The projection
mean at three is zero. At four it is at least $g$. With
independent Gaussian component errors of variance three,
the error probability at either mark is at most

$$
 \Phi\left(-g/(2\sqrt{3}\,\|w\|)\right).
$$

This nominal bound requires calibrated gain and noise,
a known start and the stated choice of two marks. It needs
no optimality of the search. An alternative picks the nearer
mean with zero third gain. Its empirical score tests how much
the margin costs.

### A signal with the receiving label hidden

The [reader](signal.py) takes the two possible initial fields,
appointment order and gains through 20 across the sphere.
The closing loads at 20 follow from the opening loads and
those gains. Each subsequent fair comparison would give
each home half the pair total in expectation. Iterating
pair averages gives the mean gains for continued updates
without conditioning on survival. Putting those gains into
the nonlinear field gives an approximation. Neither an exact
conditional mean nor Gaussian posterior odds follow for
these later readings.

At one unknown mark the target supplies 64 loop components
and the means of 35 pairs of opening offers. No closing
reading enters.

### What do the scores test?

Use the [fixed weights](PLAN.md) even when the extrapolation
is poor. If the panel carries no information about the fair
sign given the calibration, twice the weight assigned to
the true sign has expectation one. If the panel distribution
is the same for every candidate label given the calibration,
four times the weight assigned to the true label has
expectation one on averaging over the four queries. Neither
null requires the forecast probabilities to be accurate.

Average each factor over the four queries of a booking
before taking its log. Under independent bookings the
product has expectation one under its respective null.
Markov's inequality bounds the chance of a log sum reaching
$\log(600)$ by $1/600$. The crossed forecasts are diagnostics.
They share inputs.

## 2b · Emergent consensus universe

### How well could each receiver read the sign through mark 20?

Under the declared instrument each pair of opening offers has
an average with error variance three. This error is independent
of the contrast that decides the transfer. The independent
loop errors have the same variance. Conditioning on the gains
and on reaching mark 31 therefore leaves these errors unchanged.
For each sign the target panels through 20 have a joint Gaussian
distribution with covariance $3I$. Write $\Delta$ for the
difference between the two predicted means. With equal sign
probabilities the best reader projects the record onto $\Delta$
and chooses the nearer mean. Its success probability is
$\Phi(\|\Delta\|/\sqrt{12})$. This ceiling applies only to
those instruments given the specified calibration.

Condition on the calibration in each eligible booking.
Later sign accuracy averaged within a booking lies in $[0,1]$.
Hoeffding's inequality gives the lower advantage reported
in the plan for the mean conditional accuracy less the mean
early ceiling. The six tests together spend at most 0.01 by
a union bound. This allowance covers the replication alone.

### What can the receivers agree on?

The observers can match their reports by origin and label
after delivery. Agreement at those events does not identify
a physical interval. The clock test separates the inputs
while the signal test shares early calibration. Neither
shows that both observers could have assembled these inputs
in time to send a reply. A surface field explains the
readings. Testing depth needs another prediction that this
field would miss on the same instruments.
