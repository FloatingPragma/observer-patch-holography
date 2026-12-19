# What the paired readings test

Each of the receivers 0 and 319 gets a copy of the same
field readings. The receivers compare them. Each observation
enters the calculation once. [Spindle](../README.md) and
[Loom](../../unison_loom/README.md) have identical transfer
and field records at matched settings. They differ in the
hand. A second law or a second copy gives no extra trial.
The final law remains open.

## 1 · How can the field change at fixed transfer?

A first opening has two readings with a common mean. The
difference chooses a winner. For entering loads with sum $s$,
the lower address takes $\lfloor s/2\rfloor$ plus the product
of the winner bit and $s\bmod 2$. At an even sum the two
winners give identical loads. This holds in either allowed
appointment order. Induction over the appointments permits
every selected exchange at once. The inputs to the next
appointment and its selection remain the same. Later
comparisons add the same local field to both ends, so their
differences stay fixed as well. Consent depends on the loads.
The [run check](study.py) compares both complete histories,
including all later comparison signs.

The links do depend on the first opening differences. A
changed link can affect its incident rings. The next update
uses their derivatives on their contacts. Each such contact
can affect its other ring. Thus for cut $r$, the close at
report $r$ and the loop at report $r+1$ can change out to
distance $r$ on their respective charts. The first possible
response can vanish. [Two constructions](forecast.py) check
the support from incidence and from the lists of rings.

### What can the first report predict?

The two forecasts have the same supplied chart and first
words. They differ only in the common orientation of the
selected opening differences. Give the reader all magnitudes,
relative signs within the group and the other opening
differences. It gets neither future contrasts nor future
words. For a fair comparison at either parity the expected
outgoing load at either end is $s/2$. Iterating these linear
averages gives the mean transfers in a continuation without
stopping. Feed them into the nonlinear link update. This is
a forecast. Stopping can select the available prefix, and
taking the mean before a nonlinear operation can change
the answer.

The first update uses the recorded first transfers. It gives
the conditional means of the first close and the second loop.
For the following update, replacing a transfer by another
value changes the field by a multiple of the central generator
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. This commutes
with every link and gradient block. Its exponential contributes
a scalar phase on each block. Hence both trace magnitudes on
report three agree exactly between forecasts using any second
transfers, for each fixed opening. The phase can differ. The
claim concerns the two components of a mean trace. The
magnitude of an individual noisy reading is a different
statistic.

## 2a · What does one preparation tell a receiver?

The [first comparison](shape.py) uses the ordinary settlement
alone. Score both possible orientations by squared error
against later readings. The electric score averages the close
and the following pair's mean. A tie chooses negative. Under
the independent symmetric draw model, simultaneous exchange
preserves the distribution and swaps the orientations. It
preserves the supplied settings, including the relative signs,
length and first words. Under an unchanged conditional answer
law the decision is therefore fair. The early control tests
that symmetry on detectors outside the first response.

### Why use another preparation?

The two launches supply a change, with fresh detector errors
on the second. Subtract the negatives from the positives.
Use only closes for the electric difference. Conditional on
openings and transfers, each of the four loop components or
one close has independent Gaussian error of variance three.
The difference has variance six. This uses the
[specified meter](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js).
The statistical statements assume the ideal draw law with
independent bookings. The finite generator and floating point
checks provide reproducible samples.

A common background can vary arbitrarily with report and
detector. It cancels between launches. Remove each remaining
detector's mean over the available reports. If every detector
uses one temporal profile with its own signed amplitude and
offset, the resulting conditional mean matrix has rank at
most one. Even allowing one different profile per orientation
gives rank at most two. The profiles may change between starts.

### Why is the sign fair under lower rank?

Use $k$ orthonormal contrasts of reports and $k$ orthonormal
combinations of detectors, chosen without either set of
meter answers. In the [comparison across distances](shape.py)
one combination comes from each disjoint band. Pick the
strongest direction of the forecast remaining after projecting
out the constant and the previous time directions. In the
[comparison within one distance](distance.py), take both sets
of directions from the singular value decomposition of the
centred forecast for that distance alone.

The square projection has independent Gaussian errors of the
same variance. If its mean has rank below $k$, choose a unit
left null vector $u$. Reflection by $I-2uu^T$ fixes the mean
and preserves the error law. It reverses the determinant. The
continuous error law gives zero probability of a singular
sample, so agreement with a fixed predicted sign has
probability one half. Missing designs count as failures.
The [Lean checks](Profiles.lean) cover the appointment
identities, one profile, the two-dimensional reflection
and the count inequality.

### How many starts need the extra direction?

If at most $b$ of $n$ starts escape the restriction, $w$
successes require at least $w-b$ successes from $n-b$ fair
or less favourable trials. Give the unrestricted starts every
success. Invert this binomial upper tail, taking the first
$b$ that survives the allocated risk. The same argument
applies to the orientation tests under unchanged readings.
These are bounds on the tested starts. They do not identify
which starts carry the response.

The within-distance check also bounds signal size. Let $a_i$
be the Frobenius distance from the centred mean of start $i$
to the nearest mean of rank below $k$. A decision with chance
one half at that nearest mean has probability at most
$\Phi(a_i/\sqrt{6})$ at the actual mean. Indeed the largest
increase uses the half-space facing the shift. Across its
boundary the likelihood ratio crosses a constant. Exchanging
any portion of equal reference probability for points
outside can only reduce the shifted probability. The normal
projection along the shift gives the stated value.

Concavity of $\Phi$ on the positive half-line gives
$\bar p\le\Phi(\bar a/\sqrt6)$. Independence and the
arithmetic-geometric mean inequality bound the generating
function of successes at $t>0$ by
$(1-\bar p+\bar p e^t)^n$. For observed fraction $f>\bar p$,
minimizing after multiplication by $e^{-ntf}$ gives
$\exp[-nD(f\Vert\bar p)]$, with the binary relative entropy
$D$. Invert for a lower bound on $\bar p$ and use the inverse
normal function, flooring the distance at zero. This bounds
the average norm across bookings, in the supplied meter units.

## 2b · What can mark a shared event?

For one instrument, distance and cut, stack the paired
differences $Z$ across starts. Let $a$ be the first-report
forecast of their change and $b$ the forecast with all
transfers disclosed. The [timing comparison](timing.py)
reads $a^T Z/\|a\|$. Its standard error is $\sqrt6$.
Compare the interval with zero and with $a^T b/\|a\|$.
For any test using only those differences at that cut,
the best power against this particular $b$ at one-sided
size $\alpha$ is $\Phi(\|b\|/\sqrt6-z_{1-\alpha})$,
by the same likelihood ratio argument. This bound supplies
the true conditional direction to the test. The actual
projection uses the first report.

The three plans each use risk 0.01, split across the stated
comparisons by the union bound. The risk over all three is
at most 0.03. Correlation between questions is allowed.
Pooling measures sensitivity over preparations. A receiver
on a single sphere has only its own records. An observed
order constrains descriptions of the shared report sequence.
Turning it into a range requires an independent local clock,
an identified return and a tested propagation rule.
