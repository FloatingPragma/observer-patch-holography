# What do two observers measure from the same opening?

**Homes 0 and 319 each recover all four hidden words** with
three choices withheld together on each of four settled
Spindle spheres. Each uses its own measurements, the disclosed
settings and a calibrated model of the interaction. They can
do this after delivery. No other home's detector answers enter
either prediction.

**A change of centre predicts part of the response.** Knowing
the bearing helps predict which home has accumulated more
evidence by a given write. Identifying that difference with a
travel time fails a sharper test. In particular, using the first
36 or 44 writes changes the inferred separation from 30.38 to
20.05 periods. Neither is a measured range.

[Source and clocks](two_centres.py) · [Three hidden choices](local_triple.py)
· [All scores](local_triple.json) · [Time shifts](centre_delay.py)
· [Results](common_read.json) · [What both can retain](COMMON_READ.md)
· [Replay](README.md#replay)

## 1 · What is given to each receiver?

Use the four L2 [settlements](manifest.json) of 320 homes.
They stop after 165, 87, 66 and 44 active writes. Both receivers
check the same delivered records. The manifest has SHA-256
~~~text
ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767
~~~
Home 0 reads corners 0, 46 and 43. Home 319 reads 123, 121
and 125. At each write each home has twelve real outcomes from
its three loops. These meters are disjoint. Each component has
independent Gaussian error of variance 3 under the calibrated
[analogue law](../unison_loom/law.py). These are the same
analogue histories as Loom on these bookings.

An opening question addresses a corner and all incident
contacts. Start with the [three slow directions](SPREAD.md)
of the measured contact layout. Take the twelve original
corners and the thirty midpoints of original edges. Exclude
any whose incident loops include a receiver meter. This leaves
11 original bearings and 25 midpoints. No choice changes the
receiver's first loop distribution.

At a contact put $z=(lo-hi)/\sqrt{12}$ on the first write.
For a standard normal contrast the percentile
$u=2\Phi(|z|)-1$ is uniform. Use its first 38 binary digits.
Keep its sign and the lower 37 digits. Conceal the highest bit
of the first contact and reveal only parities with that bit on
the other incident contacts. This leaves two equally likely
choices under the ideal meter model. The two candidates use
the midpoints of the bins. Reversing the hidden bit keeps every
comparison winner. By induction it preserves all transfers,
read triggers and stopping flags under either legal order.
It changes the pulse angles. No alternate settlement counts
as a second observation.

The [reader](two_centres.py) uses only the address layout,
transaction gains and candidate first contrasts to calculate
the two mean reports. It has no seed, sign outcomes or later
electric answers. The measurements it scores are the local
loop outcomes. As a check, a separate calculation uses a
different loop traversal and exponential and the unrounded
actual settings on the recorded branch. The checks use an
absolute tolerance of $2\times10^{-5}$ per component through
write 44. These numerical checks give no bound for arbitrary
run lengths.

## 2a · Hide three choices together

Take the first three mutually orthogonal available midpoint
directions in lexicographic order, 12, 30 and 41. Their
18 contacts are distinct. Withhold all three bits at once.
Each station scores the eight possible words $s$ by
$-\|Y-p_s\|^2/6$, using its own vector $Y$ of 528 measurements
and the conditional forecast $p_s$. A lead is the log
likelihood of the recorded word less the best rival's.

| Settlement | Recorded | 0 predicts | Lead | 319 predicts | Lead |
|---|---|---|---:|---|---:|
| 6093 | 111 | 111 | 17.28 | 111 | 9.79 |
| 7093 | 101 | 101 | 27.77 | 101 | 4.73 |
| 8093 | 011 | 011 | 18.60 | 011 | 19.57 |
| 9093 | 010 | 010 | 22.30 | 010 | 24.54 |

For each station separately the four recorded words rank first
of $8^4$ possible assignments. The assignment test conditions
on the disclosed settings and assumes independence of answers
and remote outcomes under the null. The two ranks share the
same hidden words. Never multiply them. These are retrospective
tests on familiar preparations. They hold the answers out of
the decoder, with no claim of a new independent experiment.

### How much can three equally sensitive meters read?

Require a single linear readout per station producing three
independent unit-noise scalars with means $g s_j$, where the
three signs use values $-1,+1$. All eight words must obey the
same law at both stations. The reading has to cancel the four
products of two or three signs. This is a designed comparison
of gains. Three components here are a requirement of the
reader and give no inference of spatial dimension.

Subtract the average of the eight model forecasts and divide
by $\sqrt3$. Expand the resulting means in the seven nonconstant
products of signs. A coefficient is the average of the eight
vectors multiplied by its product. Project the three individual
sign columns perpendicular to the four mixed columns to get
a matrix $A$. An admissible matrix $P$ must satisfy
$P P^T=I_3$, annihilate the mixed columns and obey $PA=gI_3$.
Thus $g\le\sigma_{\min}(A)$ by applying the contraction $P$
to a weakest unit direction. Use the smaller of the two bounds.

**Attainment.** For $A=U S V^T$ start with $gVS^{-1}U^T$.
Its noise covariance has eigenvalues $(g/S_j)^2$ in the
$V$ basis. Use the positive square root of the missing covariance
on the first three measured components of write 1. They contain
only independent noise after centring for this remote question.
This completes the covariance to the identity while keeping
every signal column unchanged. The [tests](test_local_triple.py)
solve separately for a minimum norm inverse and verify the
means, noise and all eight masks.

| Settlement | Common gain at 33 | At 44 | 0 predicts at 44 | 319 predicts at 44 |
|---|---:|---:|---|---|
| 6093 | 0.285 | 1.287 | 111 | 111 |
| 7093 | 0.130 | 0.770 | 101 | 001 |
| 8093 | 0.238 | 1.237 | 010 | 011 |
| 9093 | 0.507 | 1.244 | 010 | 010 |

Each prefix has its own calibration. By write 11 the common
gain is below $10^{-6}$ on all four. This comparison shows why
recovering a word from full readings does not imply immediate
access to it. The [previous angular reader](SPREAD.md) used
other launches and the shared sky. Its scores cannot serve as
replications of this test.

## 2b · Can a projected displacement predict the other home?

Return to one hidden bit at a time. Each station picks the
right choice on all 36 questions on each sphere by full loop
likelihood. These questions condition on each other's settings
and reuse reports. They do not amount to recovering 36 unknown
bits together.

Use a separate meter for timing. At each write find the unit
direction of the difference $p_1-p_0$ perpendicular to $p_1+p_0$.
When the perpendicular half difference has length below
$10^{-4}$, use a quarter turn in each pair of the normalized
common vector. Project the actual local twelve-vector on this
axis, then orient the answer by the disclosed sign. Call the
result $x$. Each projected reading has noise variance 3. The
sum over time has the correct sign in 285 of 288 cases.
Only the axis and sign are supplied to the projection. The
predicted size of the effect never replaces a measurement.

Sum $x_0-x_{319}$ through write 44 for each direction $n$.
Fit an offset and a vector to these **measured differences**
on the 11 original bearings of 6093 and 7093 by generalized
least squares. Reserve the 25 midpoints on each of 8093 and
9093. This changes both histories and bearings. The fitted
difference in integrated meter units is

$$
-4.55+n\cdot(18.51,-20.30,3.48).
$$

Let $S$ be the held differences with noise covariance $C$.
The score for a prediction $p$ is
$(S-p)^TC^{-1}(S-p)$. Form $C$ by adding coefficients on each
original meter before taking inner products and multiplying
by three. A gain below is the reduction relative to the
constant forecast $q$. Conditional on the training readings,
the standard deviation of the gain is
$2\sqrt{(p-q)^TC^{-1}(p-q)}$.

| Prediction on 50 held questions | Gain over offset | Noise SD |
|---|---:|---:|
| Fitted vector | 47.55 | 12.39 |
| Project along the two receiver directions' difference | 48.70 | 12.67 |
| Difference of arc distances | 47.53 | 12.21 |
| Difference of chord distances | 49.25 | 12.44 |
| Reverse the fitted vector | −123.68 | 12.47 |

For the three constrained directions use a free scale and
offset. A receiver direction is the normalized sum of its
three slow directions. Arc and chord use those unit vectors.
The gain over an offset is useful. The data give very similar
scores on a curved screen and on chords through a ball.

### Is that difference a delay?

Suppose a later trace repeats an earlier trace after $d$
writes with zero response before launch. For an integer delay
the difference of the two sums equals the **last** $d$ terms
of the earlier trace, if $0\le d\le T$. A common constant
ending level $G$ would give $Gd$. Use linear interpolation for
fractional shifts. Try the average of the last eight responses
at both receivers in the training set for $G$. At write 44
this gives 1.382, an offset of −3.29 periods and a vector
of length 20.05. Repeating through 36 gives 0.924, −3.23
and 30.38. The calibration depends strongly on the window.

**Test the proposed shift directly.** Freeze the shifts on the
training data. At each held bearing subtract the earlier trace
interpolated at $t-|d|$ from the later trace at $t$, padding
the beginning with zero. Sum into four blocks of eleven labels.
Combine all coefficients on the original reports before
calculating the covariance. Some early axes repeat. Diagonalize
the covariance and retain directions with noise standard
deviation above 0.01 meter units before scaling to unit noise.
Changing the cutoff to 0.001 or 0.1 leaves the fitted-vector
result unchanged.

For the fitted vector the squared residual is **231.24 on 190
directions**. The nominal upper tail is 0.022. Using one sum
for the full duration gives 64.44 on 50 directions, upper tail
0.082. A further test projects the whitened residual on the
normalized discrepancy predicted by the complete interaction
given the settings. Under exact repetition this projection
would be standard normal. It is **6.11** for the four blocks
and **3.81** for the one sum. Those on arc and chord shifts
are respectively 5.45 and 6.39 for the four blocks. The
calculated discrepancy uses no held loop answers. These
diagnostics test specific predicted shifts, with multiple
exploratory comparisons on previously studied data.

[All alternatives](common_read.json) · [Noise and interpolation checks](test_centre_delay.py)

## What time did the hands measure?

Home 0 and home 319 advance their [own hands](CLOCK.md)
at each local write. The low angle is $\pi/6$, the high
angle is $(3+\sqrt5)\pi/12$. Under the supplied hand reference
the modular increment is $\pi/(6\log3)$. At a crossing we
trace each hand from its own reset to the station recording
its sign. The two hands need no common initial phase. The
travel interpretation assumes equal proper periods and fits
an offset. The calibration of a measured hand to an optical
period remains open.

| Sphere | Signs through 44 from both origins | First read at or after 44 from 0 | From 319 |
|---|---:|---:|---:|
| 6093 | 8 | 127 | 61 |
| 7093 | 16 | 49 | 44 |
| 8093 | 9 | 47 | 55 |
| 9093 | 18 | 68 | 66 |

For the 51 signs through 44 the recorded turns gain only 0.14
natural log units over suppressing the free turns. Include the
next sign covering write 44 once per hand, retaining turns after
44 in both predictions, and the total is about 2.04. The last
two on 9093 are private seal signs. This second result uses
additional observations. On 6093 the long interval ending at
127 gives probabilities differing by up to $2\times10^{-5}$
between two matrix implementations on the original machine.
The late active probabilities are reported to three decimals.

[Intervals and signs](centre_hands.json) · [Crossing checks](test_local_triple.py)

The [clock-independent test](COMMON_READ.md) asks how far
recalibration alone can go and constructs a common reading
when a receiver can discard some information.
