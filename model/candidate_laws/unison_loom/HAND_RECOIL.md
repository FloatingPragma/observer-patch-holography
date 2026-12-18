# Does the moving hand supply an extra electric impulse?

**2a · A bound on a specified source.** The handed signs
[respond to the central turn](HAND_SOURCE.md). In the
reverse direction, consider an uncompensated impulse from
transport of the two code blocks. Across the four L2
settlements the allowed magnitude is below **0.090**
ordinary load units under the assumptions below. Even
the two receivers' own electric meters exclude an impulse
of \(5/6\). The data allow zero. The actual Loom update
has no such additional current.

[Calculation](hand_impulse.py) · [Enumeration and checks](test_hand_impulse.py)
· [Algebra](HandSource.lean) · [Contact balance](BALANCE.md)
· [Possible compensation](HAND_SOURCE.md#can-a-return-path-keep-all-the-charge-cuts-fixed)

## 1 · What is being tested?

A vacancy or double crosses a link in exchange for a single.
The [two hands](QUANTUM_CHECK.md) cross in opposite
directions. Call the block with three components 1 and
the block with two components 0. Every reset gives equal
weights to the blocks. The pulses, link transport and
hand phase preserve them. Compare the following marginal
law for the measured electric reports.

* Give each incoming hand a fair block bit on its first
  crossing of the write. Keep that bit through every
  further crossing in the write. The bits of distinct
  hands are independent. At the end of the write all
  crossed hands are tested and reset. Ignore sign values.
* On an exchange from lower to higher and back let the
  respective bits be x and y. Add \(\lambda(x-y)\) to the
  ordinary lower gain on this edge. Keep the ordinary
  transactions and their probabilities. At a strict loss
  there is no hand exchange and no extra impulse.
* Start with zero electric divergence. Thereafter let
  all other forces have zero divergence. Allow any changes
  of circulation. Keep the same independent additive
  errors on the electric reports and the same common
  mean at the two ends of a seam. No later compensation
  may undo a charge change at a home.

The bit representation specifies a distribution after
summing out the sign outcomes. It is also the diagonal
calculation for independent reset hands with a meter
controlled by the blocks, provided the current adds as
stated. Orthogonal block labels travel by a permutation.
On summing both signs and tracing out the measured hands
before reset the distinct terminal block strings have no
cross term. This argument requires the block-preserving
transport and the specified measurement errors. Reading
the bits as additional sharp facts alongside the published
interference signs would need another instrument.

**Why this impulse?** As a comparison, let the link act
by multiplication on a compact link wavefunction. Let its
central momentum be \(-i\kappa\partial_\theta\) along
\(U\exp(\theta Y)\), with \(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\).
The reported component e is six times this momentum under
the [action normalization](ACTION.md). Differentiating
the forward U adds the weight \(1/3\) or \(-1/2\) in
units of \(\kappa\). Differentiating the inverse subtracts
the returning hand's weight. The change in e is then
\(5\kappa(x-y)\). A scalar phase common to the blocks adds
no such difference. This calculation assumes a bare
multiplication gate on that same electric register.

There is a further restriction **if** the ordinary unit
source is also a single-valued multiplier
\(\exp(i\arg\det U_3/(6\kappa))\) on the code group.
The path \(\mathrm{diag}(e^{it},1,1,e^{-it},1)\) closes
after one winding of the triplet determinant. Thus
\(n=1/(6\kappa)\) must be a positive integer for positive
action. Conversely the character \((\det U_3)^n\) gives
the required derivative and is single-valued. This sets
\(|\lambda|=5/(6n)\) in that comparison. Loom's conditional
classical action needs only local lifts. Neither a compact
quantization, the independent pointer law for that
quantization, nor a value of \(\kappa\) is inferred here.
This test uses no quiet vacuum or canonical angle variance.

## Which records carry the impulse?

Use the [same preparations, deliveries and manifest](HAND_SOURCE.md#which-readings-enter)
through each actual stop. Label a home i at the start of
its write by its own hand. Let \(P_t(i)\) be the origin
of the hand at i after that write. Reconstruct the
permutation from the two copies of every swap. The sum
of extra outward impulses at i is
\[
  \lambda\bigl(z_i-z_{P_t(i)}\bigr).
\]
Each exchange adds outgoing minus incoming. Intermediate
hands telescope, even if a hand returns. The test allows
zero net change when the same hand returns. With a
different hand the increment in units of \(\lambda\)
is −1, 0, 1 with probabilities 1/4, 1/2, 1/4.
All moved hands reset before another write, so those
increments at one home are independent in time.

For an exact equality of the measurement laws even one
replacement suffices. At the first replacement the extra
variance is \(\lambda^2/2\) on the outward sum, above
the stipulated meter variance. The native law has only
the meter variance conditional on the transactions.
Equality requires \(\lambda=0\). Finite readings give
a weaker statistical bound.

Form the outward sum of the three closing reports at i
and subtract its load change since preparation. Take the
same residual using the following opening averages when
present. Both measure the cumulative extra charge. At
the last close only the closing meter is available.
Use their average at variance \(9/2\), or either one at
variance 9. These variances follow from three distinct
seams at variance three each. The opening mean errors are
independent of the contrasts selecting all transactions.
This also makes conditioning on settlement valid in the
specified comparison. No later field replay is needed.

Within each settlement exclude pairs sharing any seam
or with one ever ending a write holding the other's hand.
These conditions remove shared errors and shared bits.
Indeed the donors in each write are a permutation.
Order homes by the sum over writes of cumulative replacement
count times meter precision, decreasing, breaking ties by
address. Take a home with positive score unless a previously
chosen one excludes it. This uses only the appointment,
load and availability records. In a separate check keep
just the two receiving addresses per sphere after checking
the same exclusions.

## Likelihood over complete histories

At one home group the reports from each replacement up
to the next. Before the first replacement the two laws
agree. Sum the precisions W and precision-weighted reports R
of each group. Start the hidden integer at zero. At each
replacement convolve its weights with \((1,2,1)/4\).
Multiply the weight of integer k by
\[
  \exp(\lambda kR-\lambda^2 k^2 W/2).
\]
This is the conditional Gaussian likelihood relative to
zero. Sum all terminal weights and multiply across
the selected homes and independent preparations.
A sign reversal of all bits leaves the law unchanged.
The following log gains in nats favour zero over the
indicated trial. The first column counts home histories.

| Comparison | Homes | Replacements | Gain at 5/6 | Upper bound on absolute impulse |
|---|---:|---:|---:|---:|
| L2, both meters | 368 | 2,836 | 540.74 | 0.090 |
| Without 6093 | 279 | 1,989 | 344.20 | 0.117 |
| Closing only | 367 | 2,833 | 378.96 | 0.111 |
| Next opening only | 369 | 2,823 | 374.16 | 0.134 |
| L2, receivers only | 8 | 68 | 12.44 | 0.507 |
| L1, both meters | 94 | 332 | 23.43 | 0.466 |

In the compact comparison the L2 bound excludes n from
1 through 9. The next two scores at the boundary, n = 9
and 10, are 8.00 and 5.24 against a threshold of 6.908.
The shorter panel excludes 1 through 7. These are parts
of the same [continuous comparisons](HAND_SOURCE.md#continuous-bounds).
Large n remains possible at this resolution.

**Covering every impulse.** For a fixed path through
groups j, the second derivative of the log likelihood is
\(-\sum_j W_j k_j^2\), bounded below using \(|k_j|\le j\)
with j starting at one for each home. On a bin of width
s the log likelihood is at most its chord plus
\(s^2\sum_j W_j j^2/8\). Exponentiate, sum over paths
and apply Hölder's inequality to the geometric interpolation
of the endpoint likelihoods. The same chord bound holds
for the mixture. Bisect undecided bins on [0, 2] eleven
times. For the tail maximize each Gaussian ratio separately
over \([2,\infty)\) before adding paths. Use a numerical
allowance of \(10^{-6}\) nats. The [checks](test_hand_impulse.py)
compare the recursion with every assignment on short
histories and check cuts in the opposite contact order.

**2b · Scope.** A field can influence a hand even when the
records exclude a particular reverse impulse. Changing
the measurement noise, adding compensating currents,
retaining correlated block labels or changing the charge
ledger can evade the comparison. Neither direction alone
establishes free propagation, a proper clock, rest mass
or electron identity. Unison Loom is a candidate. The
final law remains open.

~~~sh
python -B -m model.candidate_laws.unison_loom.hand_impulse
python -B -m pytest -q model/candidate_laws/unison_loom/test_hand_impulse.py
~~~
