# How long can the charge hide?

[Experiment and registrations](README.md) · [Joint tests](test_release.py) · [Law](../../../SPEC.md#release-and-detection)

**2b · Free propagation reaches every detector.** Pick any station
on the path or branch. Choose uniformly among any nine consecutive
list boundaries of the continuing free release. At this random stop
the negative reading there has probability above **1/900**.
This holds for any normalized state in each admitted sector, including
an unknown phase, entanglement with a reference or a mixture. The
stops refer to identically prepared copies. A record made at every stop
is a different instrument.

## An elementary bound on the five-station path

Pick any of the five and any 25 consecutive matched stops.
At some stop its negative reading has probability at least 1/7381.

The guard and primary calculation give one negative among singles.
The release exchanges whole charges and changes only the corresponding
link. Conditional charge questions also preserve this inventory.
The argument establishes persistence of this distinction during
activation with fixed exterior. It assumes neither a label following
a worldline nor an indefinitely active primary process.

Cut a link of either tree. Its smaller side has at most two sites,
so a change of the enclosed charge changes the link by at most eight
thirds. The registered opening magnitude is at most three. Use the
looser bound 12. For a negative beside a different single, the charge
difference j has magnitude three or four. Write

    g = π/4,    δ = ((E+j)²−E²)/216,    w² = g²+δ².

The [one-contact rule](../../../SPEC.md#release-and-detection)
gives hop amplitude of magnitude g sin(w)/w. Here |δ| ≤ 112/216.
Using 0.785 < g < 0.786 and sin(w)/w ≥ 1−w²/6 gives a magnitude
above 2/3. Since sin(w)/w decreases up to π, the hop probability
is at most 1/2. Every hop therefore has probability at least 4/9
given a sharp starting site, and staying has probability at least
1/2. For a superposition with negative at that site, distinct words
hop to distinct words. Disjoint gates act unitarily on the spectators.
These singular value bounds survive arbitrary unresolved colours.

Let xᵢ be the norm of the component with the negative at i. At a visit
of i and j, only the components at i and j contribute to the output
at i. The reverse triangle inequality gives

    (2/3) xⱼ(before) ≤ xᵢ(after) + xᵢ(before).

The inverse visit gives the same bound on xⱼ(after). Between visits
to j its norm stays fixed. On the path j has at most two neighbours,
each visited once per list. At any cut, either the preceding or the
following visit to j is with i. Thus xⱼ is at most three times the
largest xᵢ within three counts. Iterate toward a chosen target from
the middle cut of the 25. For distance d in contacts the factor is
at most 3ᵈ, and the window extends by at most 3d ≤ 12. Square and sum
over stations. The worst sum of factors is at an endpoint,

    1 + 9 + 81 + 729 + 6561 = 7381.

The squared norms sum to one. This proves the claim. The centre of
the branch has three neighbours and this last argument does not cover it.

## A bound for both instruments and every viewing direction

The [integer check](visibility.py) works on all seven sharp sectors.
Let F advance one list, and Pᵢ select negative at i. For unit input v
at the first boundary, the sum of the nine probabilities is the
quadratic form of

    Gᵢ = sum from j = 0 to 8 of (Fʲ)* Pᵢ Fʲ.

Here * denotes conjugate transpose. The check proves Gᵢ exceeds
0.01 times the identity. It suffices to do this once. The unknown
number of prior lists changes only v. Tensoring with an untouched
reference preserves the inequality.

1. Use Q = 2²⁵. Complex ball arithmetic bounds every real and imaginary
   component of the one-list operator within 1/Q of the stored integer
   divided by Q. For n ≤ 180 words, the error in operator norm is at
   most 2n/Q by the sum of squared entries.
2. Multiply by that matrix eight times from the identity. Round each
   product to the nearest grid component. This costs at most n/Q per
   product. Since F is unitary the errors satisfy
   e₀ = 0 and eⱼ₊₁ ≤ eⱼ + (2n/Q)(1+eⱼ) + n/Q. Hence each eⱼ < 0.00013.
   The resulting Gram matrix differs from Gᵢ by less than
   9 × 2.00013 × 0.00013 < 0.00235 in operator norm.
3. For this grid Gram matrix, subtract 14/1024 times the identity.
   A numerical Cholesky factor proposes a square. Check its rounded
   product with its adjoint in integer arithmetic. The maximum absolute
   row sum of the Hermitian remainder is below 1/1024. This proves
   the original lower bound since 13/1024 − 0.00235 > 0.01.
   The complex products have at most 270 summands with real and
   imaginary integer components bounded by 3Q. Thus each component
   fits in a signed 64-bit integer. Residual sums use unbounded integers.

The random-stop **free** distribution therefore has full spatial
covariance in every admitted view. Along any direction, sum the
squared deviations of the five projected positions from the actual
mean. Weighting them by their probabilities gives at least 1/900
times the unweighted sum. Replacing the mean by the unweighted mean
can only decrease that lower bound. By the [survey](SURVEY.md) this
last sum is positive for every nonzero direction. This includes the
branch, where we may discard the sixth nonnegative contribution.
It establishes a spread of readings without a steering operation.

## What repeated questions can establish on one specimen

**Only ask at the target.** On either tree, test a single target at
nine consecutive list boundaries, retaining every failure. Expand the free vector
at any stop as the component with no earlier hit plus the freely
continued components removed at earlier first hits. Project at the
target. By the triangle inequality the free norm there is bounded
by the sum of the square roots of first-hit probabilities through that
stop, including the present first hit. By Cauchy–Schwarz its square
is at most nine times the cumulative hit probability. At one boundary
the free probability exceeds 1/900. Hence each block succeeds with
probability at least 1/8100, even conditional
on earlier misses. After any hit the next station may be chosen
afresh. This gives repeated returns with probability one given
indefinite activation and these questions.

**Ask all stations.** On either tree, start with the recorded site.
Any prescribed walk of r links can be followed by waiting for the
next desired comparison and then moving. Each step needs at most
three counts. The conditional chance is at least (4/9)^(3r).
From anywhere, reach 790 and then cross to observer 0 in at most
eight steps. After b blocks of 24 counts the probability of missing
that traversal in every block is at most (1−(4/9)^24)^b. This loose
bound requires no independence between blocks. It concerns a monitored
instrument and gives no long lifetime in proper time.

## 2a · Direct checks of the passage and its disturbance

* From 790 the first possible succession of hits at 796,785,1106,1118
  has counts 3,5,7,8. The joint probability is 0.06230589 for the
  blank links and 0.06159337 for the opening with +3. In the reverse
  preparation the counts are 2,4,5,6 and the probability is 0.06214962.
  At these stops a miss precludes the final hit. The
  [joint calculation](independent.py) keeps just the successive yes
  components without renormalizing. It reproduces the free endpoint
  probability within 6 × 10⁻¹¹ before display rounding. No earlier
  endpoint hits are possible.
* Record the location once at its first uncertain cut and forget the
  answer. At the end of one list the distributions agree with free
  release. After two lists their total variation distance, half the
  sum of absolute differences, exceeds 0.15 on every path preparation
  and 0.12 on the branch. It exceeds 0.03 at four and eight lists.
  For each launch every transposition of detector names changes a
  stopped distribution by more than 0.10 somewhere through count 24.
  Replacing the other singles by neutral singles at fixed starting
  fields changes one by more than 0.40. These tests reject those
  specific replacements. They do not identify a lepton.
* At a site's first possible hit, ask only whether it has the negative.
  When the entrance link next compares, the change from the free
  distribution is confined to its two ends. Indeed the first question
  distinguishes the two sides of the cut. Before the next crossing
  all operations preserve the side. Only this link can recombine the
  alternatives. All 29 site tests change a rate by more than 0.005.
  The sign need not agree. At observer 0 for launches from 790 the
  changes at count 11 are −0.123939 and +0.015648.
* The matched path and branch start at 785 with equal readings on
  their common five stations and internal links. Through count two
  the common probabilities agree. At count three, 787 receives
  0.125075 of the probability, all from 785. The other four answers
  agree. Treating the extra single as a wall would miss that signal.
