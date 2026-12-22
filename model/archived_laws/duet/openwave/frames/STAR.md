# Six ranges from the phase of a travelling sign?

**The phase measures a local tick even when the partner waits.** For
six paths without such waits the measured increments give relative
counts 1, 1, 1, 2, 2, 2. The same six proportions come from retraced
trips with the launch and the return at one home. No single smooth
spatial metric can take all six numbers exactly as shortest distances
in the same units. The counts do give lengths along the selected routes.

[Executable](star.py) · [Detector results](star.json) ·
[Six phase analyses](../five_receivers/README.md) · [Duet](../../SPEC.md)

## 2a · Calibrate one tick without travel

Home 0 has three neighbours 1, 4 and 6. For each trial put one sign
$s$ at the start of the specified path and the three opposite signs
at 5, 7 and 15. Use both a double ($s=+1$) and a vacancy ($s=-1$).
All other loads are single. Start every reserve at 8.5 and every
edge blank. All hands start on the upper ray 4 except the traveller.
Use the 24 inputs $(e_a+i^k e_b)/\sqrt2$ there, with $a=0,1,2$,
$b=3,4$ and $k=0,1,2,3$. These launch conventions are supplied.

Follow the same sign. Require both ready at each listed move, the
moving setting and work answer 3 and phase tag 4 on the new single.
The current holder counts a tick on every ready reply, including
the departure. The new holder starts counting on its next question.
After the last move add either no question, a question **R** where
the holder answers ready and the external partner waits, or a question
**W** where both wait. Use the final cancellation setting in either case.
End the travel count here, before any analysis questions.

| Last holder | Partner for − | Partner for + | External partner and phase reader |
|---|---:|---:|---:|
| 1 | 0 | 2 | 5 |
| 4 | 0 | 3 | 7 |
| 6 | 0 | 16 | 15 |

For each row of the detector table use either no hold, or holds in
the order `--`, `-+-`, `-++`, `++-`, `+++`. On a hold both agree and
the sign stays. Finish with a strict cancellation on the external
contact using setting 0 for a double or 1 for a vacancy. The reader
records its phase on this shared event. Sum the work answers and
the other phase. The reader's cancellation is its first question
without an extra question and its second with one.

All comparisons are positive branches of the free lottery. Require
the stated sequence of each participant's own questions through
its last listed event. Consecutive events share a participant. The
[offer probability](../impulse/WORD.md) sums over proposals missing
every participant with pending questions. Misses contribute zero.
The calculation uses joint probabilities per opening, with a separate
sequential replay of one input and analysis per signed path through
settlement and journal delivery. Its shortest and longest trials
are selected histories. There is no sampling claim. For example,
even the most likely complete match for 1→0→4→0→1 with no extra wait
is below $4\times10^{-10}$ per opening across these settings.

For each analysis and input pair subtract the probability of tag 3
from that of tag 0. Call the result at launch quarter $k$ by $f_k$.
Take $(f_0-f_2+i(f_1-f_3))/2$ for the corresponding entry of the
six by six complex table. For each sign subtract the determinant
angle of the same detector with local launch and no extra question.
**Add** the two residual angles modulo $2\pi$ and call this $\Phi$.
The prescribed local calibration at 1 is an R question without a
move. It gives $u=1.46352549156$ radians.

## 1 · A held prediction

The [determinant calculation](../five_receivers/README.md#what-the-determinant-reads)
on a resolved branch with $n$ traveller ticks, $M$ moves, $H$ holds
and total crossing debit $C$ gives

$$
\theta_s=\beta(6\gamma-4)n+
 5s\big(\pi(H-M)+M-C\big)/6\pmod{2\pi}.
$$

The same proof applies here. The input and output bases and their
order are unchanged. Each ready filter contributes the clock term.
Wait factors are positive. The detector holds and final cancellation
belong to the local reference. Their price changes and the probability
of offering the requested contacts scale rows by positive numbers.
Reversing every sign leaves the crossing debits fixed. Thus the two
terms odd in $s$ cancel. The no-move calibration predicts $\Phi=un$
on each remaining path. The law also gives $u=2\beta(6\gamma-4)$.

| Path or family | Measured $\Phi$ in radians | Decoded ticks |
|---|---:|---:|
| 0 to each neighbour | 1.463525 | 1 |
| 1→0→4, 4→0→6, 6→0→1 | 2.927051 | 2 |
| Each neighbour to 0 and back | 2.927051 | 2 |
| Each two-step path above and back | −.429083 | 4 |
| 0→1, then R | 2.927051 | 2 |
| 0→1, then W | 1.463525 | 1 |
| 1→0→4→0→1, then R | 1.034442 | 5 |
| 1→0→4→0→1, then W | −.429083 | 4 |

For example on 0→1, with $s=+1$, input $(e_0+e_3)/\sqrt2$ and
no analysis holds, the joint probabilities of tags 0 and 3 at 5
are .0000773145 and .0001910530. The [receipt](star.json) keeps
these two readings per table, the free match ranges and the separate
angles. The code recomputes all input probabilities. The least
singular value after normalizing the rows exceeds .008 in the tests.
The angular residual is below $2\times10^{-11}$ radians in numerical
replay. For the supplied range 0 through 5, total angular error
below .21454 radian permits unique nearest decoding. This bound
includes the effect of error in the calibration. No comparable
precision for sampled rare events is assumed.

Counting moves explains the baseline. It fails on R. Counting
questions fails on W. A material clock advancing on ready at the
current holder predicts both. A one-way comparison uses matching
launch conventions at separate homes. Each retraced case uses the
same initial and final home, cancels any fixed local phase origin,
refunds all work and gives the same six proportions after halving.

## 2b · A test with no fitted angles

Suppose all four addresses correspond to fixed landmarks in one
regular static region. Suppose half the retraced count, with one
common conversion and no additional delay, is a shortest distance
in a smooth Riemannian metric. This can be an optical metric if the
conversion is from a common time standard. The assumption concerns
minimizing paths between the landmarks. The selected transfers use
the fewest moves for these contacts because no two neighbours of
0 are directly linked. No claim of earliest physical arrival follows.

Write $R_i$ for the distance of each neighbour from 0 and $D_{ij}$
for their pair distances. Up to one common factor the experiment
gives $R_i=1$, $D_{ij}=2$. Choose any three minimizing radial
geodesics to the neighbours. Every pair joined at 0 must minimize
because $D_{ij}=R_i+R_j$. A corner at an interior smooth point
can be shortened. Thus each pair of outward tangents must be
opposite. Three unit vectors cannot be pairwise opposite.

**Finite flat tolerance.** In Euclidean space at any dimension, for
position vectors $x_i$ based at 0,

$$
\sum_{i<j}D_{ij}^2=3\sum_i R_i^2-\left|\sum_i x_i\right|^2 .
$$

Relative errors at most $\epsilon$ on all six values require
$12(1-\epsilon)^2\le9(1+\epsilon)^2$. The minimum error is
$(2-\sqrt3)/(2+\sqrt3)=.07179677\ldots$. Three equal radii
$1+\epsilon$ with angular spacing $120^\circ$ attain equality.
This numerical bound uses flatness. For example in curvature
$-k^2$ three unit radii at those angles give pair distance
$2\,\mathrm{asinh}((\sqrt3/2)\sinh k)/k$ by the hyperbolic cosine
rule. It approaches 2 as $k$ increases. Unrestricted curvature
has no such positive uniform error floor.

An indirect path through 0 in an ordinary space, a delay at a
handoff, a change of calibration or a graph with branches can still
give these records. The [paper's clocks and echoes](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1873)
require the centre's own emission and reception times with turnaround
delay removed. The [finite propagation bound](../../../../../Lean/Geometry/SourceNetCausalCone.lean#L117)
requires a step length bound in a given metric. The
[clock comparison](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean#L10)
separates index accrual and proper length. This experiment supplies
a material count along paid routes. Proper time, independent
signal ranging and a common limiting speed remain open. The
comparison leaves OW-03 Partial and OW-21, OW-27 and OW-30 Open.
It gives no independent wavelength or inertial mass.

Run from the repository root with the Duet dependencies installed.

~~~sh
python -B -m model.candidate_laws.duet.openwave.frames.star
~~~
