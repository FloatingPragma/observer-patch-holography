# Following a sign through free transfers

The [reunion test](../REUNION.md) compares both local clocks
on the immediate returns in these same two releases.

## Test fixed before drawing the records

At L0 put one double at 0 and singles elsewhere. Use blank edges, $Q=19$
everywhere and the ordinary opening hand at every other home. Give the
double $e_3$ (D) or $e_0$ (T), in the score basis indexed from zero.
A third release starts in D and **changes** the process to reset the carried
hand to $e_0$ immediately after every displacement. It retains the load,
edge and reserve rules. Use NumPy default seeds 21122027 through 21122029
in that order. Use all Duet proposals and no steering.

Start counting **after** the first displacement. Exclude home 0 throughout.
One panel uses even receivers, one odd. Each uses every question at which
one of its homes already holds the double, including every wait. Take the
incoming price $Q$ and ready bit. For a ready answer add $\log(d/t)$ and
for a wait add $\log[(1-d)/(1-t)]$, with $d=\exp[(\gamma-Q)/16]$ and
$t=\exp[(1-Q)/16]$. Each panel freezes its own sum at first crossing of
$\pm\log(1000)$. Predict D above, T below. Close the record once both
have stopped or after 250,000 proposals. Report any undecided panel.
The proposal cap is a computational limit, never a shared time.

Expect D/D, T/T, T/T. Disagreement, indecision or a reversal will be
reported. A charge label alone cannot discriminate these preparations.

## 2a · What the receivers found

Both panels recovered the preparation in each free release. A changed
handoff erased the distinction while the double kept moving. The panels
use disjoint observations. They need no assumption of independence.

| Release | First handoff and local ticks | Moves through both decisions | Homes visited | Even panel, ready / questions | Odd panel, ready / questions |
| --- | --- | ---: | ---: | --- | --- |
| D | 0 at 47 to 6 at 45 | 59 | 18 | 258 / 396, D | 383 / 709, D |
| T | 0 at 16 to 4 at 19 | 89 | 20 | 581 / 1,334, T | 157 / 477, T |
| D with loss | 0 at 36 to 6 at 29 | 49 | 16 | 185 / 416, T | 318 / 704, T |

On D, 7 recorded the odd panel's last answer on tick 438 after 54
moves. Home 16 completed the even panel on tick 476 after 59 moves.
At a handoff the sender answers with the moving hand. The receiver's
answer at that event belongs to its previous hand. Start at its
**next** question. Raw proportions alone neglect changes in reserve.

[Analysis](mobile.py) · [Receipts](mobile.json) · [All three records](mobile.json.gz).
Each compressed row is the proposal kind (load 0, face 1, reserve 2),
address, choice and ready mask in participant order, low bit first,
followed by any work and phase outcomes. The reader reconstructs
prices, clocks and handoffs from the ledger rules. It never reads
a hidden hand vector to classify a release. From the repository root,
run `python -m model.candidate_laws.duet.openwave.row_04.mobile --replay`
to repeat every draw, or omit the flag to check the records and bounds.

## 1 · Why a single sign lasts and travels

Write $s=\sum_i(a_i-1)$ for the opening excess. Consider any allowed
load opening with blank edges, $Q=19$ at each home and arbitrary
individual hands. Continue the [Duet lottery](../../SPEC.md) even when
there are no opposite pairs left.

* An odd exchange holds the deviation or moves it to a neighbouring
  single. A strict repair removes one of each sign. No operation
  creates a pair. Thus $s$ is fixed. This is the counting argument of
  [Proposition “What repair removes and what lasts”](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L562).
  Duet also has refused comparisons and fluctuating prices.
* The [funding proof](../CUT.md#1--why-every-standard-balanced-opening-settles)
  uses $\|a-a_{\rm opening}\|^2\le80$, independent of $s$. Stabilizing
  the faces leaves at least 150 spare units. Moving reserve halves along
  connected paths can fund any next comparison, at most 13.5 extra units
  at each end. These are possible events under the free lottery.
  Bring a closest opposite pair together, repair it and repeat while
  both signs exist. This gives a finite positive path to exactly $|s|$
  deviations, all of one sign.
* For $|s|=1$ the survivor can then reach any home and follow any
  prescribed finite walk of displacements. Stabilize and fund again
  before each move as necessary. At the destination one may also drain
  the holder to the reserve floor by payments without moving it.
  The location is one home on each consistent cut. Its possible
  later locations cover all 20. Uniform occupation does not follow.
* For any fixed target above, the classical ledgers range over a finite
  set. The maximum required path length is finite. Each offer has positive
  weight and each required ready answer has probability at least
  $\exp(-343/16)$ since $Q\le3+320+20$. Sum over the remaining detector
  branches. Hence some $p>0$ bounds the conditional chance of reaching
  the target in each block of that length, uniformly in the entire past.
  Missing it for $k$ blocks has probability at most $(1-p)^k$. Applying
  the same argument after each visit proves recurrence almost surely.
  This proof provides no practical deadline. Observers use their own
  clocks.

For $s=0$ the argument leaves no deviation. A quiet opening of all
singles has no signed arrival at any deadline. For $s=\pm1$ each
home sees arrivals arbitrarily late on its own clock. All local clocks
diverge almost surely by the same positive bound. After any chosen
number of local ticks a sufficiently long finite local question
window therefore separates signed and empty preparations with
arbitrarily small miss probability. Keep the no-arrival answer.
This supplies the [excitation test](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L133).
A [release with competing doubles](SURVIVOR.md) shows why no particular
opening double is guaranteed to survive an encounter.

## 2a · Why the label persists and the test can stop

D and T are the upper two and lower three levels of the hand. All ready
and wait filters, all port turns and both link phases preserve the split.
An odd move transports the hand with the load. The sharp analyser acts
on the *other* hand, received as a single at the departure home. The
executable checks all 600 combinations of directed edge, sign and input
basis vector for a transfer on a fresh edge. The link on an already
used edge is scalar within each block. Holds, face releases and reserve
payments preserve membership too. The argument permits any surrounding
hands and their ordinary responses. It protects neither the ray within
T nor an arbitrary phase between the two blocks.

For D, the conditional ready probability is $d$. For T, after any
earlier history it is some $p\le t<d$. Let $L$ be the exponential of
a panel's running sum. Inclusion depends on the incoming record, before
the answer. Under T the conditional expected multiplier of $L$ is

$$
 p\,d/t + (1-p)(1-d)/(1-t)\le1.
$$

Under D the multiplier of $1/L$ has mean one. Stopping either nonnegative
supermartingale on first exit or after a fixed number of questions
bounds the chance of a **wrong** decision by $1/1000$ per panel, including
at the computational cap. Take the increasing limit for unrestricted
tests. The bound concerns the specified preparations under the model.
It gives no error estimate for arbitrary detector biases or for inferring
a particle species.

Both panels will decide almost surely on continued operation. Under T
the mean multiplier of $\sqrt L$ is at most
$\sqrt{dt}+\sqrt{(1-d)(1-t)}$, and under D the same bound holds for
$1/\sqrt L$. This factor has maximum strictly below one over finitely
many prices. Apply it to the sums continued without stopping. Inside
the two thresholds both roots are at least $1/\sqrt{1000}$, so the
probability of remaining undecided tends to zero with panel questions.
Each panel receives infinitely many. The two conclusions together give
disagreement probability at most 0.002. The same proof works from a
later local cutoff or for a single repeatedly visited receiver. As an
alternative, homes 6 and 7 can each take just their first 384 incoming
carrier questions with $Q=3$ after a chosen local deadline. By recurrence
and the [fixed-price comparison](../SECTORS.md), 362 or more ticks
identifies D with either error below 0.000074.

The [uniform bound](../PHASE_LIMIT.md) also works without a price
cut or a minimum tick probability. Given recurrence, the chance
that a panel remains undecided through 8,110 of its own incoming
ready ticks is below .001. This is an analytic bound on a
continuation, separate from the earlier stopping records.

## 2b · Scope of agreement and OW-04

Match departure and arrival by their shared comparison and both tick
labels. Successive holder questions are ordered along this path.
Reordering unrelated events leaves every panel decision unchanged.
[Journal delivery](../HISTORIES.md) suffices for the 20 homes to agree
on any such finite record. There is no need to identify a universal
last cancellation tick. The [continuity identity](../../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181)
accounts for signed changes. Recurrence and the travelling label need
the additional Duet argument above.

A classical conserved sign carrying a two-valued mark also explains
this comparison. The initial imbalance, hand split and exchange rule
are specified. The altered process tests loss of the mark at a handoff.
It leaves the ledger intact and can change future readiness and therefore
the path. Localization here is in matched contacts. Neither the electron
charge unit nor a physical radius, inertial mass or a coherent wave
follows. See the [balanced control](CONFINED.md), the separate
[phase comparison](../TRANSPORT_CLOCK.md) and the [criterion](DESIGN.md).
