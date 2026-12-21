# Can home 13 detect work from a distant cancellation?

**Yes, through both payments and clock answers.** At its 1024th load
question shared with 14, home 13 has probability **above 0.0041** of
holding both released halves. Its probability of answering ready drops
by **more than 0.0024** relative to a quiet opening. Both bounds include
every source outcome, even if the source has yet to fire.

[Calculation](outgoing.py) · [Receipt](outgoing.json). Run
`python -m model.candidate_laws.duet.openwave.outgoing` from the
repository root. These are predictions of [Duet](../SPEC.md) on L0.
No trajectories were sampled.

## 2a · One local test, two readouts

Start with a vacancy at 0 and a double at 1, all other loads single.
Every home starts at reserve 3 with hand $e_4$. All signed edges
start at zero. Reverse the vacancy and double for a second opening.
In the quiet control start with all singles. Release under the
ordinary proposal lottery. No operation is scheduled afterwards.

Home 13 starts counting **its own** load questions with 14 at opening.
Keep waits. It can sum incoming minus outgoing half-unit receipts on
its own record to learn its surplus $n$. On each probe it can check
this count against the price $3+n/2$. Separately, hide the payment
and price reports and read whether 13 ticks on that question.
The conditional ready probabilities for $n=0,1,2$ are

$$
p r^n=0.976410,\ 0.946369,\ 0.917252,\qquad
p=e^{-(3-\gamma)/16},\quad r=e^{-1/32}.
$$

Home 13 stays in the upper doublet. Quiet turns preserve that block
and a payment leaves the hand at home. The [native check](outgoing.py)
also follows possible payments along 1–2–9–18–13 and then
0–1–2–9–18–13. It verifies all three readings at 13 for both
source signs and both strict settings. The predictions below sum over
the free paths. They require no matching of remote clock origins.

## 1 · Where the work goes

Before cancellation every directed reserve proposal finds an empty
donor. An odd exchange on a new edge would cross the reserve floor.
This also blocks its hold alternative. Thus neither source hand turns
before the first successful 0–1 load comparison. This strict repair
occurs almost surely. It frees two units of load cost, leaves one
unit on the signed edge and gives each participant one spare half.
Every load stays single and every face is stable thereafter. A surplus
detected at 13 must have arrived via payments originating in that
repair. The count does not identify individual halves after a meeting.

Reversing the opening reverses the static edge reading and leaves the
payment and clock laws unchanged. The strict joint minus sign on these
two upper inputs is a global phase. Dropping that sign alone would
change none of these probabilities. In the quiet control no payment
ever occurs and the probability of a tick is $p$.

## 2b · Match the source after reading the receiver

Use the native phase answers at 0 and 1 on the strict event as labels
when comparing records later. The port 1 axis is transverse to the
prepared polarization. The incoming link is zero and the work filters
are scalar on the upper block. Both phase answers equal 4 with
probability $\cos^4(\pi/12)=0.870512702$, independent of the release
delay and setting. In this group every hand remains upper.

| Probe at 13 | No surplus | One half | Both halves | Mean surplus in work units | Probability of a tick |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.999988 | 0.000012 | $1.58\times10^{-9}$ | 0.000006 | 0.976409 |
| 16 | 0.985490 | 0.014416 | 0.000094 | 0.007302 | 0.975971 |
| 64 | 0.916538 | 0.079948 | 0.003514 | 0.043488 | 0.973800 |
| 1024 | 0.904762 | 0.090476 | 0.004762 | 0.050000 | 0.973410 |
| 1024, independent walkers | 0.902500 | 0.095000 | 0.002500 | 0.050000 | 0.973408 |

After strict repair there are 210 unordered placements with repetition.
A directed payment from occupied $i$ to adjacent $j$ has proposal
probability $p^2r^{n_i+n_j}/600$. The reverse rate is identical.
Write $L$ for the weighted Laplacian with these rates multiplied by
600. A 13–14 probe has probability $13/600$ and changes no placement.
Summing until the next probe gives $K=(I+L/13)^{-1}$.

Before release the strict event has hazard $13p^2/600$. The next probe
precedes it with probability $s=1/(1+p^2)$. Otherwise the probe has
distribution $K$ from placement $\{0,1\}$. This extra pending case
keeps **all** probes, including those preceding cancellation.

Uniform unordered placement gives counts $(190,19,1)$ out of 210.
For comparison let each half move independently with its isolated
directed rate $p^2r/600$, keeping the same probes and clock response
to the total. The 400 ordered placements give counts $(361,38,1)$.
The means agree in the limit. The chance of two receipts still present
nearly doubles. The tick probabilities differ by only
$2.09\times10^{-6}$, so counting receipts is the sharper comparison.

### Finite error at probe 1024

The [single-home graph certificate](row_04/persistence.py) gives
Laplacian gap above $3/4$. For two independent unit-rate walks the
gaps add on product eigenvectors, so the smallest positive sum is
still above $3/4$. Project the ordered pair to unordered placements.
Each allowed directed move then has stationary weight times multiplicity
$2/400$, including a departure from a doubly occupied home.

Duet's directed weight is at least $p^2r^2/210$. Its variance for any
function of placement is at most $400/210$ times the independent
variance, by centring at the independent mean. The ratio of the
weighted squared differences to variance therefore gives gap
$>(3/4)p^2r^2/2$ for $L$. Since $p^2r^2>7/8$, both probe kernels
contract off the constant space by at most $q=0.976$. Use the ordered
space for the independent control.

For a reading in $[0,1]$ the deviation from stationarity after $j$
post-release probes is at most $20q^j$ by Euclidean contraction on
at most 400 states. Summing over the pending probes gives at $k=1024$

$$
s^k+20q^k/(1-s/q)<10^{-9},\qquad s<8/15 .
$$

On every other phase branch the surplus is nonnegative and the chance
of ready at 13 never exceeds $p$. Thus even without sharing source
labels the probability of holding both halves exceeds
$0.87(1/210-10^{-9})>0.0041$. The ready deficit exceeds
$0.87(20/210-10^{-9})(p-pr)>0.0024$. The latter uses $p-pr>0.029$.

## Why the same limit holds for every phase outcome

After strict repair, retain only the two source hands and the placement
$x$. All other hands stay upper and can be summed out. Their orientations
have no effect on subsequent payment or readiness probabilities. Let
$G$ be the diagonal hand score and $B=e^{-\beta G}$. The local filters
$M,W$ obey

$$
M B M^\dagger=e^{-\beta Q}I,\qquad
W B W^\dagger=B-e^{-\beta Q}I .
$$

Consequently the same full-rank weight $T=B\otimes B$ at every
placement is stationary for the channel averaging non-probe proposals.
A quiet turn acts on a scalar ready output. A transfer's contribution
to another placement balances the reverse contribution since the two
endpoint prices have fixed sum. Waits and failed proposals keep the
remaining weight. Removing 13–14 probes preserves stationarity because
they act as identity on the retained variables.

Here is why another stationary preparation cannot give different
placement weights. Write $A$ for each branch operator from $x$ to $y$,
including its proposal amplitude, and $C$ for the averaged channel.
For any fixed observable $C^*F=F$, trace preservation gives at $x$

$$
\sum_{A:x\to y}(F_y A-A F_x)^\dagger(F_y A-A F_x)
=(C^*(F^\dagger F))_x-F_x^\dagger F_x .
$$

Summing traces against $T$ gives zero by stationarity. Full rank
forces $F_y A=A F_x$ on each branch. Thus $F_x T$ is a stationary
family. Every stationary family has this form since the channel and
its adjoint have equal fixed-space dimensions and $T$ is invertible.
Every allowed payment has an invertible diagonal ready operator that
commutes with $T$. Hence $\operatorname{tr}(F_y T)=\operatorname{tr}(F_x T)$
along each payment. The placement graph is connected.

Finally the channel to the next probe is
$h[I-(1-h)C]^{-1}$ with $h=13/600$. Its only unit-modulus eigenvalue
is 1 and its powers are bounded as probability-preserving quantum
channels. It converges to the stationary space. Thus every strict
output has the same limiting placement counts. The finite two-sided
error above applies to phase 4 at both ends and the independent
control. The all-output bounds at 1024 are one-sided.

## Scope of the particle comparison

* **OW-08 and OW-29.** The readings distinguish release from simple
  loss. The static edge and reversible reserve payments account for the
  full work budget. There is no identification of conjugate electric
  species or of outgoing radiation. Test transverse polarizations and
  travel times at further calibrated listeners before attributing a
  signal to light or counting two- and three-photon channels.
* **OW-09, OW-24 and OW-25.** A distant clock detects the redistributed
  work independently of the payment counter. These readings leave
  ordinary transfer as a complete explanation. A neutral daughter
  requires an independent charge and lightness comparison. Muon and
  neutron decay tests also need tagged parents and coincident identified
  products on the same energy and charge standards.
