# Can a separate receiver read a travelling clock in the work it collects?

**Yes, on a booked route under Duet Split.** With the port reading
hidden, the payments give a phase step between **.0602 and .0636**
radians per local ready answer. The same comparison predicts which
moves a tighter budget will admit. The prediction from payments is
50.78%. A fresh set of launches gives 51.15%. The experiment uses
a new local payment rule. The final law remains open.

The extra work at one receiver comes out of the carrier's reserve.
A [limit on every change confined to transfer](LIMIT.md) explains
why the new rule still supplies no additional conserved hand energy.

On a [different route](TRANSFER.md) the two ports occur in reverse
order. A reader given neither the phase step nor the damping rate
recovers .06213 radians per local tick from the first route.
The resulting probabilities beat both comparison rules on 1,920
new starts. One predicted rate of .296 is observed at .225.

[Candidate](candidate.py) · [Launches](release.py) · [Tapes](releases.gz)
· [Extra delay](offset.gz) · [Accounts](audit.py) · [Reader](read.py)
· [Prediction](prediction.py) · [Analysis](analysis.py) · [Results](work.json)

## 1 · What is changed?

In [Duet](../../SPEC.md) the cost of a new writing splits equally.
[Source reversal](../../openwave/impulse/README.md) can change
the clock on arrival while barely changing the first direction.
[One further question](../../openwave/impulse/FURTHER.md)
can expose a price threshold. Here we ask whether the carrier's
own phase can influence the split and thus movement at a fresh home.

Use the same L0 sphere, five-level hands, readiness, opposite endpoint
turns, work and phase detectors, and reserve
floor of six **half units**. Change one comparison. When a double
or vacancy meets a single and both answer ready, measure the
outward port difference on the sign's incoming hand after readiness,

$$
J=H_p-H_{\bar p},\qquad
\Pi_{\pm}=(J^2\pm J)/2,\qquad \Pi_0=I-J^2 .
$$

Use the [port matrices](https://github.com/FloatingPragma/observer-patch-holography/blob/19a2353ac22c1925246c571cea4ad69502eebd5a/model/candidate_laws/chime/ports.py) in the score basis.
The lower address uses the registered port and the higher its
opposite, regardless of load sign. On each block the opposite
rays are orthogonal, so $J^3=J$. Use the Born probabilities,
retain the normalized projected hand and record $k=-1,0,1$.
One measurement serves both possible settings.

If a move would change the squared edge reading by $C$, the
traveller with $a$ halves would take $a-C-k$ to its new home.
The single with $b$ would take $b-C+k$ to the old one.
Require **both** branches to be affordable before accepting either.
A hold or refusal pays nothing and retains the measurement. The
usual turns follow acceptance. Both reserves together pay $2C$
halves. The extra reading and signed allocation are design choices.
No physical momentum has been assigned to $k$.

## 2a · What reaches homes 4 and 16?

Use a fresh complete 20-home sphere each time. Start a double at
0, vacancy at 1, singles elsewhere and exchange signs on alternate
launches. Give 0 the ground ray, 4 either the ground or upper
$e_4$ in pairs of launches and all other homes $e_4$. Put 10, 8
and 8 halves at 0, 6 and 15, with the floor elsewhere and blank
edges. Withhold a second panel with just seven at 15.

1. Ask for the move from 0 to 6 through all waits. Home 4 then
   collects from 0 by ordinary reserve offers through the first
   confirmed empty answer. Count the payments $n$. Home 3 makes
   twelve empty offers to 4. Count 4's ready answers.
2. Ask 16 to offer from its empty reserve to 6 until 6 has given
   $D$ ready answers. Keep each tick even if 16 waits. Home 15
   has seen no earlier question. Request the move from 6 to 15
   **once**. Record any wait or refusal. On a move, home 16
   collects from 6 through the first confirmed empty answer.
3. Retrace the successful moves in reverse order, keeping all
   waits. Each reverse crossing refunds one unit. Even a reserve
   at the floor can afford every split. Cancel on 0–1 through
   the first strict answer. Every home is now single and the
   sole writing is stable. Check consent and deliver the tapes
   by five rounds of neighbour union.

There are 1,024 launches at each delay 0, 24, 49, 74 and 99 per
price. Two controls at seven halves use 64 per delay. The control
with the same measurement but zero extra payment moved 242 times
in 320 starts. Native Duet moved 232 times in 320. In both controls
home 4 always received one half and 16 received zero on a move.
The four arms use independent random streams. These are scheduled
comparisons with the actual instruments. No experiment here measures
free flight.

### Why these payments read a phase

The first receipt is $n=1+k$. The carrier at 6 has $10-n$ halves.
The three possible triplet rays after the first measurement are
one-dimensional. The port turn preserves each ray. The waiting
filters on the first attempt preserve the ground input. Thus the
initial receipt probabilities are $.4,.2,.4$ for either load sign.

For a receipt $n$, put $Q=(10-n)/2$, $r_j=\exp[(j-Q)/16]$ for
$j=0,1$. Decompose the incoming ray into its ground component and
excited component. Between ticks each wait multiplies their
unnormalized coherence by $\sqrt{(1-r_0)(1-r_1)}$. Sum over every
possible number of waits before a tick. The two diagonal weights
are unchanged and the coherence gains the factor

$$
A e^{i\omega} =
\frac{\sqrt{r_0r_1}}{1-\sqrt{(1-r_0)(1-r_1)}}e^{i\omega},
\qquad \omega=1/16 .
$$

This delay counts the ticks of 6. The partner's answers sum to
one. The final one-shot question adds one ready phase **only**
in its successful branches. For each of the three output rays of
port 5 let $x,y$ be the overlaps with the two components, weighted
by $\sqrt{r_0},\sqrt{r_1}$ respectively. The full-price probability
for that payment to 16 is

$$
p_k=e^{(\gamma-4)/16}
\left[|x|^2+|y|^2+2 A^D \operatorname{Re}
 (x\bar y e^{i(D+1)\omega})\right].
$$

The residual probability is a wait. The [calculation](prediction.py)
constructs the circular rays from real three-vectors independently
of the executable's five-dimensional projectors. All three payments
are affordable. Summing them removes the phase dependence at fixed
$n$. At seven halves only $k=-1$ fails, the other payments are one
half smaller and peer readiness increases by a factor $e^{1/32}$.

| Answers | Zero paid | One paid | Two paid | Refusal | Wait |
| --- | ---: | ---: | ---: | ---: | ---: |
| Eight halves at 15 | 1,174 | 1,408 | 1,112 | 0 | 1,426 |
| Seven halves at 15 | 1,436 | 1,183 | 0 | 1,170 | 1,331 |

The reader needs only the endpoints, request, ready bits and
outcome. It ignores reserve labels, private hands, the new meter
answer and the order of remote comparisons. It can identify the
first 6–15 question from either participant's tape.

### How well does the clock explain the work?

Use the first panel only. Allow the step to vary over a whole
turn, keeping the filters and detector axes fixed. Compared with
the specified step, freezing the phase loses 631.0 log likelihood
units and removing its interference loses 502.2. The original
five delays leave two intervals, near .062 and .313. Four of
the five final tick counts are multiples of 25.

A [follow-up](offset.gz) adds 512 independent full-price launches
at eleven delay ticks. Including the test tick gives twelve, nearly
opposite predictions for the two intervals. The best grid step on
all six delays is .06189. The remaining 99% confidence set lies
inside [.06020, .06357] radians per tick modulo a full turn.

For each proposed step retain likelihoods at least 1/100 of the
fixed prediction's likelihood. The likelihood ratio has expectation
at most one under the proposed step. This also applies to the joint
experiment since the extra delay was chosen from earlier records
before drawing its new sample. The [bound](analysis.py) covers
each of 65,536 cells. At half-width $h$ add $h$ times the absolute
total score derivative to the central log likelihood and, for
each observation, $h^2(D+1)^2 |2x\bar y| A^D/(2p)$ with $p$ its
central probability after removing the peer factor. This follows
by bounding the sine remainder and using $\log(1+t)\le t$.
The bound concerns the specified one-parameter family.

### Predicting the lower-price move

Count full-price starts giving at least one payment to 16. The
predicted move rate at seven halves is
$e^{1/32}(1408+1112)/5120=.50781$. Home 15 recorded
$2619/5120=.51152$. A simultaneous 99% error allowance on the
difference is .03781 pooled and .08455 separately at each delay.
For $N$ starts per arm use Hoeffding's bound with radius
$\sqrt{(1+e^{1/16})\log(1200)/(2N)}$ for six two-sided contrasts.
All six cover zero.

The phase model also predicts the binary move outcomes better
by 140.2 log likelihood units than the best constant rates within
each first receipt and sign. This secondary comparison allows
separate prices of the incoming carrier. The full four-answer
comparison gains 497.4. The two scores use the same trials.

### Two receiving clocks

For home 4 a payment changes the next ready probability even
though the next question is with a different partner. Entries
give observed rates, with the independent law calculation in
parentheses. Use both price panels and the twelve questions per
launch before 15 is probed.

| Hand at 4 | Zero halves | One half | Two halves |
| --- | ---: | ---: | ---: |
| Ground | .8284 (.8290) | .8092 (.8035) | .7790 (.7788) |
| Upper | .9767 (.9764) | .9453 (.9464) | .9201 (.9173) |

These are separate preparations. Each detector stays on its score
$g$. Given the receipt, the probability of a tick on each question
is $\exp[(g-3-n/2)/16]$. Conditional on the counts in each cell,
the simultaneous 99% Hoeffding radii for the six rates are at most
.0173. The log ratios for zero versus two payments are .0614 and
.0597 per work unit. Replacing the theoretical peer factor with
the observed one-to-two ratio of the upper clock in the first
panel alone predicts .5042 for movement. This last estimate is
descriptive and shares data with the receipt estimate.

## 2b · What the observers agree on

The shared handoffs connect the payment at 4, local ticks at 6,
admission at 15 and the later payments at 16. They leave the order
of disjoint questions free. A slower response at 4 follows from
its own work balance. Even a direct payment into the same sharp
clock from a different source gives precisely those twelve answer
probabilities. The comparison supplies no independent change in
range or curvature. A stationary hand prepared on the same incoming
ray at 6 and price would also give the same second response.
The charge, spin, stable identity, proper time, independent recoil
and rest mass of an electron remain unresolved.

## Reproduction

The generator uses the full Python L0 comparison with the listed
bookings. Seeds are [202612218, arm, index], arms 0 to 3 in the
order full price, reduced price, zero extra payment and native.
Indices run consecutively from zero within each arm, grouped by
delay. The follow-up uses arm 0 and indices 10000 through 10511.
The uncompressed JSON hashes are
`bcf79411fdbb1cd008bdfbbb2da2c22961bfbe129c33cba6b14efbb66ad43a51`
and `13a806a9a8fe5de8028bc812a057bc8f1c776ed887c10d521edf8ec78ed85253`.
The [account check](audit.py) reconstructs the balances from the
reported actions. [Tests](test_split.py) strip the detector and price
fields and compare fresh records, the controls and the predictions.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_split.release 6
python -B -m model.candidate_laws.duet.experiments.duet_split.release 6 --offset
python -B -m model.candidate_laws.duet.experiments.duet_split.audit
python -B -m model.candidate_laws.duet.experiments.duet_split.analysis
~~~
