# Let the encounter choose the question

**Receiver 1 answered 2,433 of 3,072 questions correctly (79.20%)
after unrestricted release.** All 1,243 trials with detours count.
The [guided comparison](MEMORY.md) controlled the encounter. Here
receiver 1 uses just the choice on
the first strict contact and its own last phase tag.

## Which records enter

On L0 start with a double at 0, a vacancy at 1, an upper $e_4$ hand
at every home, blank field and one spare half at each of 0, 4 and 6.
Draw two independent fair bits. Use $a$ for 0–4–0 and $b$ for 0–6–0.
Every guide contains four $a$ and three $b$ trips, including retries.
Use `aabaabb`, `bababaa`, `baaaabb` and `bbaaaab` for 00 through 11
respectively. The guide uses the same native comparison on each leg.

Release. All subsequent proposals, including their choices, come
from Duet. Nobody controls the arrival time or setting. Each home
counts ready marks since release, including those when a partner
waits. On cancellation the shared choice asks for the left bit at
setting 0 and the right bit at setting 1. Receiver 1 answers one for
its own tag 4 and zero otherwise. Score against the opening afterward. The scorer
needs neither an inferred path nor a calibrated clock.

**Fair late question.** The [three-half argument](ARRIVAL.md#why-the-route-cannot-give-away-the-order)
still applies, with 0 and 1 adjacent. At most one unit seam can be
open before cancellation. Detours have to unwind, and the first
strict event is almost surely on 0–1. Both choices give the same
load result and both branches must be affordable before either can
execute. Readiness is independent of the choice. Hence the fair
setting at this stopping event is independent of the entire earlier
history and the message. All previous free records also have the
same distribution under the four itineraries by the partner-queue
coupling. The ordered **preparations** are distinguishable.

A device storing only one bit about the message before this question
and denied any other message input has the [same bound](MEMORY.md#prediction-and-comparison)
of 75%. This restriction applies to the whole answer mechanism.
Allowing the earlier journals changes the problem. The last two
guide partners are `bb`, `aa`, `bb` and `ab`. Together with a stored
left bit they would reveal the complete message.

## Why three classical symbols suffice for every route

Consider any upper-plane hand just before the choice. Let $u,v$
be the two possible probabilities of the receiving tag 4 after the
final turn. In the upper plane the [native generator](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
is minus a rank-one projector. The two analyser rays differ by a
relative phase $\pi/3$ on its image. If that image has weight $w$
in $e_4$, their squared overlap is

$$
t=|1-w+w e^{i\pi/3}|^2=1-w(1-w)\geq 3/4 .
$$

The difference of the two tag projectors has zero trace and eigenvalues
$\pm\sqrt{1-t}$. Thus $|v-u|\leq 1/2$ for **every** preceding upper
hand, including after any free word. The bound is sharp at port 1.

A shared fair coin allows either the answer pair 10 or 01 alongside
00 and 11. With $d=v-u$, use the differing pair with probability
$2|d|$ if it assigns one to the setting with
higher tag probability, and zero for the opposite pair. Whenever the differing pair is unused, choose 11 with
probability $\min(u,v)/(1-|d|)$ and 00 otherwise. The two marginals
are exactly $u,v$. Only three possible symbols cross the cut before
the question, given that shared coin. The encoder can use the past
to prepare the symbol. This construction models the binary tag,
without purporting to simulate the complete journal.

## Free records and controls

The trial design used port sequences remapped from the earlier
[192 releases](ARRIVAL.md) to choose the itineraries. The new
simulation used fresh message, guide and proposal streams. Before
drawing them we fixed the forecast at .78, compared with .75, and
required a log likelihood gain above $\log 100$. Nothing is selected
by agreement with that forecast.

| Opening | Setting 0, tag 4 / trials | Setting 1, tag 4 / trials |
|---|---:|---:|
| 00 | 29/390 | 74/381 |
| 01 | 102/378 | 250/368 |
| 10 | 240/372 | 104/408 |
| 11 | 372/396 | 323/379 |

The [receipts](late.json) give 46,808 guide offers followed by
343,120 free offers with 25,784 waits. Each setting occurred 1,536
times. Homes 0 and 1 counted 44,426 and 45,861 free ready marks,
respectively. For the observed 2,433 correct and 639 incorrect answers,

$$
2433\log(0.78/0.75) + 639\log(0.22/0.25)=13.738 .
$$

The binomial upper tail at .75 is $2.39\times10^{-8}$, under the
stated restriction and fresh independent inputs. This quantifies
sampling uncertainty in the simulation.

**Path check after scoring.** The sign made 3,798 transfers before
the final strict contacts. Apply the [turn calculation](ARRIVAL.md#what-the-receiver-computes)
to the 10,670 recorded turns including holds and the last setting.
The resulting conditional prediction totals 2,418.1 correct for
these particular messages, words and settings. The log likelihood of
the observed tags improves by 997.56 nats over erasing coherence after
each turn and 180.45 over ignoring every free turn except the last.
Ignoring the intervening turns would predict *higher* retention,
about 83.5% for this sample. The better prediction accounts for loss
of information in the observed tag.

**Access to one earlier address.** As a retrospective check, grant
the stored bit access to the immediately previous partner address
at home 0. Assume that intervening free records are exogenous and
independent of the message, including conditional on any random
table used by the classical device. If the first question at 0
already cancels, the previous address reveals whether the message
was 01. This splits the four messages into a singleton and a group
of three. Two possible answer pairs can cover only two of those
three exactly. The overall bound in this case is 7/8. Otherwise the
previous address belongs to the free record and the bound stays 3/4.

The first case gives 380 correct of 451 and the second 2,053 of
2,621. Conditional on those group sizes, the upper tail for their
sum under the two bounds is .0008573 or less. This check requires
the independence assumption just stated. Older linked records remain
an effective shortcut.

**2a · Scope.** The preparation is guided. Only the motion, choice
and cancellation after release are free. This is evidence for
transport and a readable trace at cancellation (04 and 08). The two
possible late questions involve the same final apparatus. There is
no photon counting, rest-energy calibration, inference of spin or
measurement of distance in this test.

## Reproduce

Run from the repository root with assertions enabled. The [new
opening](free_question.py) uses the [same generator](flight.py)
and [archive format](ARRIVAL.md#independent-check-and-limits).
The [decoder](late.py) reads the setting and last answer before
looking at any trajectory or calibration fields. It checks all four
messages at both settings against the three-symbol construction for
every different recorded prefix. The [compressed archive](free_question.json.gz)
also retains the withheld probability for replay.

```sh
python -m model.candidate_laws.duet.openwave.calorimeter.free_question --generate
python -m model.candidate_laws.duet.openwave.calorimeter.late
```
