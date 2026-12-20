# What can the receivers time?

**Home 12 can read a message from 1 before the electric response
at that contact.** Changing just the receiver setting shifts the
electric response by a write while the incoming load stays readable
in the same slot. This matters for the [earlier gravity
calculation](../elapsed/GRAVITY.md). It still bounds the rate under
its hypotheses. The electric delays do not supply the required
light travel calibration.

The [phase experiment](phase/README.md) ties three observations
together on another preparation. A phase carried by a vacancy
changes a detector sign, the destination of another moving
excitation and the field readings at home 3. Its field cost
depends on the other transfers. Finding a physical energy balance
and an independent distance on this same preparation remains open.

## What was run

All 1,302 retained executions start at the opening of a full L0
sphere under [Relay](../law.py). Each runs to consent with opposite
service replay and all twenty recipients checked. The receipts
contain 7,272 active writes and 26,040 receiver seals. Several
measurements share the same opening or draw streams. Counts
include controlled repeats and one replay of an ordinary path.

| Experiment | Executions | What the comparison establishes |
|---|---:|---|
| [Late switches](PLAN.md) | 40 | Contact detection and electric latency can separate. |
| [Ordered circuit at 17](path/README.md) | 2 | The only double returns and leaves within write 39. |
| [Intact returns](intact/README.md) | 144 | A detector after neutralization resolves an earlier rotation under the specified timing model. |
| [Loop at 19](loop/README.md) | 88 | A single five-contact trip constrains where the clock turn can occur. |
| [Change the measurement at 5](gates/README.md) | 624 | A second comparison removes the [shorter return](split/README.md) under shared timing. |
| [Phase reversals](phase/README.md) | 144 | Two reversals change a later transfer on the ordinary continuations. |
| [Fresh trials](phase/FRESH.md) | 192 | The sign predicts which site receives a third travelling double. |
| [Remote offer](phase/NEIGHBORS.md) | 4 | A change beyond the nearest neighbours alters the field cost of the same reroute. |
| [Local work measurement](phase/WORK.md) | 64 | Home 3 resolves different work at two exits in independent repetitions. |

Three further readers use existing settlements. The [range
audit](range/README.md) compares 600 visible electric responses
with a timed request and reply. The [carrier audit](carrier/README.md)
distinguishes intact returns from phases read after neutralization.
The [delayed detector](wake/README.md) checks the current on
later meters away from the encounter.

## 1 · Send only after the first record

[Plan](PLAN.md) · [Driver](runs.py) · [Receipts](receipts.json)
· [Delivered tapes](late.npz) · [Reader](read.py) ·
[All settings](read.json) · [Tests](test_latency.py)

The late switches use prepared offers and appointments. Within
each panel every first commitment is identical. After it, vary
only the sender's error on its first edge for each bit. Hold
other gains at zero on writes three to five, then release until
settlement. The old local words control the hold. The live
commitments match the delivered records. No stop can disclose a
bit during the five writes. This checks the operational position
of the switch. A physical choice inaccessible before the first
close remains an assumption.

The first hold design gave identical offer errors at adjacent
equal loads. The law refused a tie on two-11111. A diagnostic
replay of the other 39 settings settled. We retained bounded
variation from the local errors on hold writes three to five
and ran all 40 again. Only the complete replacement batch enters
the comparison. The repair rule and launch were unchanged.

Settings are labelled by the two bits, a common switch on the
second step and two final receiver switches. A local comparison
word encodes four loads in base three. Read only the second
digit, the partner's entering load. A vacancy signals the forward
bit and a double the other bit. This gives 40 correct bit readings
with the paths enabled and 40 negative readings with the second
step blocked. Include zeros, both receivers and both choices of
the other bit. These are designed contrasts, with no estimate of
ordinary success frequency.

## 2a · Move just the detector

The radar panel sends from 1 to 12 and from 16 to 9, using
the paths in the plan. Below the other source is off. The
electric lag counts additional local writes after the offer on
write two. The voltage comparison subtracts the same setting
with that sender off and common errors. The signs use the lower
home's gain convention.

| Path | Receiver with incoming load | Word at 12 or 9 | Electric lag | First absolute shift |
|---|---|---|---:|---:|
| Second step closed | No | 40 | 3 | 0.00472337 |
| Open except final transfer | Yes | 30 or 50 | 1 | 0.13285381 |
| Open throughout | Yes | 28 or 52 | 0 | 1 |

Thresholds from $10^{-11}$ through $10^{-7}$ give the same first
bins at all three tested values. When both send, nonlinear
response changes some amplitudes. The blocked radar contrast
falls to 0.00471056 in the presence of the other source.

### Two messages with silent electric terminals

Homes 1 and 12 instead use contact pairs (1,11) and (9,5).
With both routes open the two final words at 12 and 1 are
(70,10) for no sends, (58,40) for the first, (40,22) for the
second and (30,50) for both. Both listeners can read the other
bit on write two. When both send, neither terminal transfers.
The paired electric difference between both and neither stays
below $10^{-14}$ at contacts 5 and 11 through close five.
The same holds for the ring channels at corners 1, 2, 5 and 6.

There is an exact symmetry of the calibrated full-turn response.
With edge-by-ring incidence $C$, electric level $e$, accumulated
angle $z$ and recorded gains $f$, start from zero and update

$$
 v=C^\top z,\quad
 e'=e+f-0.48 C(\sin(v/3)+\sin(v/2)),\qquad z'=z+e'/3 .
$$

The two complex traces before the drift are $3e^{iv/3}$ and
$2e^{-iv/2}$ componentwise. The [integer checks](read.py) give
matrices $B,M$ with $C^\top C B=BM$ and
$C^\top f=B(2,2,0)^\top$ on the joint launch. Each row of B
selects one signed component or zero, so either odd sine maps
its image into itself. Hence $v$ stays in that image on every
subsequent zero-gain step. The four stated rows of B and both
terminal rows of $CB$ vanish. The two terminal gains are zero.
This proves the cancellation for this comparison while the hold
lasts. It makes no prediction of silence in all other channels.

Using the launch gains alone and these full-turn hypotheses,
the maximum errors on 6,000 paired electric components and 9,600
ring components through write five were $2.1\times10^{-15}$
and $1.2\times10^{-14}$ respectively, rounded up. These counts
include reference values. The comparison is conditional on the
recorded gains and matched noise.

## 2b · Can fixed instrument delays explain both channels?

Call home 1 A and home 12 B. Each has reference interval
$\pi/(6\ln3)$ per active write. With the second step closed, turn
on each source separately. Each local electric difference first
appears at close 3 and each remote difference at close 5.

Suppose those bins date first possible arrival up to a fixed
sender shift and a fixed receiver shift. Use nonnegative directed
travel times $d_{ij}$ from sending to receiving contacts, common
to both experiments. Each remote arrival must be after close 4
and each local arrival at or before close 3. Add both remote
and subtract both local inequalities. Endpoint terms cancel.

$$
 d_{AB}+d_{BA}-d_{AA}-d_{BB}>
 (A_4-A_3)+(B_4-B_3).
$$

With the routes open the independent messages can each be read
by close two after activation following close one. Consequently

$$
 d_{AB}+d_{BA}\le (A_2-A_1)+(B_2-B_1).
$$

These are two messages, distinct from the [feedback
trial](../local_reply/README.md). The [Lean proof](range/Transfer.lean)
shows the contradiction even with different stable periods at
A and B. Origins can shift between experiments. The sums of the
two periods must transfer, and the blocked comparisons must
share their timing calibration. Moving the stations, changing
the period sums or allowing delays specific to a route can
change the result. The [waiting model](range/README.md)
reproduces 18,000 earlier electric contrast samples at different
ranges. No curvature choice by itself resolves the contradiction.

## Reproduction

From the repository root read the saved deliveries with

~~~sh
p=model.candidate_laws.unison_relay.latency
python -m "$p.read"
python -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency
~~~

For new acquisition use a disposable checkout and run the same
prefix with **runs** and the local Collider checkout path. Each
linked experiment describes its own replay and hypotheses.
