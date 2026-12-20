# How much time does a travelling hand record?

**On 18 of 20 ordinary return paths we can resolve both rotations
to within 0.01 periods of one each.** This takes repeated preparations
with calibrated instruments. The two other paths let us read only
the sum. On fresh starts with no adjustments, 819 actual first signs
distinguish the nominal clock from one that stops or runs at half
rate in motion. They do not resolve a 10% slowing by the planned test.

[Relay](../README.md) · [Measurement plan](PLAN.md) ·
[Two rotations](INVERSE.md) · [Three rotations](analyser/README.md) ·
[Clock and range](GRAVITY.md) · [Periodic coordinate](CIRCLE.md)

## 1 · What was run

We kept [Relay](../law.py) fixed. It turns a hand once per active
write and exchanges hands through a link on every transfer of a unit.
The question is how much of that turn an observer can infer after
all the intervening port and link operations. Counting calls to the
turn operation would assume the answer.

All 1,988 new executions start at the opening of a complete 20-home
L0 sphere and run to settlement. The acquisition also checks the
opposite service order and delivery at every home. There are 7,089
active writes and 39,760 receiver seals. Repeated settings on the same
opening are dependent. The table counts each trial once.

| Experiment | Settlements | Active writes | Records |
|---|---:|---:|---|
| Three input phases on 20 returns | 1,080 | 3,918 | [Receipts](receipts.json) · [Tapes](returns.npz) |
| Withheld fourth phase | 360 | 1,308 | [Receipts](held_receipts.json) · [Tapes](held.npz) |
| Changed final contact on seven paths | 126 | 270 | [Receipts](angle_receipts.json) · [Tapes](angle.npz) |
| Two further signs on each of seven paths | 14 | 30 | [Receipts](transfer_receipts.json) · [Tapes](transfer.npz) |
| Ordinary random openings | 96 | 345 | [Receipts](ordinary_receipts.json) · [Tapes](ordinary.npz) |
| Three settings on one longer path | 216 | 864 | [Records and controls](analyser/README.md) |
| Independent random panel for periodic transport | 96 | 354 | [Receipts](circle_receipts.json) · [Tapes](circle.npz) |

The [two earlier archives](../strings/HEAT.md) supply the initial
inventory. On 192 starts, 24 stopped without a write and 41 after
one. Across the first two writes there were 1,126 first reads of
initial hands on write one and 433 on write two. We kept every
first read at the starting home A after a first close elsewhere
at B. There were ten in each archive. Nothing steered those paths.

## 2a · What can the observers read?

A can prepare the hand and read its return. To infer the rotations
A also needs the agreed records of the intervening operations.
The [inverse calculation](INVERSE.md) uses the actual contacts and
offers with the supplied port, link, frequency and detector calibration.
The reference interval at the origin is $\pi/(6\ln 3)$ per active
write. Within each setting we assume changing preparation phase
leaves timing unchanged. No fitted rotation is required to equal
the write count.

* With the original offers, three phase settings resolve both
  increments on 13 paths. All 20 [withheld detector thresholds](check.json)
  contain the independently predicted fourth reading. Five paths
  admit different times giving exactly the same entire phase scan.
  Two more are sensitive only to the sum.
* An [additional contact setting](EXTRA_PLAN.md) and
  [two further signs](TRANSFER_PLAN.md) remove the five isolated
  alternatives even when the new setting can change the second
  increment. The [calculation](transfer.json) requires only the
  first increment to transfer between settings. The two controls
  still admit (0.5, 1.5) as well as (1, 1).
* On the [longer path](AMBIGUITY.md) from 3 to 5, totals of 2.9
  and 3 agree for every input phase at one detector setting.
  [Three settings](analyser/README.md) bound all three totals
  between 2.99978 and 3.00023 if the first two increments transfer.

### What changes without laboratory control?

The [independent plan](ORDINARY_PLAN.md) uses every opening from
202612412 through 202612507, including six with zero writes and
twenty with just one. The [reader](ordinary.py) walks backwards
from each current first read using the contacts, offers and
appointment order available through that write. It stops on a
previous read because a reset erases the initial tag. No seed,
detector input, sign or later contact enters the probabilities.
It predicts 571 signs on the first write and 248 on the second.
These are pooled across observers and starts.

A moving step ends at a different home from its start, even if
there are several crossings. The first five alternatives change
the free turn on those steps alone. Dropping the link rotation
retains the exchange and local port pulses. The [scores](ordinary.json)
are sums of natural log likelihood ratios favouring the nominal
turn. The expected column sums the conditional relative entropies
on the encountered inputs under that model.

| Alternative | Observed | Expected | Above 6.685 |
|---|---:|---:|---|
| Stop in motion | 175.26 | 125.04 | Yes |
| Half rate in motion | 56.31 | 37.68 | Yes |
| 90% in motion | 4.84 | 1.58 | No |
| 99% in motion | 0.33 | 0.02 | No |
| 150% in motion | 22.47 | 36.89 | Yes |
| Drop link rotation | 87.31 | 87.08 | Yes |
| Drop all free turns | 210.37 | 171.66 | Yes |
| Fair sign | 183.01 | 208.39 | Yes |

The planned threshold is $\ln(800)$. Under each specified alternative
with fresh independent uniform draws, each likelihood ratio factor
has conditional mean one before the sign. Selection of a current
read precedes its sign. Later inputs can depend on earlier signs.
Skipped factors are one. The product therefore has mean one under
that alternative, so the probability of reaching 800 at the end is
at most 1/800. A union bound covers the eight comparisons at 1%
under the sampling assumptions. This argument concerns the specified
conditional sign laws. It gives no confidence interval for a general
clock. The six ordinary returns by themselves pass no comparison.

### Does the same hand detect a periodic phase?

On [another 96 fresh starts](CIRCLE.md) a translation of two
harmonics reproduces the matrix predictions on 777 first signs.
Those signs disfavor removing the relative phase. In two
controlled comparisons even with unknown durations, the only
integer gap in the principal phase range is five for the
specified angle scale. Internal phase transport is equivalent
on these readings. An extra spatial dimension remains optional.

## 2b · Does this measure gravity?

The [range comparison](GRAVITY.md) uses only original contact
settings. If the hand reads proper time in a common static geometry
and the reciprocal signal bins measure fastest travel with common
delay, two returns to home 0 require some clock to run more than
6% faster than the wall. Conversely if no clock runs faster,
six returns require over 0.9627 periods of additional effective
delay at the far detector under the other assumptions. [Opposite transfers](FLOW.md)
also limit when one can reuse the same station offsets.

No observer has measured either interior rate or differential delay
here. Without an independent range, a flat and a curved interior
both reproduce all 80 original threshold brackets at small radius.
An independent measurement of the delay difference between the
two radar channels is the next discriminating comparison.

## Reproduction

Run from the repository root with NumPy, SciPy, python-flint and pytest.
The tests read the sealed archives and repeat the calculations.

~~~sh
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/elapsed
(cd Lean && lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/elapsed/Budget.lean)
~~~

To repeat acquisition use a disposable checkout with the pinned
Large Defect Collider checkout beside it. These commands write the
archives. Preserve the original plans and forecasts for verification.
The analysis modules below print their results. Compare them with
the saved files before advancing to the corresponding follow-up.

~~~sh
p=model.candidate_laws.unison_relay.elapsed
python -m "$p.runs" ../large-defect-collider train
python -m "$p.inverse"
python -m "$p.runs" ../large-defect-collider held
python -m "$p.alternatives"
python -m "$p.extra_runs" ../large-defect-collider
python -m "$p.check"
python -m "$p.ordinary_runs" ../large-defect-collider
python -m "$p.ordinary"
python -m "$p.transfer_runs" ../large-defect-collider
python -m "$p.transfer"
python -m "$p.flow"
python -m "$p.geometry"
python -m "$p.circle_runs" ../large-defect-collider
python -m "$p.harmonics"
python -m "$p.fibre"
~~~

See the [three-write replay](analyser/README.md#replay) for the
longer encounter. The [finite Lean proof](Budget.lean) checks
five numerical implications conditional on their explicit inputs.
