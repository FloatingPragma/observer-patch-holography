# What geometry can observer 8 infer?

**A conditional 3+1D description predicts hidden field readings
on individual Latch histories. The same reading also fits a
stationary surface.** The distinguishing information would have
to come from a different measurement. In particular, even perfect
light times leave a [specific ambiguity in gravity](CLOCKS.md).

The [returning clock](../reciprocal/RETURN.md) extends the comparison
to six more ordinary histories. The [entropy test](../reciprocal/STATIONARITY.md)
uses the first encounter on one of those openings.

## 2a · Start with a single history

[Six fresh unaltered spheres](SINGLE.md) give 75 active writes
at home 8. With every loop and close hidden, the first offers
and strictly earlier transfers predict the four noisy channels
at 12. Using the currents gains 21.96 nats over suppressing them.
A one-period extra delay scores 0.41 nats better. The prediction
uses the specified surface response inside a proposed geometric
past. Delivery after settlement gives 8 the remote records.
An origin time is the loop write minus one. Its interpretation as
proper time with period $\pi/(6\ln3)$ remains conditional.

## 2b · Test the interpretation

1. [Earlier openings](FURTHER.md) suggested two timing windows.
   [Six new openings](REPEAT.md) reproduce the inequality at the
   two finer detector thresholds, with both ways of matching input
   draws. [A phase test](PHASE.md) recovers the initiating current
   on paired histories. An amplitude change prevents a simple
   frequency interpretation at the receiver.
2. [In a homogeneous comoving model](BOUNDS.md) with direct travel
   and prompt detection, the windows force positive spatial
   curvature and a lower bound on a time average of the Einstein
   tensor. No expansion history was fitted. Two [accelerating flat
   examples](MOVING.md) fit the earlier bins and miss all 45
   isolated new 60° comparisons on write four.
3. [A fifth-write transfer](COMPOSE.md) reaches a close before
   its gain can enter the local loop. The first loop change cannot
   also define a universal causal boundary under that event
   assignment. The [ordered visits](SCHEDULE.md) need more time
   than a chain of changed gains alone suggests.
4. The [single-history comparison](SINGLE.md) gives one explicit
   growing 3+1D chart with a slower response and faster allowed
   communication. The apparatus, relative speeds, clock and field
   update are supplied. An independent [three-direction echo](ECHO.md)
   could separate selected paths. No available appointment window
   carries enough trips. An [independently ranged clock](CLOCKS.md)
   would constrain a further freedom in the metric.

### Which changed transfer emitted the response?

[Match draws by home](COUPLING.md) to avoid transferring a random
draw to a different detector. For all 144 interventions in the
addressed and later path panels retain every gain change as a
possible input. Keep each opening shift at time zero. A changed
gain at one-based write $j$ can first enter a loop at time $j$.
Take the earliest allowed time from all such inputs using the
[fixed geometric bins](SINGLE.md). At a given time only earlier
gain writes are needed. Compare against using only the initiating
site. This retrospective analysis conditions on subsequent
transfers and does not predict which transfers will occur.

| Threshold | Initial source correct | All sources correct | Late | Missing | Both quiet through end |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1e−10 | 5,260 | 5,858 | 6 | 0 | 184 |
| 1e−12 | 5,266 | 5,864 | 0 | 0 | 184 |
| 1e−8 | 4,872 | 5,470 | 374 | 20 | 184 |

The last three columns apply to all sources. The 598 early
responses in the first calculation are all on time in the second.
At 12 the primary score is 140 correct and four quiet through the
end. Shared noise cancels in these contrasts. [Reader](response.py)
· [All 6,048 comparisons](response.json) · [Checks](test_response.py)

## 1 · What actually ran

The [Latch rule](../../law.py) is unchanged. Each run uses the
Collider forward pass through consent, replay under the other
service order, audit and comparison across 80 sealed deliveries.
The files include 266 full settlements, 7,149 active writes and
21,280 receiver deliveries. These include repeated controls and
paired interventions on 12 starts. Replay adds no sample. The
earlier archives reanalysed above are separate.

| Panel | Runs | Writes | Receipts and tapes |
| --- | ---: | ---: | --- |
| [Opening](PLAN.md) | 42 | 1,337 | [Receipts](opening.json.gz) · [Tapes](opening.npz) |
| [Later exchanges](PLAN.md) | 52 | 1,167 | [Receipts](late.json.gz) · [Tapes](late.npz) |
| [By home](MATCH_PLAN.md) | 94 | 2,649 | [Receipts](addressed.json.gz) · [Tapes](addressed.npz) |
| [Paths](PATH_PLAN.md) | 56 | 1,596 | [Receipts](paths.json.gz) · [Tapes](paths.npz) |
| [Interruptions](COMPOSE_PLAN.md) | 16 | 325 | [Receipts](crossed.json.gz) · [Tapes](crossed.npz) |
| [Ordinary](SINGLE_PLAN.md) | 6 | 75 | [Receipts](held.json.gz) · [Tapes](held.npz) |

From the repository root with the pinned Collider checkout alongside.

~~~sh
M=model.candidate_laws.unison_latch.light.windows
for task in acquire matched paths crossed held
do
    python -B -m "$M.$task" ../large-defect-collider || exit 1
done
python -B -m pytest -q model/candidate_laws/unison_latch/light/windows
cd Lean && lake env lean ../model/candidate_laws/unison_latch/light/windows/Composition.lean
~~~
