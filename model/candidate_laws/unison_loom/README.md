# Unison Loom

**A transfer changes what a nearby loop will report. The same link
changes the probability of the next hand measurement.** In eight
randomly initialized, fully settled spheres the recorded signs and
electric readings distinguish this interaction from removing the
source, removing the loop force, or exchanging hands without their
link turns. Hand outcomes have no effect on subsequent transfers or
field evolution.

[Gauge forcing](GAUGE.md) · [Observable group](PERIOD.md) · [Whole-sphere test](SWEEP.md) · [Electric balance](BALANCE.md) · [Forecasts](RESULTS.md)
· [Entropy and the same transfer](CUT.md) · [Three entropy contrasts](ROW.md) · [Lean proof](Cut.lean)
· [Eight deliveries](manifest.json) · [Download](https://floatingpragma.ai/experiments/lss202-data.html#data-loom)

## Why this law

Start with [the OPH papers](../unison_weave/PAPERS.md) and the
[Learn derivation map](https://learn.floatingpragma.ai/book/outputs/chapter/29).
The twelve-port icosahedral cell is part of the framework. The local
algebra follows under its response hypotheses. What should an observer
measure on the next seam? [Weave](../unison_weave/TRANSPORT.md) lost
the previous turn there, and marking the transfer with a fresh sign
spoiled [local continuity](../unison_weave/CONTINUITY.md).

Loom keeps the ordinary oriented transfer and remembers a turn on each
seam. The [action](ACTION.md) connects the Gauss comparison at a home
to changes in the two neighbouring loops. We chose the gauge paper's
Wilson example, the five-level representation, a central charge per
load, and a detector. Other actions remain possible. Loom replaces
Arc's scalar detector. No earlier continuum fit or de Sitter reading
can be carried over. [Arc](../unison/round_screen/README.md) remains
the reference law.

## One active write

1. Two ends measure the same central electric component. Use the
   difference for the fair split and the local port turns. Only on
   the first write use that turn to initialize the link. The initial
   electric field is zero.
2. In local appointment order let the lower and higher homes turn
   their hands oppositely. When a solitary discrepancy moves,
   transport the hands in opposite directions through the current
   link. A double and vacancy annihilate without exchanging hands.
   A home whose load changed measures its binary projector and resets.
3. Record real and imaginary traces of both blocks of each opening
   loop. Give the electric component the lower home's signed load gain
   and the oriented force of both loops. Update the link and record a
   noisy closing electric value. The other neighbours do the same.
4. Append observations to the versioned journals and import preceding
   neighbour prefixes. Continue until the load consent test succeeds,
   then finish delivery and seal. The criterion concerns the loads.
   It does not wait for field energy to vanish.

The hand phase is \(\pi/6\) per active write and the action step and
detector precision are \(1/3\). These are settings. We count origin
events and compare matched deliveries. No elapsed SI time follows.

## What the observers could check

| Preparation | Spheres | Repair writes summed over spheres | Strict repairs | Recorded active signs |
|---|---:|---:|---:|---:|
| 80 homes | 4 | 58 | 42 | 989 |
| 320 homes | 4 | 362 | 171 | 9,174 |

**1 · Repair.** No launches or imposed stopping times. All trials
settled with matching load comparisons under both layer orders at
the same draws. The two opening errors are independent with identical
variance. Their difference cancels the common field signal. Hence
the [Unison load argument](../unison_weave/CONSENSUS.md) applies.
This is conditional on the specified enrollment and legal appointments.

**2a · Observer measurements.** The [reader](READER.md) uses delivered
contacts and contrasts, withholding all targets. The [plan](PLAN.md)
limits nonlinear forecasts to the first 24 writes because trajectories
can separate at long times. The direct balance test uses all writes.

| Question | Result on the 320-home spheres |
|---|---|
| [What group acts?](GAUGE.md) | The generated response on the chosen code is \(S(U(3)\times U(2))\). On 965 eligible paths the conditional sign derivative has rank 12. The measurement at the last instant alone has rank 7. Global covers acting through the code remain indistinguishable. |
| [What carries charge?](BALANCE.md) | From all homes the central electric gain is 0.996 ± 0.008 per ordinary unit. Home 0's own three seams alone give 0.708 ± 0.530. |
| [What reaches other homes?](RESULTS.md) | The source improves the log score by 87.03 nats across 552 ring observations without a prior boundary transfer. Including the link during carriage improves predictions for 5,272 signs by 1,044.87 nats. |
| [What entropy is stationary?](CUT.md) | D's three possible reports and the calibrated AB impulse satisfy one finite first variation. The meter contrast is 0.320 ± 0.085 nats against 0.347 predicted. The result weakens without the longest sphere. |

Errors are model standard errors. The conditional signs and calibrated
response do not establish a unique microscopic realization.

**2b · Agreement.** Home 0 and home 79 or 319 receive matching active
records with the local clocks in the [manifest](manifest.json).
They can match each transaction by the two partner slots and version.
This comparison needs the complete delivered prefixes. Agreement
on these events supplies no proper volume or metric.

## What still has to connect

* The algebra and the code group have a finite derivation. The
  specific link dynamics, reference phase and instruments are choices.
  A classical sampler can implement these same observations. A
  post-measurement reset also hides distinctions between instruments.
* The action is conditional on the charge transfers. Varying a hand
  at fixed transfers leaves later circulation unchanged. A reciprocal
  response would have to respect every charge cut and explain who
  pays the source work. A direct check would change a hand preparation
  at fixed transfers and measure subsequent circulation.
* A finite entropy maximum on three reports leaves the proper area,
  volume and stress comparisons open. The quiet quantum field limit,
  gravity, an expanding de Sitter reading and particle identities
  remain open. No benchmark standing changes.

## Reproduce

Run in the theory repository with NumPy, SciPy, pytest and the project's
Lean toolchain. The [generator](law.py) stores no private link or hand
arrays in the delivered measurements. Seeds are archive metadata for
regeneration. Exact archive hashes can depend on the numerical stack.

~~~sh
r=model.candidate_laws.unison_loom
python -B -m "$r.law" --regenerate
python -B -m "$r.score"
python -B -m "$r.gauge"
python -B -m "$r.balance"
python -B -m "$r.quotient"
python -B -m "$r.period"
python -B -m "$r.sweep"
python -B -m "$r.cut"
python -B -m "$r.row"
python -B -m "$r.comparison"
python -B -m "$r.radial"
python -B -m pytest -q model/candidate_laws/unison_loom
cd Lean
lake env lean ../model/candidate_laws/unison_loom/Cut.lean
lake env lean ../model/candidate_laws/unison_loom/Row.lean
lake env lean ../model/candidate_laws/unison_loom/Period.lean
lake env lean ../model/candidate_laws/unison_loom/Sweep.lean
~~~
