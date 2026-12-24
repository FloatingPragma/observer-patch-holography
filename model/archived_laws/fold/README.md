# Fold

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#fold).

[Scorecard](SCORECARD.md) · [Experiments](EXPERIMENTS.md) · [Screen](ARCHITECTURE.md) · [Actuator](PROBES.md) · [Quantum argument](QUANTUM.md) · [Entropy](A3.md) · [Lean](lean/README.md)

**Two neighbours compare two random lines, record one agreed sign and keep the predictions that can survive that answer.** Fold is a candidate repair law for a finite screen. It tests how two observers who write only classical signs can answer a new question about an earlier preparation.

## How an answer is made

A detector asks for one direction sign or the product of two signs. Its earlier settings and settled answers determine three numbers. They predict the next comparison along the three calibrated axes. Denote this vector by $r$ and the direction being asked about by $d$.

1. Each author proposes an independently oriented line. Compare the two absolute projections on $r$. Use a fixed ordering axis at zero strength.
2. If the smaller projection is below the larger times $\|r\|$, orient the better aligned line toward $r$ and use its sign along $d$. Otherwise use the other line's original sign along $d$. At zero strength use this second case.
3. Both authors drive the signed command at axis 0 of the marked chart. Each reads two calibrated columns. Compare the readings in the common chart. A disagreement is an error. A blank creates no record.
4. Send the pair around its corner and forward fresh entries until delivery stops. Count one local addition per received pulse. Only a delivered answer can advance the experiment.
5. When an answer makes two future comparisons equal up to sign, preserve their compatible total and split it according to the answer. Remove incompatible contrasts. Normalize by the weight of the observed branch. The [update table](play.py) specifies exactly what this instruction retains.

The [contest](law.py) makes a sign without drawing from a table of Born probabilities. The installed memory is substantial. Its sharp update has a quantum representation, and its selection argument needs extra assumptions about available comparisons and disturbance. The [derivation](QUANTUM.md) identifies them.

## What sets the phase of a hand?

In the [three-home experiment](transfer/RACE.md) two neighbours compare arrivals and a third keeps a direction. The frequency follows from the odds of a source sign. The [derivation](transfer/MODULAR.md) predicts the loss of contrast too. A separate [joint detector](transfer/PAIRS.md) reads one positive and three negative terms in the form on responses. Identifying these responses with spacetime intervals and comparing the hand to an independent clock remain open. Fold is a candidate. The final law has not been found.

The [experiment index](transfer/README.md) includes the blind controls, the original missed rotation and its separate follow-up.

## What geometry do the arrivals fix?

With one home held out, the others [predict every group of arrivals](survey/ORDER.md) using opaque streams of signs. Two [separate counters](survey/README.md) recover the same angles in the strongest contrast between receivers and agree on all 800 held counts. The relative radii disagree before normalization. The resulting three-dimensional chart describes that signal. A physical metric and its relation to the clock hand remain open.

## What changes for an observer?

At homes 2, 3 and 8, the first three signs leave a choice. The observers can read two ordinary directions or compare two parities of the same preparation. The [joint test](EXPERIMENTS.md) predicts a pair of negative signs one quarter of the time on two differently prepared mixtures. It predicts zero on either of two aligned controls. No randomized choice of the ordinary final readings reproduces all three rates.

The [one-seam programme](play.py) handles a general finite list of direction and parity questions. The [two-seam programme](relay.py) carries out a restricted sequence with just two surviving directions after the handoff. The tests compare their conditional answer laws, including unlikely branches. The latter programme has no general-purpose joint memory for arbitrary distant observers.

[Return Vote](../return_vote/README.md) generates its own questions around a closed corner. Fold supplies prepared directions, a marked encounter and registered questions. It earns its place here because a retained preparation supports a new measurement. Autonomous preparation, selection of the memory rule, physical currents, fields, clocks and gravity remain research questions. No spacetime dimension is inferred from the number of detector axes.

## What survives a comparison?

The [memory test](timing/MEMORY.md) replaces the disturbance optimization with a list of certain product readings under local rank and consistency assumptions. [Two prepared registers](timing/README.md) distinguish zero through four advances in groups of releases with the same number of questions. A [second exposure](timing/PULSE.md) reproduces the original delivery bytes until a half-strength probe separates it. These tests establish a count of triggered advances. The time between deliveries and the final law remain open.

## Reproduce

In the [model environment](../../README.md), run from the repository root with Python assertions enabled.

~~~sh
python -m model.candidate_laws.fold.run
python -m pytest -q model/archived_laws/fold
python -m model.evaluation.scorecard --check
bash model/archived_laws/fold/lean/check.sh
~~~

The replay compares regenerated packets against the stored [20-home](records/homes20.json.gz) and [80-home](records/homes80.json.gz) records and the [signs and digests](records/results.json). The trials use seeded draws for reproducibility. Exact probabilities concern independent ideal proposals. Reversing service with the same streams is a paired control.
