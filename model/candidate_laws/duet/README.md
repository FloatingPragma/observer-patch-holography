# Duet

Observer 0 releases a small pulse. A neighbour takes it, then passes it on.
Can other observers recognise the pulse by the way their clocks change?

In Duet each observer reads a local work store and answers **ready** or
**wait**. A ready answer advances its own clock. A pair can act when both
answer ready. A larger store makes the next ready answer less likely.
The same measurement also advances a quantum phase.

**[OW-04 · Particle stability](openwave/row_04/README.md).** On a settled
20-home sphere the observers follow one extra half-unit through 103
transfers. Its effect on their clock probabilities persists for arbitrarily
late tests. A diffusing unit of reserve explains the same readings.
In a separate test, two halves move apart before reunion in 174 of 240
releases. This establishes stability for the single mobile excitation.
Its particle species and its connection to gravity remain open.

[Does the pulse carry a phase?](openwave/README.md) A shared test for
rest energy, the de Broglie clock and matter waves. The payment leaves
the phase at home. In a [separate free release](openwave/RELEASE.md)
observer 2 can detect a phase prepared at 0 through an intervening vacancy
transfer, even counting every missed route.
With [different sender tick counts](openwave/TICKS.md) and the same two
turns, only a preparation spanning two hand scores shows a phase shift.

Duet is a candidate in the [repair law search](../README.md). The
[specification](SPEC.md) fixes the original exponential comparison.
The [scorecard](SCORECARD.md) records the local assessment and its limits.

## Reproduce the result

From the repository root with the model dependencies installed, run

```sh
python -m model.candidate_laws.duet.evaluate_law --check
python -m model.candidate_laws.duet.evaluate_law --criterion OW-04
python -m model.candidate_laws.duet.openwave.row_04.replay
```

The first command checks the [assessment](assessment.json), the observer
readings and the finite bounds. The last regenerates every proposal and
measurement of the single pulse from its seed with the [executable law](candidate.py).
