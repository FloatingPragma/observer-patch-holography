# A phase estimate from triggered hand readings

**2a · Weave.** On L1 the best central turn is **27.85° per active write**.
On L2 that fixed estimate predicts the recorded signs better than zero overall,
but worse than zero for hands older than any read on L1. The declared 30° turn
beats both on L2. Weave is a candidate under study. Arc remains the reference
law and the final law is open.

[Eight deliveries](manifest.json) · [Estimator](clock.py) · [Results and receipts](clock.json) · [Independent checks](test_weave_clock.py)

## What the two receivers compare

Home 0 and the last home (79 or 319) agree on each unlaunched active journal.
Count each trigger once. Use all four L1 settlements to fit and all four L2
settlements to check the frozen estimate. Each observation is the sign at a
home with a load change in one or more contacts of a write. Delivery and seal
are excluded. The conditional model uses the prescribed ports, preparation,
read bases, exchanges and precision \(s=1/3\). It uses no round metric, rate,
common position reading or calibrated duration.

[Trace](hands.py) the hand since its last preparation, including exchanges.
Its age \(g\) counts active writes along this path, including the current one.
At a contact the two turns use opposite angles
\(\pm\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\). The difference cancels the
common field reading. Condition on the initial loads, ballots and these
contrasts, which fix load transitions, trigger times and stopping. Signs
affect the field, but that common signal cancels again in the next contrast.
With ideal independent meter errors and fresh sign draws this leaves a
product of Bernoulli probabilities. Sharp reads reset every tested hand.

Each port preserves the three- and two-dimensional blocks. The central turn
commutes with them and follows the hand through exchanges. Multiply the
ordered port matrices at zero central phase. Let \(a,b\) be the two blocks'
contributions to the final overlap with the receiving home's positive
analyzer. Then
\[
  P(+\mid\theta)=|a+b\exp(-ig\theta)|^2 .
\]
This reads a common parameter across many hands. No single recorded sign
specifies a duration.

## Calibration and transfer

Maximize the L1 conditional log likelihood on 7,200 angles spaced by 0.05°
around the full circle. The best of 68 grid peaks is index 557, or
0.486074 radians. The next peak loses 55.26 nats. The 696 age-one trials
give a simple identifiability check. Their rows
\((\Re c,\Im c)\), \(c=2\bar a b\), multiply
\((\cos\theta,\sin\theta)\) after removing the offset. Both singular values
are positive (6.93 and 6.76). Given this instrument, identical probabilities
therefore require equal turns modulo \(2\pi\).

A conservative 95% confidence set **on the L1 grid** runs from 23.55° to
32.50°. For each candidate retain likelihood at least 0.05 times the
uniform grid mixture likelihood. Under the true candidate the expected
mixture-to-candidate likelihood ratio is at most one, so rejection has
probability at most 0.05. This guarantee assumes the true angle lies on the
grid. It does not account for errors in the instrument assumptions.

| Conditional log likelihood difference in nats | Signs | Frozen minus zero | Nominal minus frozen |
|---|---:|---:|---:|
| L1 fit | 1,165 | 101.27 | −2.08 |
| All L2 | 12,312 | 1,178.48 | 391.73 |
| L2 excluding the longest settlement | 5,648 | 650.97 | 75.61 |
| L2 with age ≤ 26 | 10,562 | 1,254.27 | 51.18 |
| L2 with age > 26 | 1,750 | −75.80 | 340.55 |

The last three rows are overlapping diagnostics. The L1 maximum age is 26,
the L2 maximum 841. A 2.15° error accumulates to about half a turn in 84
writes. Long gaps expose the resulting loss of predictive accuracy. The
opposite turn (−30°) scores −7,988.96 nats on L2 against −5,378.92 for
the nominal turn. No L2 sign enters the fit.

## Which clock premise this tests

The [executable draft](../../../paper/executable_observer_construction.tex)
(`prop:clock`, section on twelve ports) identifies a *central* conjugation
with modular flow. For the declared reference
\(\sigma_5=\mathrm{diag}(3,3,3,1,1)/11\), the increment is
\(\theta/\log 3\) up to the phase ambiguity. Other reference ratios
rescale that parameter. Weave also rotates and exchanges hands and uses the
sign in a field impulse. The draft's isolated two-level sign formula and
its independence of field readings from the hand do not carry over.

The [spacetime draft](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(`prop:pair-history-clock`) needs proper durations proportional to modular
increments of the **limiting current** on an optical interval. This comparison
leaves that identification open. Matched optical signals, agreement of clock
rates or free fall, and the growth test for fixed neighbours also need
separate evidence.

From the theory repository root run

    python3 -B -m model.candidate_laws.unison_weave.clock
    python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_weave/test_weave_clock.py
