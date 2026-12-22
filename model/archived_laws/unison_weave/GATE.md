# Four homes share a finite information budget

**1 · Repair and 2a · observer measurements.** The [Learn](https://learn.floatingpragma.io/)
four-home comparison in Outputs 20 occurs within ordinary active writes.
C and D can jointly identify four possible locations. D alone distinguishes
three cases. Their information budget is full in the ideal law for this
specified measurement. The connection to a ball's proper area in Outputs
16 and the quantum collar in Machine 11 remains open.

[Reader](gate.py) · [Results by archive and discrepancy type](gate.json) ·
[Independent checks](test_gate.py). Run from the repository root.

~~~sh
python -B -m model.candidate_laws.unison_weave.gate
python -B -m pytest -q model/candidate_laws/unison_weave/test_gate.py
~~~

## The cut

In a row C–A–B–D, A and B visit each other first. They visit C and D
respectively second. C and D each meet their inner neighbour first.
Label A by the lower of the two central addresses. Enrol a row before
its first appointment in an admitted write if C and D are single and
exactly one of A and B is a vacancy or double, with the other single.
This is one unit of deficit or excess relative to all singles.

Look at the first contact on C and D's own three-contact clocks. Stop
the comparison there, even if a later visit moves the discrepancy again.
Homes 0 and N−1 reconstruct both reports from the [delivered
packets](../unison/observer.py), retaining the incoming and outgoing loads.
Eligibility is common context. Neither end has to predict it from its own
opening. The three symbols distinguish the following four joint cases.

| Discrepancy at | C reads | D reads |
|---|---|---|
| C | received | far |
| A | retained by A | far |
| B | far | retained by B |
| D | far | received |

An equal pair of singles means far. Each of the two active splits has
odd total. The [two independent comparator signs](../unison/candidate.py)
choose the side, then the seat on that side, fairly even conditional on
the opening and all earlier writes. The other outside comparison leaves
two singles. No prior appointment can interfere. Distinct eligible rows
in the same write share no home because each first partner is unique.
The [Weave turns](law.py) do not feed back into this choice.

## What follows exactly

Condition on the preparation and retain these symbols alone. For D's
probabilities \(p=(q,b,d)\), the counts of compatible C reports are
\(r=(2,1,1)\). At the fair law \(p_* = r/4\). The [finite stock
identity](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(**prop:finite-record-bound**) gives

\[
 H(p)+K(p)=\ln4-D(p\Vert p_*),\qquad K(p)=q\ln 2.
\]

At this reference \(K=H(C\mid D)=\tfrac12\ln2\). C can also estimate K
by twice its received frequency times \(\ln2\), using the fair split on
its side. This uses the same trials. At \(p_*\), every two-sided smooth
variation of the three probabilities satisfies
\(\dot H=-\dot K=-\dot q\ln2\).
See [cap_firstLaw_exact](../../../Lean/Thermodynamics/CapFirstLaw.lean)
with \(-\log p_*=\log4-\log r\), and
[uniform_word_transfer](../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean).
These are derivatives on the probability simplex. Changing the prior
history while preserving eligibility leaves the ideal conditional
probabilities unchanged.

## The finite comparison

Use all eight unlaunched Weave and [six Arc preparations](../unison/round_screen/law.py),
including the three L3 launches. The L0 run has no matching row. Each
gate contributes once, including on the last active write.

| Law | C, A, B, D counts | D's far, retained, received | Empirical K | K via C changes | Empirical stock gap |
|---|---|---|---:|---:|---:|
| Weave | 163, 152, 131, 136 | 315, 131, 136 | 0.3752 | 0.3883 | 0.00349 |
| Arc | 561, 567, 497, 567 | 1128, 497, 567 | 0.3567 | 0.3548 | 0.00148 |

All information units are nats. Against equal thirds for D and an even
far split, the fair rule gains **50.91** and **151.27** log likelihood
units respectively. Against 60% far with both splits even it gains
**2.15** and **31.77**. The Weave data still admit the latter bias.
The JSON includes opposite biases and controls changing only the
probability of receiving on a side.

| Law | Far probability | C given far | D given near |
|---|---|---|---|
| Weave | 0.457–0.624 | 0.406–0.628 | 0.389–0.629 |
| Arc | 0.469–0.560 | 0.436–0.559 | 0.469–0.596 |

Ranges are rounded outwards. For each of these six streams with x
successes in n opportunities, retain a constant conditional chance p if

\[
 \frac{\mathrm B(x+1/2,n-x+1/2)}
      {\mathrm B(1/2,1/2)\,p^x(1-p)^{n-x}} \le 120 .
\]

Under p this mixture likelihood ratio is a nonnegative martingale for
interior p. Eligibility is known before the split being tested. Ville's
bound and a union bound give at least 95% simultaneous coverage for
this fixed menu through adaptive stops under independent preparations.
The analysis is retrospective. The bound does not protect searches
over other menus.

## Where the implication stops

Omit D's incoming comparison and keep only whether D received. The
same joint seats now have multiplicities 3 and 1. Thus the very same
law saturates different budgets for different readers. The observations
above concern a specified coarse record. They give no unique area and
no recovery estimate for the full quantum collar.

The next comparison needs a matched family of balls at fixed proper
volume and an independent rim measurement satisfying
\(\dot K=\eta\dot A\) for the same changes with one calibrated \(\eta\).
A constant area assigned to each contact cannot register a nonzero
contrast. See [fixed-volume stationarity](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
and [two_stock_area_interval](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean).
Neither agreement nor the [reference-relative A3 result](CONSENSUS.md)
establishes that calibration, a stress reading or the ten-frame comparison
at one event. No curvature response is inferred here.
