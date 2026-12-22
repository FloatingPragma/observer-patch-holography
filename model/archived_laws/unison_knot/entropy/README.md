# Can the two signs measure the energy of the crossing?

Observer 0 can detect shared information between homes 12 and 3.
The amount changes when only the detector settings change.
**Any fixed price for the four sign pairs must miss at least one
of four ideal work means by 0.13144 or more.** This tests one candidate
for the source in [G2 and G8](../../REQUIREMENTS.md#gravity).
The bound concerns the calibrated field impulse. The energy cost of the
apparatus remains open.

## 2a · Which comparisons carry information?

This is a retrospective reading of [Knot deliveries](../EVIDENCE.md).
On the complete level-zero sphere, preparation 202612593, take the
second active signs $A$ at 12 and $B$ at 3. Each origin write counts
$\pi/(6\ln3)$ on the reference clock. Observer 0 receives both signs
after settlement. The [reader](read.py) verifies the receipts, paths,
meters and committed rays. It excludes all 48 threshold probes.

| First gain $q$ at 2–3 | Agree / trials | Mutual information in nats | Predicted nats | Fisher two-sided $p$ |
|---|---:|---:|---:|---:|
| −1 | 230 / 384 | 0.02402 | 0.02023 | 0.0000200 |
| 0  | 209 / 384 | 0.00266 | 0 | 0.175 |
| +1 | 163 / 384 | 0.01347 | 0.02023 | 0.00151 |

[Full counts and receipts](read.json). The estimates use cell frequencies
and have finite-sample bias. The tests condition on both observed margins
in each arm. Under independence within each arm and fresh ordinary draws,
the two charged counts of $++$ are independent hypergeometric variables.
The one-sided probability for their difference (minus arm less the plus
arm) to reach $91-54=37$ or more is $8.69\times10^{-8}$.
The direction follows the [original comparison](../CROSS_PLAN.md).
This is a reanalysis of those trials. Exact equality of local marginals
is a prediction. The sample margins fluctuate.

Across all 768 matched [phase reversals at 8](../PAYMENT.md), signs at 9
changed 179 times. Neither sign here changed and the meters were identical.
The pairs reuse draws and add no independent trials.

### What enters the first law?

With the supplied joint Born sampler, rays and clock, the
[conditional prediction](../predict.py) is

$$
P_q(a,b)=(1-b/4-qCab)/4,\qquad C=\sin(5/18)/\sqrt2 .
$$

The plus probabilities are $1/2$ and $3/8$. The neutral sign table
is their product. Thus the sign reference cost $K_0=-\log P_0$ is
additive. With entropy in nats,

$$
\Delta\langle K_0\rangle=0,\qquad
\Delta H=-D(P_q\Vert P_0)=-I_q(A;B).
$$

All the change is the relative entropy remainder. Interchanging the
rows interchanges the charged tables, so both have the same information.
On the full delivered record, the opening load at 3 equals $1+q$.
The charged measures therefore have infinite relative entropy against
the neutral preparation. Neither calculation gives the
[regional first law](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2594).
That needs an independently justified reference with common support,
a physical stress and the radial kernel checked at two radii.

## 2a · Detector control and a bound independent of the price

In the [six-axis trials](../PLAN.md), opening, field meters, appointments,
first signs and both gains at 2–3 agree throughout. The second gain
is +1. The same work meter reads 0.77779 throughout this panel.
Group the raw signs by the dot product of the committed directions.

| Dot product | Agree / trials | Measured nats | Predicted nats |
|---|---:|---:|---:|
| $1$ | 346 / 346 | 0.69179 | 0.69315 |
| $1/\sqrt5$ | 749 / 1,012 | 0.12022 | 0.10363 |
| $-1/\sqrt5$ | 175 / 690 | 0.12711 | 0.10363 |

Here both predicted marginals are uniform. The predicted mean product
equals the dot product. This panel changes the correlation at fixed
field work. The current panel changes both.

For any fixed score $E(a,b)$ define
$\gamma=(E_{++}-E_{+-}-E_{-+}+E_{--})/4$.
At fixed margins the difference of mean scores is $\gamma$ times
the difference of mean products. This extends the
[agreement energy comparison](../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean)
to these margins.

The charged half difference of the score is $-C\gamma$.
The [source-first convention](../PAYMENT.md) requires $1/6$.
The work meters give $0.16582\pm0.01042$ (one standard error).
The matched and negative-dot settings require zero difference but
give $g\gamma$ with $g=1+1/\sqrt5$. Even allowing separate common
offsets for each panel, a maximum error $e$ on these four ideal means
must obey

$$
|1/6+C\gamma|\le e,\quad |g\gamma|\le2e,\qquad
e\ge\frac{g}{6(g+2C)}=0.131444\ldots .
$$

[Lean](Connected.lean) proves the bound given the tables and work
targets. It is structural, independent of the sample estimates.
[Tests](test_entropy.py) attain the bound and evade it by allowing the
score to depend on the panel. That control imports the price by hand.
The exclusion leaves setting-aware measurements, a retained reference
and real apparatus payments open.

## 2b · What would establish a shared source?

The twenty deliveries agree on these records. The joint sampler conditions
12 on 3. This agreement supplies no physical separation or calibrated
overlap of regions. A next test should measure the two work strokes that
set $B=A$ at each value of $A$, subtract the reference strokes and include
reset. The agreement-energy identity then gives the connected cost.
Repeat under a detector rotation with the source held fixed. G8 still
needs a common overlap counted once, ordinary coupling and an independent
prediction for motion or light.

Run from the repository root.

```sh
python -m model.candidate_laws.unison_knot.entropy.read
python -m pytest model/candidate_laws/unison_knot/entropy
(cd Lean && lake env lean -DautoImplicit=false ../model/candidate_laws/unison_knot/entropy/Connected.lean)
```
