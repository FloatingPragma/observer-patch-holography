# Can an outward step pay the observers?

**Yes.** On the same 12–13 comparison, moving a vacancy one contact
farther from a double can cost one unit or return one unit. Even with
the same two starting prices and local tick counts, the probability
that observer 13 next answers ready changes by 0.02544. The prior
signed reading of the contact predicts which way it changes.

This is a finite conditional calculation on [Duet](../SPEC.md) at L0.
The [code](field.py) checks positive branches of the ordinary free
lottery against the [receipt](field.json). From the repository root run
`python -m model.candidate_laws.duet.openwave.field`. No frequencies
were sampled. The branches can be rare.

## 2a · What the two homes measure

Give every home reserve $Q=19$ and hand $e_4$ (indices 0 through 4).
Put a vacancy at 0, a double at 6 and single loads elsewhere. All
signed edge readings start at zero. Repeat with the two loads reversed.
Count a ready answer as one tick at its home. Match the two copies
of each shared comparison and count its work once. The work paid is

$$
W=\sum_{\rm participants}(Q_{\rm before}-Q_{\rm after}).
$$

The prices are in the local reports. This meter needs neither a sum
of edge squares nor the noisy hand-energy outcome. A successful odd
exchange with gain $f=\pm1$ at the lower address costs
$(e+f)^2-e^2=1+2ef$ on that edge. The two load costs just trade places.

**First comparison.** Follow the vacancy through 0–1–2–9–18 and back,
keeping the double at 6. Contact distance from 6 goes from 1 to 5 and
back. Each outward exchange costs one, each retraced exchange returns
one. All prices and signed edges return to their opening values. This
reversibility concerns the payments. The detector records and local
ticks remain.

**Control for history.** Two other allowed paths end with the vacancy
at 12, three contacts from 6. All faces are already stable in both.
Keep the following additional records to match prices and clocks.

* After 0–4–7–17–12, retain a quiet load comparison on 13–14 with
  setting 0. Retain half-unit payments from 11 to 12 and back, then
  from 14 to 13 and back.
* After 0–1–2–9–18–13–12, retain two half-unit payments from 11 to
  12 and one from 14 to 13.

End each preparation with a joint 12–13 load comparison that leaves
both loads in place. At this shared event each has four ready ticks.
Their prices are 17 and 19. The code retains all-ready branches with
native work answer 3 and phase answer 4 wherever those detectors fire.
It checks positive probabilities. No observer chooses the schedule or
forces a detector outcome.

**Prediction after that event.** Score a hit if the next question at
each home is the same successful outward exchange from 12 to 13.
Count every other first question, including a wait, as a miss. Accept
all subsequent work and phase outcomes. The contact distance of 13
from the reference home 6 is four.

| Path to 12 | Incoming edge $e$ | Work on hit | Price arriving at 13 | Next ready probability at 13 given hit |
| --- | ---: | ---: | ---: | ---: |
| Four moves | 0 | +1 | 16.5 | 0.419948634 |
| Six moves | −1 | −1 | 17.5 | 0.394505232 |

Reversing the two opening loads reverses $e$ and $f$ and preserves
every payment and probability. Swapping the signs of a pair together
does not test attraction against repulsion.

The union of questions touching either home has proposal weight
$T=0.75(5/30)+0.25(4/12)=5/24$. Only one oriented load offer gives the
hit. Both hands are upper doublets, so readiness is scalar. The hit
probability for **either** history is exactly

$$
\frac{0.65/60}{T}\exp[-\beta(36-2\gamma)]\approx0.007602658336 .
$$

On a hit the travelling hand reaches 13 in the same upper sector.
The receiving-single detectors act at 12. On 13's first question
afterwards the ready probability is $\exp[-\beta(Q_{13}-\gamma)]$,
whatever the question. The ratio between the two rows is $e^\beta$.
Unrelated proposals between these questions cannot alter either
prediction. The code checks the formulas within $10^{-12}$ before
rounding. These probabilities condition on local records through the
shared hold. They require no future condition on the partner at 6.

## 1 · Why the least cost is linear

Let $D$ be the signed contact incidence matrix and $a$ the loads.
The ledger gives $De=a-a_{\rm opening}$. Before strict cancellation
the net work over all comparisons equals $\sum e^2$, since the two
load deviations retain their costs. If the two current deviations are
$d$ contacts apart, let $\phi$ be distance from the current vacancy.
Its change across one edge is at most one. The opening pair was adjacent.
Hence

$$
\sum e^2 \ \ge\ \sum |e| \ \ge\ \phi^TDe \ \ge\ d-1 .
$$

The first step uses integrality. The outward records attain equality
for every $d=1,\ldots,5$. This is the minimum over histories at each
contact separation. The matched controls rule out a unique incremental
price determined by the two current locations alone.

For a single displaced end the divergence is a unit difference between
its opening and current addresses. At displacement $k$ the minimum
over integer flows is $k$ by the same bound and a shortest path.
Allowing real flows gives a different answer.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Real minimum | 0 | 19/30 | 9/10 | 16/15 | 17/15 | 7/6 |

The code verifies $(DD^T)G=I-J/20$ with rational arithmetic, where $J$
is all ones. For neutral $b$, $D^TG b$ is perpendicular to every
divergence-free addition. Its squared norm $b^TG b$ gives the table.
This repeats the argument of [Coulomb's law in one cell](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1473)
and [`thomson_minimum`](../../../../Lean/Screen/DiscreteCoulombGreen.lean#L619)
on **20 homes**. The paper's matrix uses 12 ports. The direct bill here includes
circulation. A later [measurement on two free pairs](calorimeter/README.md)
recovers the 20-home real minimum by subtracting the work in closed
turns. That comparison uses final signed face reports as well as
the total bill. Independent range and strength remain open.

## 2b · What remains after the pair disappears?

Move the opening partner to 12 and take the same two paths, ending
each with strict cancellation. All loads are now single. Two units of
load cost were freed. Adding those two to the net debits gives residual
edge costs **4 and 6**. Both have maximum absolute pentagon contrast
two. Neither releases another unit. With the partner back at 6, the
detour 0–1–5–15–6 leaves contrast four. One successful face 5 comparison
returns three units to home 0, leaving the same cost one as direct
cancellation.

On any all-single history the only changes of signed edges are releases.
Each lowers their nonnegative integer cost by at least one. Finite
total resources bound every price, hence give a uniform positive lower
bound on all-ready probability for each proposed face. An unstable
configuration therefore reaches a release almost surely. Eventually
all signed-edge reports freeze. Quiet turns and price transfers may
continue. The settled signed edges alone cannot carry a sustained
travelling wave. Transient releases and other record channels remain
separate possibilities.

## What the four readings still require

* **OW-20 and OW-23.** The source here measures change from opening
  loads. A calibrated electric charge, radial flux and far-field $1/r$
  test with independently predicted strength are open. A scale test
  needs the same interaction and charge convention at two calibrated
  scales and a third prediction, including the onset from the lightest
  charged excitation. Path history already changes the payment at fixed
  contact, so a change of payment alone cannot establish running.
* **OW-22.** Contact count is supplied by the comparison graph. The
  work unit and distance have no GeV or fm calibration. Identify
  conjugate colour responses, measure reversible work at independently
  reconstructed ranges and test screening and pair creation before
  comparing with the Cornell slope near 1 GeV/fm.
* **OW-29.** [One action and one motion](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
  assumes paired field evolution. [`energy_conserved`](../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L266)
  requires the Ampère update. A pentagon paying its surplus does not
  establish those hypotheses. Follow both transverse polarizations
  and the paired field at separated listeners, predicting dispersion
  and travel at the calibrated limiting speed at a third listener.

These calculations use participant reports and assume access to the
matched histories for a joint comparison. No journal delivery time
was measured. Shared contacts fix comparisons and local order. They
supply no simultaneous distant positions or elapsed time in a
reconstructed metric.

The [source and probe comparison](DEFLECTION.md) uses a face to
change a second sign's motion without the source traversing either
probe edge. A [change of route](EQUAL_RANGE.md) changes the work at
fixed contact range. Both compare actual moves at the probe.
