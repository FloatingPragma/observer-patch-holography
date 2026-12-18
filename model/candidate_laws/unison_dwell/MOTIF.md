# A four-outcome record on Dwell

**1 and 2b · 18 December 2026.** The delivered load records contain a
finite example of a saturated entropy bound. The two sides can estimate
the trade independently. A geometric area calibration is still open.

## Who reads what

[Eight settled, no-launch trials](motif.json) use the enabled arm of the
[plan](PLAN.md). On L1 receivers 0 and 79 compare the active digest, on
L2 receivers 0 and 319. [Replay](motif.py) checks the two deliveries,
including the lab seals, and verifies the odd writes against the two
reported readings. The seed selects a folder. Only the delivered opening,
appointments and load reports enter the count. This is an exploratory
check following the Arc example at seed 1802. The shared opening and
signs at that seed give one example, even if both kernels are replayed.

Pick centres \(i<j\) meeting each other at their first local comparison.
Their second comparisons are with \(a,b\) respectively, each at that
tip's first comparison. Require opening consent to run and three identical
loads with one unit extra or missing at the fourth home. All choices use
the opening alone. No cut on the later stop or the signs is made. Distinct
selected paths are disjoint since each tip has only one first partner and
its first comparison is its centre's second. These are local counts.
We use no duration conversion.

Call \((i,a)\) inside and \((j,b)\) outside. Keep the two pairs' **output
loads at those terminal contacts**. Within a given background and excess
or gap type this says which one of four homes holds the difference. It
forgets the opening site, the intervening edge record and the meter data.
The two tips' first records and centres' second records need no assumption
of a simultaneous final snapshot. The side names give a partition, not
a physical ball.

For instance the two L1 receivers at seed 1802 report homes
\((22,76,23,21)\) starting at \((2,1,1,1)\). The centres write
\((2,1)\to(1,2)\). The inside pair writes \((1,1)\to(1,1)\) and the
outside pair \((2,1)\to(2,1)\). The three codes 68, 40, 70 in the
[report](motif.json) encode \(27x+9y+3x'+y'\) at the first named end
of each comparison.

## Exact implication and alternatives

The two readings on an edge share the same signal. Their difference
cancels it and has a fresh symmetric continuous error on every edge
([gate](../unison/candidate.py), [split](../chime/sphere.py)).
[Dwell](law.py) starts with the bits clear and leaves this comparison
unchanged. Under the ideal law every odd write is fair, also for a gap.
The replay rejects unresolved ties. No statistical claim of exact
fairness follows from the small sample alone.

* **Central opening.** Either centre initially holds the difference.
  The central comparison chooses its side fairly. Exactly one terminal
  comparison is odd and places the difference fairly within that side.
  The four joint outputs therefore have probabilities \(1/4\).
* **Tip opening.** The central loads agree. The side of the opening tip
  gets the only odd terminal comparison. Either placement on that side
  is fair.

Let \(p\) be the probability the inside terminal pair is active. The
three inside records have probabilities \(1-p,p/2,p/2\). Their numbers
of possible outside completions in the four-output reference alphabet
are \(d=(2,1,1)\). Thus in nats, with binary entropy \(h\),

\[
 S=h(p)+p\ln2,\qquad K=E\ln d=(1-p)\ln2,\qquad
 S+K=\ln4-D_{\rm KL}(\mathrm{Ber}(p)\Vert\mathrm{Ber}(1/2)).
\]

This realizes [the finite record bound](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(\(\mathrm{prop:finite\text{-}record\text{-}bound}\)) on this projection.
Central openings saturate it. There \(S'=\ln2=-K'\). At finite changes
from the central reference \(K_0-K=\Delta S+D_{\rm KL}\). For example
\(p=3/4\) raises \(S\) by 0.04247 nats and reduces \(K\) by 0.17329 nats.

Each tip class is an allowed conditional preparation. Moving the same
initial difference to a tip preserves initial consent and total load.
Mixing central and inside-tip openings equally gives \(p=3/4\), using
the outside tip gives \(1/4\). These are calculated conditional mixtures
over recorded opening classes. No experiments biased the central sign or
intervened on a matched sphere. One must discard the class label when
taking the terminal entropy. Averaging the class entropies would give
another quantity.

## Observable check and controls

The outside observer counts whether its terminal comparison changed
either load. It changes with probability \((1-p)/2\), hence
\(\widehat K=2\ln2\) times that frequency. The table pools only the
normalized placement and transfer events across backgrounds and levels.
Errors are one standard deviation predicted by the fair law, conditional
on openings. Independence uses distinct edge errors across the disjoint
paths and independent runs.

| Opening | Paths | Destinations \(i,a,j,b\) | Inside changes | Outside changes | Predicted \(K\) | Outside estimate |
|---|---:|---|---:|---:|---:|---:|
| Central | 17 | 3, 7, 3, 4 | 7 | 4 | 0.3466 | 0.3262 ± 0.1456 |
| Inside tip | 14 | 10, 4, 0, 0 | 10 | 0 | 0 | 0 |
| Outside tip | 8 | 0, 0, 3, 5 | 0 | 3 | 0.6931 | 0.5199 ± 0.2451 |

A frozen odd write would predict zero terminal changes. The central
sample alone records eleven. Its inside side was active 10 of 17 times
(two-sided fair binomial tail 0.629). These data resolve transfers but
have weak precision for the slope. The three reweighted estimates in
the JSON reuse these same samples.

**Remove one outcome.** Hide which outside home holds the difference.
The joint alphabet then has three records, each with one completion.
\(K=0\) everywhere and at the central opening the unused capacity is
\(\ln3-1.5\ln2=0.05889\) nats. The projection matters. The [tests](test_motif.py)
also enumerate all eight sign combinations on all four allowed
background changes, all four start sites and both terminal orders with
the actual load gate. A changed lab bit fails the delivery check.

**Gravity remains conditional.** The physical bridge would identify
\(\Delta K=\eta\Delta A\) using an independently calibrated transverse
area at equal proper volume, with errors, and identify the same
preparation's source weighting. Neither the choice of sides nor the
outside change count measures that area. The calculation establishes
no such identity for the full journal, physical stress, or inferred
gravity.

## Reproduce

From the repository root, use an unused packet directory or skip the
first command for existing packets. The generator also creates the
disabled comparison arm, which this count excludes.

~~~sh
python -m model.candidate_laws.unison_dwell.law /tmp/dwell-replay
python -m model.candidate_laws.unison_dwell.motif /tmp/dwell-replay
python -m unittest model.candidate_laws.unison_dwell.test_motif
~~~
