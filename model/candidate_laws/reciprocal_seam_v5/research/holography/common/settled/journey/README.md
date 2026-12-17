# What stays measurable as one neutral signal moves

**2a · Main result.** On a sharply monitored release through four moving charges, C can predict D's regional entropy derivative by counting flips. The comparison survives every finite pass. On [a release without the intervening marks](QUANTUM.md), two preparations agree in selection frequency, each endpoint population and exchange action. They disagree in entropy. A separately measured current predicts a withheld D detection. Both results refer to the same eight homes.

**2b · Gravity.** The experiment supplies a measured entropy differential and a control for a proposed source. [An independent distance comparison](DISTANCE.md) recovers the integer contact lengths after correcting the electric drift. The [proper-area test](../returns/AREA.md) still requires a transverse or equivalent volume measurement and a reason to associate the same entropy with that region. The experiment redistributes one neutral signal. It supplies neither an increase of total mass nor a measurement of Newton's constant.

[Design and extensions](PLAN.md) · [Proofs](Journey.lean) · [Sharp responses](ordered.json) · [Current test](held.json) · [Source of the records](../returns/README.md#receivers-and-preparation)

## Which readings belong to the archive?

Use the reciprocal seam law, job `20261216-v5-r13952-02`, Level 202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [111-home extract](../returns/sites.json) has SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Add 1600534000 to the following suffixes. The [World audit](../../../../../openwave/world/fork_audit.md) and the [two-ended reader](electric.py) fix the opening and the order of contact. Detector marks, repeated trials, isolation, alternative inputs and auxiliary pulses are prepared follow-ups under the [release law](../../../../../SPEC.md#release-and-detection).

At fork 204, E (733) meets A (730) with a double and a vacancy. On the blank electric branch, E retains a single and A receives the neutral 4. Park E. Service AB, then the final disjoint arms BD and AC. On the registered opening the neutral finishes at one of C, A, B, D with probability $1/4$ each. The archived answer is D. A fresh trial can select the BD branch with probability $x$ and keep both within-arm splits fair. The reference is $x=1/2$. The selection of this primary opening precedes all the trials below.

| Guide seat | 3 | 4 | 5 = C | 6 = A | 7 = B | 8 = D | 9 | 10 |
|---|---|---|---|---|---|---|---|---|
| Home suffix | 550 | 729 | 731 | 730 | 777 | 782 | 783 | 780 |
| Archived final load | 1 | 1 | 0 | 0 | 0 | 1 | 1 | 1 |
| Charge in thirds | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 1 |
| Label inferred by [forward elimination](free.py) | 2 | 1 | 0 | 0 | 0 | 4 | 1 | 2 |

The elimination uses initial local reports, signed increments and the ordered input loads at both ends. Sharp charge comparisons need no distinction between the two positive labels. The seven rightward fields vanish except for $+4$ from 783 to 780. Contact $j$ joins seats $j,j+1$. The three layers visit $(3,9,6),(4,8),(7,5)$. Commuting disjoint visits gives the serial order $3,4,9,8,6,7,5$ for the marked calculation. A pass counts a completed sequence of appointments. Each participant compares local inputs and outputs at identified encounters. Pass number supplies no proper time. For an exit trial, parked contacts 2 and 10 check **only** the interior endpoints 550 and 780 at their own appointments. Exterior 556 holds another neutral and 774 a double. Neither exchanges.

## Why the exterior forecast survives every finite monitored pass

Measure load and charge after each layer. Label by rank the four zero-charge seats in spatial order. Only one carries the neutral single.

1. When a positive passes a zero, the zero retains its rank. The transition law depends on the charge and signed field. It is identical for a neutral single and a vacancy. An encounter of two positives has no effect on the rank.
2. At a contact of two zeros the electric term is common. The isolated exchange at $\pi/4$ replaces the two adjacent rank probabilities by their average. This rule also applies when neither seat actually contains the signal.
3. Consequently any recorded charge history, marginalized over neutral outcomes, has the same likelihood for every launch. Conditional on that history the four probabilities evolve by adjacent averages. The uniform reference is invariant. The fair transfer derivative starts at $(-1,-1,1,1)/2$. Averages preserve weak ordering, zero sum and a strict difference between the extremes. The last two components always sum to a positive number. [`any_trace`](Journey.lean) proves this for every finite list. It supplies no uniform positive lower bound.

Just before the last layer of pass $n$, accept if C,A,B,D all have charge zero. Write $g$ for the probability of acceptance and $p$ for that of acceptance **and** occupation of BD. The guard has positive probability by the histories in which the charges stay put. Its derivative vanishes for any normalized redistribution of the four sharp launches. At the reference $p=g/2$. For the fair transfer $p'>0$ by step 3. The final two arms do not alter the accepted side.

D records one failure symbol or, on acceptance, the pair's incoming total load and D's final load. C records an actual AC flip on a separate preparation with the same guard. The scored exchange action $P$ counts the accepted BD pulse only. Its electric offset is constant there. Thus
$$
 {\cal P}_D=(1-g,g-p,p/2,p/2),\qquad F_{AC}=(g-p)/2,\qquad P=(\pi/4)p.
$$
Here $F_{AC}$ includes the probability of acceptance. Use natural logarithms and binary entropy $h$. The full local entropy $S_D=h(g)+g h(p/g)+p\ln2$ and the unresolved AC completion capacity $C=(g-p)\ln2$ obey
$$
 S_D+C=h(g)+g\ln4-g D_{\rm KL}\bigl(\mathrm{Bern}(p/g)\Vert\mathrm{Bern}(1/2)\bigr).
$$
The capacity counts the two final AC endings of the accepted outside alternative. It does not count every discarded earlier history. At the reference, **for all normalized launch tangents**,
$$
 S'_D=-C'=\ln2\,p'=-2\ln2\,F'_{AC}=(4\ln2/\pi)P'.
$$
Condition on acceptance and this is exactly the [primary finite first-law register](../firstlaw/README.md) with side probability $p/g$. Multiply its differential by $g$ and append the unchanged failure probability. A detector that keeps only the guard and D's final load gives $(\ln3/2)p'$ instead. Comparing which information was retained is essential.

## Numerical checks

| Pass | Acceptance probability | BD slope per attempt | C to A transfer slope |
|---:|---:|---:|---:|
| 1 | .25000373 | .12500186 | .12500186 |
| 4 | .03121447 | .00543814 | .00543867 |
| 16 | .01435942 | .00038806 | .00038806 |
| 64 | .01428571 | .000000194 | .000000194 |

Transferring weight between C and A was invisible to D at the primary. It becomes detectable after release. [The rank calculation](ordered.py) checks every contact on all 280 charge and position words. [Independent propagation](test_field.py) checks all 1,680 coloured words through pass 16. For each of five passes, two detectors and two sides, [simulated counts](ordered.json) use $2^{26}$ attempts per setting, seed 202612171202. At pass four C predicted .00548282 and D returned .00546882. For twenty frequencies the chance that any error exceeds .0004 is at most $40\exp(-2\cdot2^{26}\cdot .0004^2)$. The resulting bound on the difference between forecast and observation is .0024. The proof of the sign at late passes does not rely on resolving it with this many trials.

## Replay

Run from `reverse-engineering-reality`. These commands read the local extract and compare the saved receipts. The Python tests use NumPy, SciPy, python-flint and pytest. The Lean file checks the ordering, range identities, four-cut test and detector algebra. The archive and numerical inputs are checked separately in Python.

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/journey
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
for name in clock electric distance ordered free quantum certify held
do
  .venv/bin/python -B -m "model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.journey.$name"
done
src="$PWD/$d/Journey.lean"
(cd Lean && lake env lean -DwarningAsError=true "$src")
```
