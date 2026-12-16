# Reversing the tour costs one period

**Observer 2684 sees the first confirmed return after nine intervals in one direction and twelve in the other.** Both tours use each directed leg exactly once. Their difference measures the delay of turning at the hub. Assigning fixed travel times to the legs and a fixed delay to each station cannot reproduce it.

[Calculation](branch_clock.py) · [Flags and rates](branch_clock.json) · [Independent three-flag test](test_branch_clock.py) · [Path echoes](priority_echo.md)

## 1 · A neutral junction with unequal electric prices

At the [Level 4 registration](../rest_reference/step.py) isolate the three enrolled contacts of 2678. In priority order the leaves are A = 2684 (16), B = 2679 (19), C = 2645 (20). These simulated follow-ups use release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. This is a separate four-holder preparation. In the [wide path](wide_push.md) only A and B contact this hub.

Place 5 at the hub and colours 3,1,1 on A,B,C. Hold the exterior empty with zero flux. Read each link outward at the hub. All three readings are −1 in charge thirds, summing to −3. When the lower reaches a leaf its link reads +3. Hence the [electric generator](../../SPEC.md#the-local-comparison) takes the two values \(3/108,11/108\).

Even allowing compensation at the leaves, let \(e_i\) be any three initial readings. The hub has no fourth port, so \(\sum e_i=-3\). For each of the three possible transfers of 5 the corresponding squared reading increases by \(8e_i+16\). Summing these alternative changes gives **24**. At least one change is at least eight, with equality for the maximum only at all −1. Equal prices on every transfer would require all −2, leaving an unsupplied +3 exterior contribution at the hub.

## 2a · Record a single travelling colour

Repeat ABC with one continuing write per participant per contact, including waits. After each turn the active leaf records whether it has 3, preserving coherence within each answer. This is a supplied monitoring operation. The unique 3 starts at a known leaf, so each yes or no fixes its next position given its previous one. The lower remains free. No flag controls the next gate. Keep every attempt and compare the records afterwards.

| Order of leaves | Writes when 3 moves | First elapsed intervals | Joint probability |
|---|---|---:|---:|
| A B C A | 1, 2, 5, 6, 9, 10 | 9 | .015611026 |
| A C B A | 1, 3, 6, 8, 11, 13 | 12 | .001951262 |

Elapsed time starts at A's first contact. Equivalently, use fresh copies per row and ask just for 3 on the three arriving leaves at writes 2,6,10 or 3,8,13. Each transfer is required at the first available opportunity, so these three yes answers force the same history. The independent test propagates the two-letter blocks, checks the absences before each arrival and obtains both rates. Reading the entire word after every turn instead gives .015609164 and .001951727. Such extra monitoring can change the probabilities.

For a marker hop the probability on each spectator word is either \(1/2\) or
\[
 p=\left(g\sin(\omega)/\omega\right)^2,\quad
 g=\pi/4,\qquad \omega^2=g^2+(1/27)^2 .
\]
Here \(1/2\ge p>.498\) by decreasing sinc and \(\sin\omega\ge\sin g\). For a forced hop, different incoming words reach distinct outgoing words, so the bound holds on superpositions. A forced stay has probability at least half. Other contacts preserve the norm. The first tour needs six hops. The reverse also needs three stays at the hub. Thus their probabilities exceed .0152 and .0019. With ideal flags and independent repeats, 1,600 trials of the common programme suffice for better than 95% probability of seeing both histories by a union bound. These are calculated rates and a sampling target.

## 2b · What the clock difference rules out

The two intermediate leaves each keep the marker for one period before it can turn back. At the hub the next service is one interval later in cyclic order and two later in reverse order. Starting instead with the 3 at B or C leaves **nine versus twelve** on the starting observer's clock. Even with unequal positive durations for the three gaps repeated each cycle, the three hub waits together span one period forward and two in reverse. The tours take three and four full periods respectively. A common clock origin cancels.

Any fixed additive cost per directed edge, plus fixed costs per station visit or per arrival and departure port separately, gives equal totals. Fitting both observed totals this way costs at least 1.5 writes in maximum error. The hub wait depends jointly on the incoming and outgoing ports. Its recorded service order predicts the difference exactly. The star has no spatial loop. This comparison tests which waits a relay ruler must include, with no identification of the tag as light, elapsed writes as proper seconds or the delay as curvature. No concurrent transverse field was used.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.branch_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_branch_clock"
~~~
