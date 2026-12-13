# Can the pair move with no extra balances or counters?

**Yes for one isolated opening.** Observer 0 can recover the original exchange sign on every launch even after both reports arrive from distant holders. The three-holder operation keeps a lone pair adjacent by construction. The same move fails a separate [energy test](WINDING.md) and permits [a pair to leave a prepared nine](../pivot_nine/README.md).

[Operation](../pivot_gate/README.md) · [Gauge premises](../pivot_current/README.md) · [Release](release.py) · [Readout](experiment.py) · [Receipt](result.json) · [Tests](test_release.py) · [Stationary alternative](../pivot_static/README.md)

## One change after the original opening

Let a holder with one single compare two neighbours. If one has a single and the other a vacancy, keep the two choices of occupied neighbour coherent. The middle stock returns unchanged. The label at the moving end travels with both electric updates.

On the active alternatives use T = (I+iS)/(1+i), with S the whole outer exchange. From left to right its two oriented links change by q(right)−q(left). Two consecutive offers give S. All other triples are fixed. The [circuit](../pivot_gate/circuit.py) temporarily holds one local yes-or-no answer, performs three pair operations and clears the answer. It requires coherent control and an ordered reservation. No centre charge counter, energy reserve, permanent mark or new material label enters. The [registered rule](../../SPEC.md) remains separate.

In the class of pairwise load-preserving moves that only swap a single and a vacancy on their own contact, an unconditional nonzero amplitude to move from the middle to the right of (single, single, vacancy) immediately creates a gap. On a three-site path there is only that route to the gap in one visit. Preserving adjacency at every completed visit while allowing a change of occupied edge requires additional information or a compound operation. A pivot suffices for that restricted question. Preserving adjacency is a stronger choice than preserving a detectable excitation.

## The release

Use the Level 1 graph from release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [source reader](../work/source_check.py) checks the graph. The observations below are predictions on fresh preparations. Only contacts and priorities come from the archive.

* Hold the three compensating colours at 12, 19 and 45. Each contributes one electric third on its first shortest path in lexicographic order to 0. Hold those leaves fixed. Start a double at 0 and vacancies elsewhere.
* Use the [native strict opening](../../../reciprocal_seam/electric.py) on 0–4, the first enrolled contact at 0. The collar coin factors out with the same normalized amplitudes for both orders. The sign remains coherent. A separate control reverses that sign. No strict repair is repeated in flight.
* Offer all 178 triples of the 77 active holders and 102 active contacts. For each triple sort its two links by their positions in the enrolled list. Order triples by later position, then earlier position, then holder identifiers. Each holder counts completed local lists and agrees on a stop after the same number. This ordering and the repeated lists are supplied. No chart time is inferred.
* Use separate launches for electric readings and the sign test. For the latter identify the occupied edge without recording the order of its labels. Compare idle against the booked exchange J of both singles on that edge, including its flux change. The odd outcome projects with (I−J)/2. The two holders send their comparison to 0. Far means both lie at graph distance at least three from 0. The joint test counts all launches.

## What is exact

On this isolated preparation the support is one occupied edge at each completed pivot. The exchange J commutes with the switched move S on that support. To see this, call the consecutive holders L, M, R. For a lower at L and upper at M, exchanging first moves the lower L→M and the pivot then moves the upper. Pivoting first moves the lower L→M→R and exchanging moves it back R→M. Opposite link updates cancel. With the lower at M the same comparison cancels M→L→M. The two operators also agree on inactive triples. The proof retains arbitrary initial fields, including circulations.

Thus the launch sign is an exact invariant of every sequence of bare pivots. Equality of the distance distributions for the two launch signs is a separate question. In the six-list calculation the reported distance probabilities agree to the printed precision. The sign proof concerns the joint detector and survives arbitrary contact order. It uses no demand that the records from a single charged seat reveal the sign.

## What the controls distinguish

| At the sixth stop | Both far | Odd | Both far and odd | Mean electric work |
|---|---:|---:|---:|---:|
| Bare pivot | .530259 | 1 | .530259 | 2.870168 |
| Reverse launch sign | .530259 | 0 | 0 | 2.870168 |
| Whole exchange at each offer | 0 | 1 | 0 | 1.416667 |
| Electric phase after each list | .521219 | .987893 | .517058 | 2.941984 |
| Only equal electric prices | 0 | .754774 | 0 | 1.416667 |
| Only equal prices, open 0–3 | .099244 | .616939 | .049622 | 1.083333 |

The bare far probabilities at stops one to five are .015625, .124512, .261108, .403962 and .463721. The phase is exp(−i Σ f²/108) once per list. The price condition compares f²+g² before and after the whole switch. It can distinguish the two orders of the weak labels. It also [blocks four protected inputs](../pivot_gate/GUARD.md) from the original zero-link launch. The 0–3 control uses a different starting field on its opening edge. The refusal to travel is preparation dependent.

The sparse calculation schedules each amplitude at its next active offer and keeps every distinct electric history. The byte representation is exact over six lists. A link occurs in at most four triples per list and starts within three of zero after launch. Its magnitude is at most 75, with three further units sufficient for the terminal comparison. The tests compare two lists against literal three-holder circuits, invert both schedules, and check Gauss balance, exchanged signs and the full numerical receipt.

The original [gauge service](../pivot_gate/README.md#the-whole-booked-detector) still works without intervening electric phases. The [current audit](../pivot_current/README.md) states the completeness condition on that service. There is no face dynamics, calibrated elapsed time, source of switching work or derivation of binding here.

Run from the repository root. Omit `--mounted` for the deposited graph.

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot
    .venv/bin/python -B -W error -m "$m.experiment" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_release"
