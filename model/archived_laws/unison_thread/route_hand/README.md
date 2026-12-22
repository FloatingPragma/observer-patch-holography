# What a later hand reading says about a return

**2a · On 829 out-and-back crossings, later recorded signs favour a link that changes between crossings.** The test keeps the local pulses and the elapsed hand rotation fixed when it changes the return link. On 27 longer circuits the same comparison is inconclusive. These are conditional predictions of the calibrated Thread instrument. They do not identify a spatial field, a physical travel time or spacetime curvature.

[Plan](PLAN.md) · [Sign receipts](receipts.json) · [Results by start](results.json) · [Tests](test_route.py) · [Separating direct gain from the history of ring forces](SOURCE.md)

## Which records can be compared?

**1 · 2b.** Take the three ordinary L3 [Compass](../compass/README.md) starts 1573001–3, all eight ordinary [L2](../one_write/ORDINARY.md) starts 1632001–8 and the ordinary [L3](../one_write/LARGE.md) start 1643001. These are complete archived settlements. At final delivery the first and last homes can compare the whole active record. In the 1643001 family we also check the copies at 397 and 440. These records include comparisons imported from other homes. One home need not have known the settings at the time of its first sign.

Start a hand at each opening vacancy or double. [Follow both contact words](collect.py) through the ordered local appointments. A changed split of an odd total exchanges hands. Opposite charges cancel without that exchange. Follow any subsequent exchanges in the same write up to the first changed final single, where [Thread](../law.py) actually reads the hand. Invert the path independently from that sign, rejecting any earlier read. A meeting with a like load makes individual charge identity ambiguous even though the law still specifies which hand continues. A hand lineage does not establish a persisting massive particle.

Of 1,964 releases by active write 75, 856 had returned to a previously visited home before cancellation. Keep the first such circuit on each trajectory. Homes on that circuit are distinct before the return. There was no selected circuit completed within a single write. The cut at 75 applies to quantitative forecasts, including any travel after reunion. The longer lineages below are traced with exact contact words.

## Predict the first actual sign

**2a.** Supply the common calibration of the [port operators](../../chime/ports.py), [two-frequency hand](../../unison_spindle/law.py), [connection](../../unison_loom/connection.py) and [analyser](../../unison_weave/law.py). The local active write advances the [reference clock](../../unison/versions.py) by $\pi/(6\log 3)$. The free phases have magnitudes $0$, $\pi/6$ and $(3+\sqrt 5)\pi/12$ with the sign in the forward unitary negative. A transfer adds no extra free turn. The reading uses no clock built from scheduler rank.

Condition on the opening loads, ordered contacts, opening meter pairs and measured load changes. From the prepared column $(e_0+e_3)/\sqrt 2$, apply a free turn each write, a local pulse at **every** encounter and the oriented link on each exchange. Link updates use the delivered load gains and ring products reconstructed from earlier openings. Given the resulting response column $v$, the chance of a positive sign at even home $j$ is $|v_0+v_3|^2/2$. At odd $j$ it is $|v_0-i v_3|^2/2$. The [forecast](forecast.py) takes neither sign outcomes, random tags nor simulator columns as input.

Each comparison changes one element of the conditional forecast and keeps the same measured itinerary.

* **Inverse return.** For the selected directed links $U_1,\ldots,U_m$, replace only $U_m$ by $(U_{m-1}\cdots U_1)^\dagger$. The bare link product closes. Keep all intervening pulses and the free rotation, and preserve all earlier and later settings. On $A\to B\to A$ this uses the inverse of the **earlier** link instead of the inverse at return. It tests a specific prescription for the last crossing. It leaves open other fits, including a different calibration of the local pulse.
* **Stopped turn.** Suppress the free advance on writes after departure through the return, inclusive of the return write. No contact pulse or link changes.
* **Mixed.** Erase the relative phase between the triplet and doublet at reunion. All later gates preserve the two blocks, so the probability becomes $(|v_0|^2+|v_3|^2)/2$. This tests coherence of two components on a single trajectory. Alternative histories never interfere in this experiment.

| First circuit | Signs | Positive | Predicted | Log advantage over inverse return | Over stopped turn | Over mixed |
|---|---:|---:|---:|---:|---:|---:|
| Out and back | 829 | 175 | 174.62 | 17.82 | 97.16 | 69.37 |
| Longer | 27 | 5 | 6.73 | −0.57 | 3.18 | 0.06 |
| Out and back, no like meeting | 294 | 65 | 62.33 | 6.63 | 26.80 | 19.41 |
| Longer, no like meeting | 11 | 2 | 2.30 | −1.81 | −0.54 | 0.08 |

The first two rows use the six planned comparisons with threshold $\log 600=6.397$. The two subsets are descriptive. Each of the twelve starts individually favours the changing link on reversals. None clears the inverse-return threshold by itself. The longer circuits span more than one write, so even a resolved difference there would mix spatial and temporal effects.

### Scope of the comparison

For a fixed unitary rechart $G_i$ at each home the link becomes $G_j U_{ij}G_i^\dagger$. Successive factors cancel at shared homes. The replacement link therefore transforms exactly as the original when the path closes. Probabilities are unchanged when all preparations, projectors and local gates are carried along. This is the column convention for the cancellation underlying [holonomy_rechart_conjugate](../../../../Lean/Screen/HolonomyInterference.lean). We compare different writes using a fixed frame at each home. Time-dependent recharting would need a corresponding comparison between frames at different writes.

The [consensus paper](../../../../paper/reality_as_consensus_protocol.tex), theorem “A loop has to close”, concerns consistent entries around a fixed comparison graph. Necessity of the identity product there uses a free action. The measured signs here sample an evolving connection. Replacing one crossing in a forecast does not solve for another global connection or test the paper's agreement theorem. Temporal sensitivity of a carried hand gives no independent transverse ruler, physical gauge propagation or gravitational coupling.

### Error and selection checks

[One reader](../turnaround/forecast.py) builds the contact matrices with the Loom series exponential and propagates the detector backwards. The [other](forecast.py) rebuilds the signed paths with [independent contact logic](../passage/audit.py) and applies the Mesh eigenvalue update forwards. All 856 rows agree to within $3.68\times10^{-9}$ in positive probability. Agreement is a numerical cross-check. The two readers share the calibration and supplied law.

For each recorded sign take its native probability $p$ and the competitor's $q$. The [score](score.py) sums $\log[(p-\epsilon)/(q+\epsilon)]$, with $\epsilon=10^{-7}+10^{-12}$ allowing for numerical differences and stored rounding. The margin is an assumption on numerical error. It lacks an interval proof. Under a specified competing forecast, conditional independence of the disjoint sign draws given the settings makes the unpadded likelihood ratio have expectation at most one. Hand signs do not steer later appointments. The padded ratio is no larger if the margin covers the probabilities. Markov's bound and a union over six comparisons give nominal error at most $6/600$. The study is retrospective on previously used archives. This number excludes prior analyses and model selection across the project.

For a separate count check convolve the native Bernoulli forecasts. Double the smaller inclusive tail, adding $2n\epsilon$ by coupling the individual draws and allowing floating rounding. The clipped results are 1.00 and 0.564 for the first two rows. A compatible count alone would not discriminate the forecasts.

## The return to 397

The [meter controls](../one_write/FORK.md) share draws and contribute no extra signs to the pooled scores. Trace the hand from opening vacancy 448. It has already met like loads on writes 2, 26 and 44. After close 53 it leaves 397 for 394 and 441. On 55 the long path continues via 443, 440, 392, 395 and 394. The short path comes directly to 394. Both end at 397. **At 55 the instrument there reads no sign.** Under the changed meter, 397 has identical versions through 55 on both itineraries. The imported contact word on 56 separates them.

| Preparation | Transfers during 54–55 | First actual sign on this lineage | Hypothetical positive chance at 397 on 55 | Trace distance from meter only |
|---|---:|---|---:|---:|
| Ordinary | 8 | + at 1013 on 249 | 0.26837 | 0.14966 |
| Changed meter only | 8 | + at 1013 on 249 | 0.24662 | 0 |
| Also reverse 394–441 | 4 | − at 7 on 191 | 0.02009 | 0.90382 |
| Also reverse 440–392 | 4 | − at 7 on 191 | 0.02009 | 0.90382 |

The signs occur at different detectors and different local writes after many further exchanges. They are no paired reading of a common analyser. The last two columns describe only the potential sensitivity of **additional apparatus**. With normalized response vectors $v,w$ at 55, the best possible equal-prior success probability for an arbitrary binary analyser is $(1+D)/2$, where $D=\sqrt{1-|v^\dagger w|^2}$. Indeed the difference of the rank-one projectors has eigenvalues $\pm D$ on their span. Selecting the positive eigenspace achieves the bound. For meter only versus short that ceiling is 95.19%. The fixed odd-site analyser would give just $(1+|0.24662-0.02009|)/2=61.33\%$. Neither analyser was applied at reunion. All forecasts for this table stop at 55.

## Reproduce from delivered records

[Extraction](read.py) checks the four manifest hashes, full case files and seals. See the [Compass](../compass/REPLAY.md) and [one-write](../one_write/REPLAY.md) archive descriptions. Each ordinary receipt row gives origin, opening load minus one, like-meeting flag, release write and home, actual sign, first and last circuit writes, number of legs, four positive probabilities in table order starting with native, maximum reader discrepancy and the ordered departure homes. Append the first to close the circuit. The fork records give the release triple and each encounter on 54–55 as write, edge, home, peer, two slots and both words. The comparison triple gives distance, meter-only probability and comparison probability.

From the repository root, the first two checks need only the compact records in the checkout. The final check uses the four complete archives under a common directory. No command settles a new sphere.

```sh
p=model.candidate_laws.unison_thread.route_hand
d=model/candidate_laws/unison_thread/route_hand
python -m "$p.score" | cmp - "$d/results.json"
python -m pytest -q "$d"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.read" ../runs | cmp - "$d/receipts.json"
```

The last byte comparison assumes the original numerical platform. On another platform require exact agreement of provenance, routes and signs, then compare probabilities and distances within the stated margin.
