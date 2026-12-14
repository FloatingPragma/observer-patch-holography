# Can a boundary survey see the change in the 27-label record?

**Two first transmissions and their echoes can remain exactly unchanged while the entropy slope changes.** On a second pair of releases even an arbitrary local intervention followed by one remote measurement cannot tell the arms apart through count three. At count four a single new transmission predicts the held interior response. Its strength changes in the opposite direction to the area required at fixed proper volume.

[Rates](edge_survey.json) · [Calculation](edge_survey.py) · [Exact checks](test_edge_survey.py) · [Triple calibration](edge_calibration.md)

## 2a · The same two receivers, two launch times

Keep the [Level 4 bridges](shared_relays.md) 291–290–481–483–480 with the same fixed exterior. The receipt pins the archive, manifest and preceding experiment. These are supplied follow-ups on all three colours. A visits links 1,3 and B visits 2,4. The region is 481–483–480 at the A origin. Each holder counts continuing records from release. Each stop uses fresh copies. No selection on successful delivery enters the rates.

* At age 0 send 481→480. At age 1 after undisturbed A send 480→481 on other copies. Use the [twelve-ray tag and uniform blank](first_replies.md) with gain C equal to 3/2 times the match difference after two visits. For radar, have the receiver register a hit, wait one visit and send a tag or blank back. Use the [four-setting double difference](live_echo.md) in joint hit and final match per attempt. The first possible echo is five elapsed counts from sending, including that wait.
* To test the initial readings independently, **wait two visits before sending** 481→480, leaving all prior contacts untouched. Call the first gain at count four C₂.
* On other copies retain the sender's colour. Put phase i or −i on the first colour at the original send times. At a selected stop take the remote probability for that colour with i minus the one with −i. Call the forward contrast at count four S₄. Alignment and the phase port are supplied.

Use the [original two arms and unread mark](edge_calibration.md#2a--one-history-at-the-end-of-the-guide). Up and down are the small perturbations of the 27-label reference below. H′ is the entropy derivative per unit admixture into that same reference, measured separately from the triple outcomes.

| Preparation | Initial forward / reverse C | Forward / reverse echo | C₂ | S₄ | H′ in nats |
|---|---|---|---:|---:|---:|
| Plus | .218750 / .242188 | .015272 / .039388 | .171875 | .250000 | −.024930 |
| Minus | .218750 / .242188 | .015272 / .039388 | .359375 | −.250000 | .132234 |
| Marked | .218750 / .242188 | .015272 / .039388 | .265625 | 0 | .053652 |
| Reference | .213855 / .213855 | .021366 / .031124 | .213855 | .004435 | 0 |
| Up | .213855 / .213855 | .021366 / .031124 | .207780 | .020635 | −.005092 |
| Down | .213855 / .213855 | .021366 / .031124 | .219930 | −.011765 | .005092 |

For any contrast Δ preserving both adjacent odd rates at launch the prediction is

    ΔH′ = (16g/3) ΔC₂,     g = .15716358…

Indeed the calibrated score M has mean 3p₃ + 2p₄ + 2p₄′, where p₄′ is the last-link odd rate after A. B preserves that sign. The [two-contact identity](live_prompt.md) at the new launch gives C₂ = (1+3p₄′)/8 because 480 has no outward gate. This is a single delayed signal with no weighting of reception times. At absolute error ε per hit, the two-arm prediction costs at most 32gε, below .00051 nats at ε=.0001, plus calibration and separate entropy errors.

On both tested directions ΔC₂ = −3ΔS₄/8 as well. This extra prediction depends on the preparations. Replace the relative ±i in the original arms by ±1. The score contrast is still −1 but the signed S₄ contrast becomes −1 instead of +1/2. Thus a universal conversion from this phase response fails.

## Why the first survey cannot distinguish the arms

At launch the plus, minus and marked arms agree after discarding **either** 481 or 480. Unmeasured A leaves 480 idle, so the same holds on discarding 480 at the reverse launch. At either specified send time replacement therefore leaves the entire rest of the experiment identical. This includes every subsequent echo, delay, joint receiver or feedback operation with no prior correlated side information. A coherent phase does distinguish the original pair at count two, giving forward contrasts −.5 and +.5, and zero on the unread mark.

For a harder test, on the last three holders let J swap the endpoints and C₃ act by matrix elements ⟨abc|C₃|bca⟩ = 1. Set

    d = I − 3J + 3i(C₃ − C₃†),      D = I₉ ⊗ d,
    ρ(t) = reference + tD,         t = ±1/10000 for up and down.

This is a supplied unlabelled direction. The check gives zero partial trace on dropping either endpoint and (d+5I)(d+2I)(d−4I)(d−7I)=0. The [reference floor](test_edge_calibration.py) exceeds .014/Z with Z<20. Thus the whole segment is positive, preserves normalization and has the same reset blindness. Direct traces give tr(D M) = −324 and the post-A last-link odd derivative −162.

**Count four is earliest** for one arbitrary trace-preserving operation on an endpoint from release onwards followed by one local measurement at the other, with no intermediate read or retained sender outcome. By contact order only sending at age zero forward or age one reverse can arrive by three. A reverse operation at zero commutes with A. At the relevant launch let Z be the evolved perturbation and pull a pure receiver effect back to that launch as Y. For each pair of input indices a,b form the three-by-three matrix of block contractions tr(Yᵢⱼ† Zₐᵦ) indexed by i,j at the sender. The [test](test_edge_survey.py) checks on all 243 words that each matrix is scalar through count three. Only the trace of each output block can enter, fixed by trace preservation. The undisturbed difference is zero. A single pure ray suffices since D and all turns commute with common colour rotations. The products use small dyadic entries. At count four the exact signed pulse derivatives are +162 forward and −40.5 reverse. Joint endpoint records, measurements at 483 and retained sender outcomes are outside this minimum.

## 2b · Which geometric assignment fails?

The whole up/down line preserves the initial two through channels, every echo after those replacements and the two one-link first tag gains of 1/2. Even the earliest signed phase responses agree both ways. Consequently any volume assigned solely from that initial survey stays constant. If the variations are admissible and this is the relevant proper-volume match, [G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) requires

    η [A′(up) − A′(down)] = 648g / 10000 ≈ .0101842 nats.

An area assigned from the same survey cannot change. Adding only the new forward C₂ with nondecreasing area dependence also fails, since C₂ falls on up. On this rotation-invariant family the first new channel is depolarizing, so the weaker one is the stronger followed by extra output noise. A separate change inferred from phase or from internal records remains possible. The unmeasured copies evolve during the two-count wait. Interpreting their later responses as a survey of the original region needs a physical identification.

The matched quantities are material signal records. Identifying their response times with null flight, or their agreement with a proper-volume match, requires independent calibration of the clocks, geometry and intervening delays. This test establishes neither that proper volume is fixed nor that a physical area or gravity fails to respond.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.edge_survey"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_edge_survey"
~~~
