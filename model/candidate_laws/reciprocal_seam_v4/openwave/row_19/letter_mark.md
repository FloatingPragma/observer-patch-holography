# A record on the right changes a price read on the left

**Observers 290 and 291 can measure the change in the conserved colour score caused by a record at 481.** Their result predicts changes in three mean scores for delivering a letter. When all three right holders record their colours, no terminal detector confined to the colours of either half can see the change at any undisturbed stop. A phase comparison by the two left holders still resolves it in three counts.

[Calculation](letter_mark.py) · [Eight recording choices](letter_mark.json) · [Checks on the colour words](test_letter_mark.py) · [Earlier stock test](shared.md)

## 2a · Compare an actual extra record with a free release

Take the [central preparation](../row_26/central_record.md) on 288–291–290–481–483–480, indexed 0–5. This is a simulated follow-up on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior fixed. Use equal-charge colours and subtract their common electric term. Starting from A on 12,34 then B on 01,23,45 each holder counts continuing records including waits. Supply matched releases, a common colour basis, addressed instruments and fresh copies.

Use I/729 − tJ/6, |t| ≤ 1/128. On the six words with one colour 2 among five of colour 1, J mirrors the position of the 2. It vanishes elsewhere. Before release let any subset of 481,483,480 measure their colours, keeping all outcomes. Compare with no such measurement. Pool the answers without undoing the record. This leaves the initial joint colour histogram, every single-holder marginal and all electric readings unchanged.

* **Phase test.** Apply a [signed phase](../row_27/port_pulse.md) ±π/6 to colour 2 at **290** just before release. On separate copies 291 counts colour 2 after ABA. Write S for the plus frequency minus the minus frequency. The pulse has a separate apparatus slot. Let Δ denote marked minus uninterrupted.
* **Independent score.** Without a pulse, use the [three-stop comparison](../row_26/one_visit.md#the-score-without-stationarity). Measure neighbour agreements in the shared random basis on copies stopped after 0, 1 or 3 counts. This recovers Q even after a partial mark breaks stationarity.
* **Passive control.** Without a pulse, ask 288 for colour 2 after ABAB. Call its frequency h. Through count three every single-site colour frequency is unchanged.

| Extra records | Δh | ΔS | ΔQ |
|---|---:|---:|---:|
| 481 only | t/48 | t/12 | −t/3 |
| 483 only | −t/48 | 0 | 0 |
| 480 only | 0 | 0 | 0 |
| All three | 0 | t/12 | −t/3 |

The other choices add the corresponding rows. Thus **ΔQ = −4ΔS** without knowing t or the recording locations in this class. At t = 1/128 a hit error below .00016 on each of the four phase-test frequencies resolves the sign in both nonzero examples. Reversing the preparation reverses the response.

## 1 · Why the probe works

Write Xᵢ for unit entries connecting marker positions i and 5−i in both directions, i = 0,1,2. The change is Σ xᵢXᵢ with xᵢ = t/6 if the mirror of i was recorded and zero otherwise. Both layers commute with J. If all three record, the difference stays proportional to J. Every term connects opposite halves and tracing out either half kills it. This proves indistinguishability for a terminal detector confined to the colour system of one half with no earlier intervention or access to the mark or setting.

At release only X₂ fits inside any of the score triples. It shifts the ordered scores at 290 and 481 by −x₂ each. The [continuity equation](../row_26/stress_balance.md) preserves the sum. In the ABA amplitude at 291 the columns for initial positions 2 and 3 are (1−i)/2 and (1+i)/4. Their product with the second conjugated is −i/4. Subtracting the opposite pulse signs therefore gives ΔS = x₂/2. The other two mirror terms have no pulse dependence. The passive reading instead gives Δh = (x₂−x₁)/8.

## 2a · A held delivery price in the same score units

Apply the [letter protocol](../row_26/letter_cost.md) on independent copies at the A origin. Keep its 2400 settings at each region j. Use the designated successor of the first colour as blank. Delivering the second colour in the supplied preparation gives a mean of three units of Q if it differs from blank and zero otherwise, calibrated by a separate three-count release. Include skips and every outcome. Write Pⱼ for the mean delivered score.

The four-basis and orientation average gives successor probability (1+p)/4 at odd rate p. Both changed sites receive weight 6(4j²−1)/j. Thus

    ΔPⱼ = −3(4j²−1) ΔQ / (1600j).

For a record at 481 the predicted shifts are (9/800, 9/320, 7/160) times t/6. The code recomputes them from the full colour effects and the delivery runs. Using the same letter as blank would reverse the sign and double the magnitude. The sender preparation and blank convention matter.

## 2b · What this supplies for excess gravity

The measured contribution comes from a specific change in distinguishability. The source and the delivered letter use one colour-score calibration. The delivery price has the opposite sign of change and accounts for only 7/320 of its magnitude at j = 3. These separate trials do not establish a mechanical work balance. The marking apparatus, conversion to ordinary stress, shared proper regions, gravitational coupling and galactic amount and profile remain open. In particular the response can have either sign.

~~~sh
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$mod.letter_mark"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_letter_mark"
~~~
