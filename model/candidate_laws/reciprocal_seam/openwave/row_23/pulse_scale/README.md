# Can travelling signals calibrate their own phase scale?

**[Can a probe read the width of a charge?](../released_radius/README.md)** Prepare a charge with two possible positions. At four records on Level 4, doubling its measured radius from half a bond to one bond reduces the joint interference power of two probes from 61.76% to 5.53%. Reversing one probe sign restores 100%. A lottery over positions gives the same probe readings. Including the source phase gives 1.236740 against a limit of one for separate preparations. This measures the prepared charge distribution. The interaction per shared bond stays fixed.

**Yes, with a reversible one-record visit and a visible interference signal.** Observers 52 and 56 exchange two charges and put them back one record later. A distant pair at 1–3 compares the turn of its interference pattern with and without that visit. The size of the turn follows from the price of exchanging the same charges in the reverse experiment.

The comparison identifies **σ = h/κ = 0.018518518519 ± 0.0000000036** for the registered calculation. It uses neither a known ground nor the phase of the bridge at 12–16. Applied to the [four-wait electric products](../../row_04/charge_release/electric_count/README.md), it retains the **0.972346 lower bound** on the specified one-quantum signal entangled with the source reference, conditional on the earlier successful release. Only 0.07337% of prepared triples passed that release. This new calibration has no such selection.

[Design](DESIGN.md) · [Blank readings](records.json) · [Comparison](comparison.json) · [Exact cancellation](PROOF.md) · [Scalar lemmas](Pulse.lean)

## The two readings

Use fresh copies of the complete Level 1 sphere, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. Time is counted on the participating observers' continuing records from opening, with the [declared correspondence](../../../SPEC.md#declared-construction).

* **Price.** In the [earlier experiment](../price_spectrum/README.md) 1–3 records which end received the charge. At record 918, 52–56 pays for exchanging the negative visitor with a neutral single. Compare the price between the two possible locations at 1–3. In separately calibrated electric units the signed contrast is −0.42132510443.
* **Phase.** Reverse the roles. Keep 1–3 coherent. Let the visitor at 56 cross to 52 during the first record and turn back. At record 919 the observers at 1–3 undo the opening and ask whether it returned blank. Two phase settings give both components of their signal. Compare with the absent visit and subtract the relative turn at record one. The residual angle is −0.00780231675 radian.

The ratio gives σ once the electric products select the phase branch. The one-record comparison removes a possible constant visit phase. The absent-visit comparison cancels the unknown incoming radiation at each wait separately. A completely unreadable fringe would make the ratio unavailable.

## Can the receiver tell what changed?

| Calibration copies | Offset at one record | Measured σ | Minimum fringe length |
| --- | ---: | ---: | ---: |
| Registered | 0 | 0.018518518519 | 0.963027 |
| Two displaced inputs mixed, plus a fixed phase | 0.37 | 0.018518518517 | 0.866924 |
| Action changed from 18 to 27 | 0 | 0.012345679014 | 0.975197 |

The second bank changes the input used for calibration only. The third is a changed-law control. Price units can be rescaled independently. The [tests](test_pulse.py) multiply all reported prices by seven without changing the answer.

**Calibration accounting.** The original design also listed zero delay among the withheld checks. It sets the phase offset at record one and cannot count as a prediction. For the negative visitor, zero and 918 set the offset and scale, leaving **65 of the 67** price ages for checking the prediction. The positive visitor uses its own zero-delay offset. The later frequency fit uses all 53 design waits.

All 67 waits and both signed visitors follow one prediction within 2.7 × 10⁻¹² radian on stored expectations. Using the price one record late misses by more than 0.005 radian on the registered negative visitor. Fitting the resolved phases and prices separately on the 53 original design waits gives the same conversion on all 26 travelling lines in the tested phase branch. No intrinsic change with scale appears in this comparison.

## What is still supplied

The registered free propagation, one common positive bracket within the [local class](../../row_29/forced_step/README.md), sharp translations, coherent c1 comparison, calibrated electric units and clocks remain hypotheses. The reader measures the common ratio within that construction. It cannot select an absolute unit of action, eliminate every possible phase alias of an unrestricted competing model or identify a travelling material charge. The absent-visit reference and separate price remove the need for an absolute first-turn calibration. A physical fine-structure constant would also need a measured conversion to the corresponding physical scales.

## Replay

Run from the RER root with the research Python environment, Node and the sibling Collider. The acquisition checks the mounted release by default. Use `--archive-only` for the sealed local chart. The reader needs only RER and the deposited data.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.pulse_scale
d=model/candidate_laws/reciprocal_seam/openwave/row_23/pulse_scale
python3 -B -m "$m.acquire"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_pulse"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pulse.lean")
~~~

| File | SHA-256 |
| --- | --- |
| records.json | `a8274caaa5447f50e094007bed77bd1e8e7b586953a891297b6da63a8586a2bd` |
| comparison.json | `8a6789012a61e1ffb8835ffb8f36eddb41cd8db959885b9e0c1b223f6aea37bd` |
