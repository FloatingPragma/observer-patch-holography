# Can the same pair still answer after release?

Yes, in a specific sense. Place one of four phase labels on a freshly formed pair. Stop all interventions. At a chosen later record two observers at the original addresses compare their return counts. Two other pairs report which end carries charge. **Together they recover information that a replacement which only measured the input and prepared a new pair could not preserve.** This tests a joint matter and electric response. It requires a trusted preparation and a calibrated return detector.

**[One ordinary birth is enough for calibration](ORDINARY.md).** The blank count at 1–3 after one record bounds the best corrected overlap above 0.94474 at all three pairs for every free wait with the stated optical phase convention and zero additional phase. With an unknown stable background phase, [two settings](ORDINARY.md#when-the-background-phase-is-unknown) give a lower bound of 0.94048. The [distant test](../charge_release/README.md) erases the address information before release. At the sampled waits two settings on the ordinary input suffice without that convention, given exact sharp-word retention. The result includes an untouched reference. A more general decoder of the same messages and qubit cannot improve the guarantee.

The three pairs come from the complete Level 1 sphere. The experiment is a **simulated follow-up** with both arms retained. The archived sharp births supply the contacts. Nobody in the archive sent the extra tags. The [Level 202 witnesses](https://ldc.floatingpragma.ai/catalogue.html#witness) answer the separate question of who formed where.

[Plan](DESIGN.md) · [Follow-up after the pilot](CALIBRATION.md) · [Proof and assumptions](PROOF.md) · [Scalar lemmas](Memory.lean) · [Every simulated count](readings.json) · [Independent comparison](check.py)

## What observers learn from the two reports

Each of the two other pairs sends one of two answers. All four combinations matter. Give the receiver the best possible phase correction for each message even when different report combinations have to share a message. The comparison below uses every trial in both detector settings. The score is the mean overlap with the four input labels reconstructed on matched copies. It is neither a probability of guessing one label nor a fraction of particles at home.

| Observer pair | Records before return | Best three messages | Four messages | Lower bound with four at **every** free wait |
| --- | ---: | ---: | ---: | ---: |
| 1 and 3 | 594 | 0.92704 | 0.98490 | 0.96053 |
| 10 and 11 | 1,144 | 0.90745 | 0.97550 | 0.94198 |
| 25 and 66 | 712 | 0.91883 | 0.97388 | 0.94354 |

These three waits were chosen after examining predictions. They test the need for four distinct messages in this class of receivers at the historical 0.94 comparison. Each deficit exceeds the 0.0003 sampling allowance. Two binary reports suffice. No general limit on compression across copies, on different measurements or on quantum communication follows.

| Pair | First ideal miss through record 1,024 with one / two / three messages | Lowest four-message score through 1,024 | Lowest measured score using independent frames at ten waits through 8,192 |
| --- | --- | ---: | ---: |
| 1 and 3 | 94 / 182 / 373 | 0.97991885 | 0.98373 |
| 10 and 11 | 74 / 129 / none | 0.97075336 | 0.97239 |
| 25 and 66 | 103 / 167 / 642 | 0.97120863 | 0.97387 |

The ideal search uses the field evolution, without counting noise. The last column uses **joint counts** and phase frames predicted from separate optical and charge comparisons. They agree with the conditional calculation within 0.0003. A tag-independent fresh birth scores 0.5 even if its own return has high visibility. A permanent record of which end carried charge also removes the signal. Even a device that measures the input optimally, then prepares a replacement and sends correlated messages scores at most 0.75 under the stated assumptions.

Removing only the mutual electric phases removes the need for reports. Doubling all three kicks in the field calculation, outside the tested law, reduces even the best four-message minima in the sampled bank to 0.93805 or less on each pair. At zero wait that control and the original are identical. With unknown positive gain, the **first** positive wait suffices to bound the loss for all later waits under the chart and vacuum assumptions. The bound allows a fresh phase frame for each wait. An error in a frequency used to predict phase can accumulate without limit.

## Consequence for the rows

[OW-04](../../solutions/row_04.md) retains its existing grade for the separately tested [radiative packet](../quantum_flight/README.md). Here quiet matter, free field evolution and the return instrument together preserve a measurable phase at the birth addresses. The same property could hold for two fixed storage sites. The test alone cannot decide whether a particle moves freely, whether the material stock by itself carries the phase, or whether one physical carrier survives an arbitrary interaction. The input phases and clocks are supplied. The result offers a way to check identity when studying a beat, neutral partner, interaction response or transport on 02, 03, 09, 23 and 30. It gives none of their mass, propagation or scale conclusions on its own.

## Replay

From the research repository, with NumPy and SymPy, the sibling Collider and the mounted manifest, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.released_memory
python3 -B -m "$m.measure"
python3 -B -m "$m.check"
python3 -B -m "$m.ordinary"
python3 -B -m unittest "$m.test_memory" "$m.test_ordinary"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/released_memory/Memory.lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/released_memory/Single.lean
~~~

Use `--offline` on the first command when replaying the checked local sphere alone. The count replay uses NumPy's PCG64 and binomial sampler. Check the portable joint comparison and tests on platforms with different sampling libraries. The [receipt](readings.json) identifies the release, manifest, simulator, plans, complete archive and previous echo bank.
