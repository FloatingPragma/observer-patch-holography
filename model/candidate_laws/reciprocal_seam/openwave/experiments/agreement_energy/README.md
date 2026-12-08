# Which records fix the energy of an agreement between two recorded signs?

This experiment serves link 2 of the [row 19 solution](../../solutions/row_19.md#the-chain), the source part of gates G2 and G6 of the [spacetime paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L232): the record that two observers share and neither reads alone is a stress that observers weigh, with its sign. An energy `χ` that belongs to the agreement of two recorded signs adds `χ/4` to the energy contrast of the two-collar source. The proposition on test is `prop:agreement-energy` of the [dark-sector paper](../../../../../../cosmology/oph_dark_matter_paper.tex#L764) (Lean [`AgreementEnergy.branch_invariant`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L412), [`agreement_shift`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L215), [`two_stroke_identity`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L250), [`two_stroke_error`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L269), [`coherent_control`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean#L533)): when the sign word is recorded and every admitted evolution, read and refusal acts within each word, the complete record law of every adaptive sequence of such operations is the same for all real `χ`. Two reversible strokes that turn an unlike word into a like one return `χ = (W₁ + W₂ − D₀)/2`, and a comparison that is coherent between a like and an unlike word reads `χ`. The proposition states in general what [experiment E](../joint_record_payment/README.md) found on one formed pair. The experiment ran in the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/agreement_energy).

## The test

**Preparation.** The complete Level 2 sphere (320 observers) of seed 2026120113 in release `20261203-electric-seams-v1`, electric pin `161baf823dbdb809627b254cf5c2020964460dc2`. Strict birth 0 joins owners 1 and 66 at service rank 12, and its pair code has two words: the link of the seam keeps its prepared value, or one charge unit has crossed the seam. Every run starts from a specified preparation of that code: the state that the strict write leaves, the link at its prepared value, or the pair maximally correlated with a reference qubit. A declared register of four levels holds a sign word `ab`, one sign for each of two collars, with the energy `H_χ = H_0 + χC`, where `C` is 1 on the like words 00 and 11 and 0 on the unlike words. Its six ensembles are independent signs (1/4 on each word), agreeing signs (3/8, 1/8, 1/8, 3/8) and the four sharp words.

**Tapes.** A tape is a fixed list of operations of the Collider's unified instrument on the pair code: reads on the flux and the phase setting, phase commands and the booked exchange. Between them the tape books exposures `t`, each of which applies `exp(−iχtC)` to the sign word. Of the five tapes one chooses a read from an earlier outcome, one holds four phase commands, one holds the exchange, one withholds a read and records the refusal, and one chooses its exposure from the first outcome. The members `χ = −1, 0, +1` are counterfactual controls of the identification and no change of the law.

**Observers.** Owner 1 reads the pair two or three times in a run. Each read is one record of its journal, a setting with its outcome: hit, complement or refusal. The holder of the sign word reads the word, and the two compare one outcome word with one sign word. The weights are exact outcome weights of specified preparations, and no shot is drawn.

**Comparison.** Named by the proposition: the complete record law of a run, which lists for every outcome word its probability, its joint probability with each sign word, the probabilities of its journal and the density that it leaves, at the three values of `χ`, beside the energy contrast of agreeing against independent signs.

**Controls that can fail.** (1) Coherent: a sign word in a superposition of a like and an unlike word has to show `χ` on two declared readers, and the same control with its phases omitted has to fail its own acceptance. (2) Equal agreement: a superposition of the two like words, or of the two unlike words, has to show nothing. (3) Mixing: an operation that leaves the sectors of the word has to change the law of the word's reader with `χ`. (4) Energy inside a sector: an agreement energy that turns the pair code has to show in owner 1's own records. (5) Matched preparation: with a pair preparation that depends on the signs, owner 1 learns from its own records whether the signs agree, and the records have to stay the same across `χ`. (6) Rounding: exposures whose phases leave a rounding residue, and a replay under rounding jitter. (7) Alterations of the stored record have to be refused, and a reconstruction that shares no code with the runtime has to return every number.

## Result

Three values of `χ` on 90 families of runs, each with one ensemble, one preparation and one tape ([notes](https://github.com/muellerberndt/large-defect-collider/blob/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/agreement_energy/NOTES.md), [results](https://github.com/muellerberndt/large-defect-collider/blob/2797d7aa87c66a8d0daf24219ffc6118add5ea14/science/agreement_energy/results.json)):

| Reading | `χ = −1` | `χ = 0` | `χ = +1` |
| --- | ---: | ---: | ---: |
| Complete record law of owner 1 and the word holder: 5,346 terminal branches, with the 3,618 that hold a refusal and the 4,248 of weight zero | the same | the same | the same |
| Largest difference between two of the three laws over 1,430,514 compared numbers | 0 | 0 | 0 |
| Energy contrast of agreeing against independent signs, less the ordinary contrast `D₀/8` | −1/4 | 0 | +1/4 |
| `χ` from the two strokes on four declared energy tables, `(W₁ + W₂ − D₀)/2` | −1 | 0 | +1 |

One measured contrast leaves `χ` open while the ordinary contrast `D₀/8` is unknown: a table with the ordinary contrast 5/36 at `χ = 0` reads the same as a table without one at `χ = 5/9`. Allowances of 1/50, 1/40 and 1/100 on the two works and on `D₀` give an allowance of 11/1600 on the contrast.

| Control | Reading |
| --- | --- |
| Coherent, the word in a superposition of 00 and 01, exposures 0.37, 1.1 and π | The interferometric reader hits with probability `(1 + cos χt)/2` and the quadrature reader with `(1 + sin χt)/2`, within 7.8 × 10⁻¹⁶. The first fixes the size of `χt` and the second its sign. Owner 1's own records differ by 0 across `χ` |
| Equal agreement, superpositions of 00 with 11 and of 01 with 10 | No reading shows `χ` on any tape: 0 over 76,032 numbers |
| Mixing of the words 00 and 01 | 8 of 36 arms depend on `χ`, by 0.068 to 0.891. The other 28 differ by 0, and the outcome law of the instrument alone differs by 0 in all 36 |
| Energy inside a sector | Owner 1's outcome probabilities differ by 0.199 to 0.5 across `χ` on the like words and by 0 on the unlike words |
| Matched preparation | A first outcome 1 tells owner 1 that the signs differ. Its law for like and for unlike signs lies at total variation distance 1/2, and the records differ by 0 across `χ` over 83,142 numbers |
| Rounding | With the exposures 0.36, 1.12 and 2.5 the largest difference across `χ` is 1.7 × 10⁻¹⁶. The verifier passes under rounding jitter with two seeds |
| Altered records | The verifier refuses 13 of 13 and the reconstruction 17 of 17 |
| Reconstruction without the runtime | Exact algebra with `χ`, the exposures and the phase angles as symbols returns the cancellation on each of the 99 terminal branches of the five tapes, and it rebuilds 242,621 stored numbers within 1.0 × 10⁻¹⁵ |

An exposure multiplies the part of a density between two sign words by a phase. The phase is 1 inside a word and between two words of equal agreement, and `exp(∓iχt)` between a like and an unlike word. A comparison reads `χ` through a part of the third kind alone.

## Scope

**Outcome: the records do not decide, and the record that would is named.** The complete records of an instrument whose operations keep the recorded sign word fix neither the sign nor the size of an agreement energy, and added sensitivity in the same readers does not change that. Three comparisons fix it: the two reversible work strokes with the ordinary contrast subtracted, a comparison that is coherent between a like and an unlike word, or an independent statement of the complete generator. A positive `χ` alone gives no positive active gravitational source, since the pressures and the energy that the preparer takes up enter the same balance.

The pair code and the instrument operators come from the law's kernel at the named birth. The sign word, its ensembles, the exposures, the mixing, the readers of the word, the energy tables and the allowances are declared apparatus. The study reads no native collar and takes no native work reading, so it is a control of the proposition on the law's kernel and weighs no agreement of the law. An exposure is a dimensionless booking with no clock of an observer attached, and `χ` has no energy unit. The panels use five tapes, three exposures and three values of `χ`. The statement for every real `χ` rests on the Lean theorem for sector-preserving branches and on the symbolic reconstruction of the tapes.

Rows served: 19 (link 2 and experiment F), 26 (gate G2) and 27 (the shared gates).

## Reproduce

In a checkout of the Large Defect Collider at the commit above:

```sh
node science/agreement_energy/agreement_energy.mjs --verify
python3 science/agreement_energy/reconstruct.py --check
```

In RER:

```sh
(cd Lean && lake build ObserverPatchHolography.EinsteinBranch.AgreementEnergy)
```
