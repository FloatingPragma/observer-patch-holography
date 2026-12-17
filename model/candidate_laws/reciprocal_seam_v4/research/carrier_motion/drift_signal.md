# What A or E can infer without marking the moving partners

**2a · Local signal.** A asks only whether it still sees its original colour at a terminal stop. E does the same on separate copies. Each endpoint independently predicts the signed electric reading between B and C and the later positions of both exceptional labels. The sequence uses the [strict release on ABCDE](BIRTH.md) without any intermediate stock measurement on the counted copies.

**2b · Agreement.** The two endpoints match eight marks independently and predict all 160 ordered placement frequencies at those marks. After four cycles the upper at D and lower at B occur about twice as often as the reverse. Neither B nor D supplies a reading to the inverse. The corresponding mean centre and half-separation changes span three directions on the existing material calibration. The two individual sites still lie in the calibrated plane.

[Calculation](drift_signal.py) · [Receipt](drift_signal.json) · [Independent tests](test_drift_signal.py) · [Lean](DriftSignal.lean)

## What was measured

Use release 20261203-electric-seams-v1, Level 202 radius 3,000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The [five archived holders](opening.json) are 1597171498, 1597171509, 1597171517, 1597171519 and 1597171516 in path order. The archive fixes the strict opening and priorities. It contains no follow-up visits. The following readings come from existing simulated continuations.

* The [colour counts](birth_beat_signs.json) give terminal yes frequencies on fresh copies at A and E. Use only tag 74 at delays zero through 143 and one terminal rate at each of the other seven marks. Set aside the central return experiment and the four phase calibration settings. There are \(2^{48}\) trials per retained rate.
* The [ordered pair check](birth_colour_signs.json) uses \(2^{52}\) fresh trials per mark. Open the eight twenty-way checks only after computing the forecasts. The inverse uses none of the discarded stock measurements in that file.
* The [electric comparison](free_pair.json) gives both oriented signs for each possible placement, the free continuation and two intervention controls. Use the four signed link readings, the common colour and zero exterior of that registration. The time unit here is one complete visit cycle after release, BC then AB and CD together then DE. All three continuing writes including waits are counted locally. Both collar outcomes are retained.

Each suffix starting at B, C, D or E offers respectively 7, 5, 3 or 1 arms. The known internal links account for all but one. Summing the zero divergence of a closed face over that suffix forces the coefficient of its sole crossing to vanish. Consequently the transverse face update gives no signal on these bridges. The registered exchange still changes the **longitudinal** electric reading. For ordered sites \(i,j\) starting at index zero, upper first, the oriented field on the cut after \(k\) sites is \(k-1_{i<k}-4\,1_{j<k}\) in charge thirds. In particular the instantaneous BC reading is −2 on DB and +1 on BD, even though the two endpoints have the same colour in both cases.

## One local comparison at a time

The inference assumes the registered unitary continuation, identical fresh preparations and the twenty assignments of one upper and one lower amid three equal colours. It uses no scalar surface response, intervening mark, assumed purity, initial order or assumed odd phase. The matched stopping protocol is supplied.

At one end let \(P\) denote a yes and \(U\) one cycle. The reference count at launch has no misses. First work on alternatives giving yes. Twelve ordered placements satisfy this condition. Express the delayed questions
\[
            P(U^n)^* P U^n P,\qquad 0\le n\le143
\]
by their 12 diagonal entries and real and imaginary parts above the diagonal. At each end the resulting real square matrix \(M\) is invertible. The replay uses 192-bit ball arithmetic for the exact electric prices \(\sum F^2/108\), exchange angle \(\pi/4\), matrix exponentials and inverse. Powers use balanced products. For a requested terminal event, write its compressed comparison as a row \(b\) in the same coordinates. The coefficients \(bM^{-1}\) applied to the local rates give its forecast. The reconstruction uses delays as late as cycle 143, so the cycle-four comparison is a retrospective prediction on held copies. Nothing in the inversion picks an earlier order.

Delay zero is the identity on these alternatives. One binary expectation adds at most one further real constraint. Thus 143 additional binary delays are minimal for *all* comparisons on this support. A nonzero omitted direction can be added and subtracted with small coefficient about the uniform mixture. Even among the named target readings, the last delay has coefficient −3.339 for DE at release using A, and +3.543 for CB one cycle later using E. Dropping this last delay leaves a genuine ambiguity on the broad preparation class. More restrictive launch information or fewer desired comparisons can reduce the requirement. Without the initial colour constraint a stationary mixture of the twenty eigenvectors gives just one constant local answer at all cycle delays. Normalization and a single rate leave at least eighteen directions undetermined.

## Matching and predicting unseen motion

Within the supplied horizon of zero through 143 whole cycles, match the first local frequency at a mark to the reference frequencies. The closest alternative misses by more than .00048 at either home. Both read marks 74, 25, 98, 31, 17, 59, 66, 12 at delays 0, 1, 2, 4, 5, 7, 9, 10. This dating uses no fitted speed. The [separate two-line clock](birth_beat.json) governs any conversion into modular units.

| Reading | Forecast at A | Forecast at E | Withheld |
| --- | ---: | ---: | ---: |
| DB at cycle 4 | .156284 | .156285 | .156285 |
| BD at cycle 4 | .073681 | .073679 | .073679 |
| Mean BC at cycle 2 | −.544115 | −.544117 | −.544122 |
| Mean BC at cycle 4 | .338436 | .338426 | .338424 |

All 160 ordered frequencies agree at each end to within .0000045 in this replay. Both homes recover the odd release comparison above .99923 after uncertainty, while any incoherent mixture of the two launch orders gives one half. Unconstrained linear estimates can go slightly outside the probability interval. The receipt preserves them without clipping.

The sum of absolute BC cut coefficients is 36. The propagated error on each BC mean is at most .02736. Conservation predicts net transport toward CDE of about **−.88255 ± .05472 charge thirds** between cycles two and four. This is the change of the mean suffix charge. No individual trajectory is inferred.

Score the centre coordinates and half the partner separation on each terminal sighting as in [the material survey](BIRTH.md). The seven successive differences of the mean triple have least singular value above .172. The coordinate allowance below gives perturbation at most \(2\sqrt{21}\cdot .0004<.004\). This certifies nonplanarity of the mean readings in that convention. Half-separation can still be an internal size. The test establishes no optical clock, proper length or independent third direction for either single partner.

## Error and failure controls

Hoeffding at \(2\cdot10^{-7}\) on fewer than 700 frequencies and a separate zero-failure test at each end have combined failure probability below \(3\cdot10^{-7}\) in the simulated sampling model. For the latter, a rounded miss rate above \(10^{-13}\) would give no misses with probability at most \(\exp(-2^{48}10^{-13})\). Allowing rounding to eleven decimal places gives a true outside weight \(p\le5.2\cdot10^{-12}\). Use \(2.1\cdot10^{-7}\) per rate including display error. Calibration errors of the supplied law and ruler are excluded.

For each full twenty-way target subtract its local score and call the residual \(R\). Its supported block \(PRP\) is exactly zero. Two cross terms and the outside block contribute at most \((2\sqrt p+p)\|R\|_F\) by Cauchy–Schwarz. The replay bounds the Frobenius norm on the *full* comparison, retaining all coherences. For probabilities the absolute coefficient sum is below 1430 and residual norm below 80, giving error below .00076 including the held frequency. Direct coordinate scores give bounds 651 and 38, hence errors below .0004.

At cycle two A sees .228095 and E .296485. Recording the launch order predicts .240242 and .332229. Recording the sites after every visit predicts .500047 and .687516. Both controls differ well beyond the errors. A separate diagnostic removes the electric price in the comparison rule. Exchange alone then commutes with interchanging upper and lower, and every subsequent colour rate ignores that interchange. The registered transfer breaks this symmetry. The independent test also predicts a signed interior contrast on a different coherent mixture.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.drift_signal
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/test_drift_signal.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/DriftSignal.lean")
~~~
