# Can one holder weigh a stationary excitation using charge alone?

**After calibration, A needs two yes/no readings per copy.** Repeating the comparison at three delays recovers the mean duration cost above the lowest stationary line on all twelve panels. The error is below .00247 radians per count under the stated frequency tolerances. This works even when the starting charge position and the order of the other two labels are correlated.

On one control, two stationary releases have identical location probabilities at **every** count yet differ in cost by over .841 radians per count. A first asks whether it holds the lower. The probability of **no, then yes eight counts later** is .54917 versus .20529. Recording which neighbour held the lower on the first miss destroys the distinction.

[Predictions and calibration](charge_energy.json) · [Calculation](charge_energy.py) · [Interval checks](test_charge_energy.py) · [Fixed starting site](order_duration.md) · [Original clock line](README.md#predict-the-stationary-difference)

## What the holders compare

Take the [same isolated H–A–B path](neutral_order.md#one-local-question) for each of the [164,592 eligible issuers](eligible.md) at both prescribed gate settings. For example A,H,B are 1442341204, 1442341236, 1442341207. Hold the exterior fixed, park the faces and preserve the electric writes. Each holder counts continuing records from release including waits. Two counts make a sweep. Release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` supplies the preparations and priorities. The tests are simulated follow-ups. Coherent launches, isolation and repeatable copies are supplied.

* Start with one lower, one upper and one vacancy in any mixture or superposition of their six arrangements on this panel. On each trial wait a random number of sweeps, the sum of ten independent uniform draws from 0 through 7. Stationary preparations need no wait.
* A asks only whether it holds the lower, preserving every alternative within each answer. Repeat after 7, 8 or 9 more **counts** on the same copy. Estimate five unconditional frequencies from these trials, counting every miss. Use first yes, yes then yes at 7, and no then yes at 7, 8 and 9. Hold back no then yes at 5 on separate copies.
* Calibrate with the [two contact rotations](../slice202/calibrate.md), [sweep lines](beat.json) and [electric and exchange detector](../consensus/lapse.md#a-detector-independent-of-the-sweep-frequencies). Only the charge questions are needed on unknown copies. The earlier duration calibration requires independent coherent controls.

The measured quantity is the [conserved response P](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) to lengthening both visits equally. We subtract the lowest P on this panel. Its eigenvectors are stationary for the sweep. In a stationary preparation each leaf's mean charge is unchanged over a sweep and it participates just once. Thus there is no mean transfer across either link even at the intervening stop. The experiment does not supply a freely moving particle at rest in an independently reconstructed space.

## Why five frequencies suffice

Interchanging upper and vacancy commutes with the sweep and every charge projector. In each parity the three sweep phases are distinct. Denote the resulting six stationary populations by z, ordered by increasing calibrated phase within even then odd. For a yes projector Q at A and propagation Gₙ over n counts, the joint effects for first answer F = Q or I−Q and second yes are

    F Gₙ† Q Gₙ F.

Evaluate these effects and Q on each line to form five rows. Prepend a row of ones to get R. For a stationary mixture the vector y of 1 and the five frequencies equals Rz. Every linear target t·z is identifiable exactly when t belongs to the row span. Otherwise the positive and negative parts of a null vector of unequal target value, normalized separately, give indistinguishable mixtures. All twelve matrices here are invertible.

For an arbitrary input the random wait reduces each within-parity off-diagonal magnitude to at most .17¹⁰ times its initial value, by the [delay check](../consensus/lapse.md#a-detector-independent-of-the-sweep-frequencies). The effects never connect opposite parities. Within three dimensions the sum of off-diagonal magnitudes of a positive matrix is at most twice its trace by Cauchy. Allow η = .00001 absolute error per charge frequency and per response entry. Then each of the five residuals against the stored R is bounded by

    b = 2η + 2(.17¹⁰ + 10⁻¹⁰).

The [tests](test_charge_energy.py) compute each response independently with interval arithmetic on the two three-position blocks, using the [bracketed phase roots](beat_test.py). They check the inverse by its residual. Excluding the column for normalization, the largest absolute row sum of R⁻¹ is below 78. Even a change of η per response entry preserves rank since 6η × 78 < 1. Every inferred population is within 78b, without clipping small negative estimates.

Let p be the six means of the calibrated duration matrix on the stationary lines, each within the [original simultaneous radius](../consensus/lapse.json) δ < .000061. The energy estimate is (p−p₀)·R⁻¹y. Its five frequency coefficients have absolute sum below 118. The receipt uses each panel's sum times b plus 2δ and a numerical pad. The unused lag-five prediction has coefficient sum below 3, so even allowing errors in its own calibration and measurement its discrepancy should be below 4b < .000081. The simulated sharp inputs, the two lowest parity modes and (LU0 + i U0L)/√2 in A,H,B order all pass. Here L denotes the lower, U the upper and 0 the vacancy. The 99% simultaneous coverage belongs to the duration bank. The charge tolerances are requirements on a repeat measurement.

## Why three delays are needed in this protocol

Consider panel 06 with equal fields and A–H first. Leaf reflection followed by complex conjugation sends the sweep to its inverse, since each generator is real and reflection exchanges visits. Each simple line within its parity therefore has equal H and B probabilities. This proves the control above. In the even sector the three A probabilities in phase order are .363991, .080237 and .555772. Mix the last two to equal the first, with middle fraction .403296. Then both preparations give the same charge profile at every undisturbed stop. A complete sharp location reading leaves one direction per location in this parity, so all subsequent charge records also agree if the first miss is resolved by leaf.

More generally, keep only the same A question twice and allow **any two fixed delays from one to nine**. Even grant separate first-yes frequencies by parity. After yes there is just one direction in each parity. Thus only no then yes gives another independent number for each delay. At delay one that number is already fixed by the first leaf probability (one minus A's probability, divided by two) and its calibrated transfer. It suffices to check the 28 pairs drawn from 2 through 9.

For each pair form X with rows for normalization, first yes, first yes in even, both no-then-yes frequencies and finally the true duration means. Choose a null vector x of the first five rows with ‖x‖₁ = 2. Its positive and negative parts are probability distributions. For a numerical inverse candidate Y let e be the sum of absolute entries of I−YX. Only the last entry of Xx can be nonzero, so

    2(1−e) ≤ ‖Y[:,last]‖₁ |(Xx)last|.

The interval check gives **more than .267 radians per count** difference for every pair. This lower limit concerns two fixed lags and one binary intervention per trial. Other measurements may require fewer settings.

## Two stationary prices disagree

On panel 00 the two lowest parity lines differ by .492607 in duration response per count. The [occupation beat at B](README.md#did-the-line-reach-b) tests .862172 radians per **two** counts. On this panel a higher pair shares the frequency, so the beat alone does not identify the lower pair. The two-question experiment separates the populations.

Across all twelve settings the calibrated lowest odd minus lowest even duration gaps exceed the corresponding half-beats by over .061 radians per count, including the duration and phase calibration errors. All these relative phases lie on the short branch. No whole turn or common offset equates the two readings. A term proportional to the odd projector alone is invisible to charge histories and can change the beat, which is why the independent calibration matters. Adding the same price per stock leaves every comparison unchanged. These results resolve excitation costs within the triple and leave the absolute rest energy of a stock open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.charge_energy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charge_energy" "$p.beat_test"
~~~
