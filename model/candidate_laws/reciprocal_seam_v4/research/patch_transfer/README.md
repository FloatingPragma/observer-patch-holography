# Can three neighbours recover a signal varied in three directions?

**2a · Yes on a finite patch.** At count 25 the local inboxes of G, D and J recover all eight held triples of signs. They predict 32 reserved arrival frequencies on E, H, L and F five counts later. The largest absolute error is .000200 rounded up. Independent field readers P and Q receive the distributions predicted from those inboxes within .000272. Every test counts silence.

[Raw counts and controls](receipt.json) · [Native transfer](transfer.py) · [Collider comparison](collider.mjs) · [Independent checks](test_transfer.py) · [Prior receiver calibration](../../openwave/row_27/rail_match.md)

## 2a · The three-direction launch

Use the enrolled GABCDEHJKLF tree from [the survey](../../openwave/row_27/eleven_faces.json). The contact table and endpoints come from Level 202, r3000, seed 2026120202, shot 0 of release `20261203-electric-seams-v1`. Manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated v4 follow-ups. The preparation, registration, terminal readout, stopping conditions and repeated copies are supplied. The counts were sampled in aggregate from channel probabilities. The choices of guide and exposure followed exploratory transfer calculations.

* Prepare one positive, ten vacancies and the +1 exterior at G. The field is −1 on the oriented path from G to the chosen launch and zero elsewhere. Only the three internal links of the ABCK patch vary between launches. No external observer initially holds a different charge or cut flux. Park transverse faces.
* Start matched continuing records at release. Include waits. Repeat (AJ,DL,BC), (GA,BK,CD), (AB,DE), EH, EF. Each holder uses its own count. On a fresh copy stop once, with no intermediate position or field readings. G meets A, D meets C and J meets A. Each reports the local positive or silence. A fourth bin counts joint silence.
* Calibrate four sharp launches in ABCK order at 25. Send all eight combinations of changing the B,C,K probabilities from 1/4 by ±1/16, with A carrying the balance. The receiver sees only three counts and the total. Let D have rows equal to the B,C,K calibration frequencies minus the A row. Subtract the A row from the observed frequencies and multiply on the right by the inverse of D. Recover A by normalization. The independent decoder uses all four bins instead. The largest absolute error on any weight was .000706 rounded up.
* Use the registered motion, with no fit to any count at 30, to predict a new set of launches from the inferred weights. Test E,H,L,F. Also predict two fresh histograms of signed field readings at the third parked field write after 30. Use the calibrated P and Q codes, independently sorted by electric reading. They resolve all eleven outcomes under the assumed millionth-unit discretization. No code at P or Q enters the inversion.

**Controls and errors.** There are 2²⁵ simulated trials per setting. A two-sided Hoeffding bound with a union over at most 384 rates gives radius .000450 rounded up and family risk .001. The rate inputs are rounded to twelve decimal places before sampling, with a 1e−10 allowance. For an unknown normalized mixture, the three calibration and signal differences cost at most twice this radius per component. Multiply by the absolute column sums of the inverse to obtain a simultaneous component error at most .01172. For a held forecast use the inverse times the three held row differences, then add the new observation radius. Each residual passed its own allowance. These errors condition on the registered law and detector calibration.

The third singular value of the centered eight by three table is .020828. The sampling perturbation has norm at most √24 times the radius. Every affine rank-two fit therefore misses by at least .01862 in operator norm. Replacing the eight inputs with a common uniform mixture gives .0000682, inside the noise band. The same test on each reserved eight by eleven table gives a rank-two error above .0336. This excludes a two-component linear account of these calibrated contrasts. Nonlinear coding and hidden memory are separate alternatives.

## 2b · OBS-02

The [outward trits](trits.json) are the two polarization count arrays extracted from the survey identified by `rail_sha256` in [the receiver calibration](../../openwave/row_27/rail_match.json). P reads 1597177765 toward 1597177786 and Q reads 1597177412 toward 1597177456. On accepted signs the conditional means at P and reversed Q pick a unique value among ±1 and ±1/√5 in simultaneous Hoeffding intervals with risk .0005. Sum signed step vectors along each path from G and divide by two under the fixed outward registration. Both give the same material Gram. The three differences from A to B,C,K have positive Gram determinant and the tetrahedral volume is .0783714 in contact units. Hence the three input contrasts also independently vary the mean position on this ruler.

This uses the finite Gram argument in the local reconstruction theorem. The acquired frequencies come from known repeated preparations. The three inboxes do not identify an arbitrary history. Independent propagation directions under refinement, physical lengths and smooth 3+1D evolution remain open. A uniform primary repair band was never assumed.

## 2a · OBS-03

With the same exterior, J first launches to G. G checks at 2 and answers on success by changing the colour to an unused one. The return probability at J first becomes positive at 11, about .0312493. The next GA contact after G's check is 7 and AJ follows at 11. Shifting that leg back by one local period of five gives the deadline at 6 for a fresh G bit. The turn, phase matching and repeated releases are supplied.

G chooses colour 2 or 3 with equal probability after setup. J commits to the local answer or guesses on silence. At count 5 there were no early clicks in 33,554,432 simulated attempts. At 6 the hit probability was .1249991. Balanced accuracies at 5, 6 and 11 were .49987, .56252 and .62778. The three required passive events at 6 are transfer on GA, no transfer on AB and transfer on AJ. The analytic two-word gate gives the measured probability. The alarm rate is exactly zero before 6 on this schedule because no ordered sequence of allowed contacts from G reaches J earlier. Even an arbitrary local relay restricted to these slots has this bound. An externally booked whole-swap relay attains it with perfect delivery. A silent launch stays silent. Independent optical ranging and unrestricted relays over other contacts or fields remain outside this test.

## Replay

From the repository root, the first command reads the v4 sector directly. The second uses the sibling Collider gate and checks all 11 × 31 × 11 sharp probabilities before sampling. They agreed within 1e−12 and their receipts agreed byte for byte in the project environment.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.patch_transfer
d=model/candidate_laws/reciprocal_seam_v4/research/patch_transfer
.venv/bin/python -m "$m.transfer" | cmp - "$d/receipt.json"
.venv/bin/python -m "$m.transfer" --kernel ../large-defect-collider/docs/LSS/v4-player-kernel.js | cmp - "$d/receipt.json"
.venv/bin/python -m pytest -q "$d"
~~~
