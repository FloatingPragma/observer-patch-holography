# Row 22 · What does it cost to separate a colour charge?

**Partial on Reciprocal Seam.** OpenWave asks for a linear potential between colour charges and a string tension near 1 GeV/fm. On the Level 202 electric release, an immediate sequence of bookings costs exactly one half per contact on the quadratic field-contrast meter for a transported third. Allowing free field updates and further closed bookings changes the observable minimum. Across all **28** archived one-contact transfers between a colour and a neutral single on this camera, eight infima equal one half and twenty are smaller. They range from 0.339736 to 0.5 in squared-third field-budget units. A separate instrument distinguishes colour at contact in a three-cell chamber. Its matched colour sectors give identical spectra when the endpoints are kept apart. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/4daf45964667ed6e8e0ebf7dd6001c7aa7581166/MODELS.md#simplest-test-per-criterion) · [Complete booking census](booking-infima.json) · [Colour-sector comparison](COLOUR_CHANNEL.md)

## What the archive supplies

The source is the first neutral-home booking in the row 12 cohort, taken before selecting the separation trials. In run `level202-r7904`, donor row 48006004 carries one positive third and home row 48006002 is neutral. Their facing mouths read zero, one third transferred, and zero after the inverse. The source manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The radius-24 acquisition gives 901 owners, 1,149 enrolled contacts and 147 refused contacts. Of 110 booked retained-single pairs, the charge difference predicts all recorded transfers and returns, including 49 with zero current. Fifteen of the 28 neutral/colour bookings are outside the original row 12 cohort. The opening and its inverse are archive observations. The waiting, separation programs and colour spectroscopy use commissioned copies. [Camera and signed records](source-chart.json) · [Journal, refusals and booking census](source-observations.json)

## Which field can the observers actually prepare?

The owners can sum the payment at each booked seam and independently read the terminal field. On the original donor and home, the archived stock inventory and a parked control give one half after a single exchange. A fixed sequence of 197 exchanges and three forward field updates leaves **284/729** on the contrast instrument in the radius-24 chart. Every terminal stock, including every spectator identity, agrees with the single-exchange preparation. The net change of the quadratic budget on the archived primary background is **565/1458**. An observer gets the former number by subtracting the matched field readings before squaring. [Complete schedules, units and controllability proof](FIELD_WORK.md) · [Replay on the archived inventory](native-work.json)

Free face circulation leaves a stationary projection of the routed field. Integer bookings can also wind around holes in the enrolled face chart. Both restrictions matter when minimizing at fixed endpoint charges. At radius four, 25 of the 27 neutral-spectator terminal preparations have a strictly positive gap between the attainable infimum and the unrestricted electric minimum. For all 28 original one-contact openings at radius 24, the global integer optimization can be solved exactly. A field budget below one half requires zero contrast on every seam belonging to no face, since that contrast stays integral. The remaining face-covered graph splits into 20 components. Nineteen have no missing cycle and one has two. Integral circuit generators and an exact closest-vector search cover every winding in the latter. The original opening has infimum **25615/72102**. At 27 of 28 openings the controlled infimum strictly exceeds the minimum over real fields constrained only by endpoint charge. At the single boundary-leaf exception both equal one half. The eight half-unit budgets are attained by the original booking. For the other twenty, twice the exact infimum has a denominator with a prime factor other than three. Finite programs on the sharp integer input have twice their budget in the rationals with power-of-three denominator, so these twenty values can only be approached. A passive wait conserves the quadratic budget. [Integer search and exact values](booking_infima.py) · [Closed-circuit controls](winding-sectors.json)

Can a finite sequence actually lower the meter on each of the twenty openings? The apparatus tries signed pulses on each enrolled face using the archived preparation for selection. It then replays every chosen sequence from the original stock labels. Five to seven forward updates and 121 to 443 bookings suffice in every case. The contrast budgets range from 0.446502 to 0.498817, all below one half. Reversing each chosen pulse raises all twenty budgets above one half. These measurements establish finite control on the selection set. [Schedules, meter readings and exact infima](booking-infima.json) · [Independent dense-field replay](test_booking_infima.py)

The related minimum over *all real* fields of fixed divergence can be bounded independently of the unobserved exterior. At eight journal contacts from the donor, the squared electric minima at rows 48006123 and 48006722 differ by at least 1.166913 in squared-thirds, before the factor of one half used by the budget above. Two independently booked one-hop pairs outside the row 12 cohort also have disjoint bounds. The twelve row 12 minima on the commissioned ten-face chart all fall outside the enrolled-network bounds at the corresponding endpoints. That field comparator includes six refused seams. Its original calculation is reproducible on its declared geometry. [Exact bounds, held receivers and source transfer](RELAXED_POTENTIAL.md)

## Does a colour-specific energy grow with separation?

Bernhard's material instrument compares the same electric charges in two colour sectors in a separate three-cell chamber. It supports a localized antisymmetric source, a mobile colour and a neutral stock displaced by the exchange. On all 552 mobile arrangements, the singlet and full octet ground lines differ by 1.158424 to 1.158426 material-meter units. The singlet excess is bounded by 3/2. When the separating boundary is closed beyond contact, the accessible spectra agree. At the farthest port, twenty return paths bring the same material back, but retain distinguishable electric records. The coherent equal-path return has probability one on the bare comparison and 1/20 with those records retained. This distinguishes a delayed visit to the source from a static interaction between separated colours. [Preparation, spectra and route controls](COLOUR_CHANNEL.md) · [Exact pointer predictions](colour-channel.json)

These comparisons exclude the immediate electric string cost and the tested contact response as measurements of a universal Cornell slope. The separation clock counts journal transfers. A physical confinement result requires a colour-sensitive separation energy, independently calibrated proper distances and a common conversion to GeV/fm. The measured contact and the field budget have separate references.

## Reproduce

From the OPH root, use the model dependencies. The offline programs check the deposited inputs and regenerate the outcomes.

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_22
for reader in source_chart relaxed_potential colour_channel field_control native_work winding_sectors booking_infima; do
  python -B -O -W error -m "$row.$reader" --verify
done
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_22
```

With a sibling Large Defect Collider checkout, the archive reader verifies the camera directly against the public Level 202 release.

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_22/source_chart.mjs ../large-defect-collider --verify
```
