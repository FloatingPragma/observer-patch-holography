# Can the receiver subtract what the source gave up?

**The electric cost cancels. The resting energy is still unmeasured.** On two copies, B holds the negative single or the original double. The same neighbours see exactly the same field history. A local test at B distinguishes the two deliveries. This is the first part of a balance measurement. The remaining part needs an independently priced empty receiver with the same partner.

[Readings](supplier.json) · [Replay](supplier.py) · [Native operations](supplier.mjs) · [Independent reconstruction](test_supplier.py) · [Finite implication](Supplier.lean)

## One change in order

Use the [lead at Level 202](README.md#what-observers-can-agree-on), footprint 79044661257994. A is 1553752664, H is 1553752688, B is 1553752667 and C is 1553752665. A starts with a double and H, B and C start vacant. The archive establishes the preparation, first repair and booked exchange. The comparison below uses replicas of the same contacts. In particular, deferring the repair is a control supplied by the experiment.

* **Early.** A and H run the strict comparison. A exchanges with B. B holds the delivery, then gives it back.
* **Late.** A withholds the comparison, exchanges with B, receives the delivery back, then runs the same strict comparison with H.

The unused comparison in each order is a hold. Start with zero field changes. Compare the immediate return with one area-weighted field update before return. Keep both collar outcomes. On the common final reading H upper, A lower, each order has total branch weight ½. H holds the neutral single during the early wait and a vacancy during the late wait. In both cases A is empty then. On separate copies B checks its delivery against vacant C. A double splits. A single stays intact and a swap gives +3 at B and −3 at C in thirds of e.

| H at the end | Order | B during the wait | Four listener changes | A→H, A→B after return |
|---|---|---|---|---|
| Upper | Early | Negative single | 0, ⅓, 0, −⅓ | ⅓, −⅔ |
| Upper | Late | Double | 0, ⅓, 0, −⅓ | ⅓, −⅔ |
| Lower | Early | Neutral single | ⅓, −⅓, 0, 0 | 7/3, ⅓ |
| Lower | Late | Double | 0, ⅓, 0, −⅓ | 10/3, −⅔ |

The table uses one update. The final two columns are in thirds of e. With immediate return even the control has equal terminal fields. With one update the control differs. The comparison includes all 58 seam changes and eight magnetic changes in the local chart. Both touched seams have both faces present and the opening change vanishes outside them. This suffices for the first update.

For H upper the changes at the four operations are 0, +3, −3, 0 in both orders. Identical inputs to the deterministic field step give identical readings, including the field left behind. This equality persists for any common field evolution between the same writes. It cancels any cost determined by those field histories alone. It does not cancel the cost of the controller or establish interference between two separately recorded orders.

## What would put a number on this charge?

Use the same stationary support and energy unit. Correct independently measured work for fields, loading, supports and controller changes. Name the total energies during the wait as follows.

| Reading | At B | At H | Weak loads besides the common equipment |
|---|---|---|---|
| E, early | Negative single | Neutral single | 2 |
| D, late | Double | Empty | 2 |
| R, reference | Empty | Neutral single | 1 |

The [finite balance](Supplier.lean) gives **E − R = (E − D) + (D − R)**. The first term is work for changing the order with electric costs matched. The second prices the donor against the actual blank. It must account for the removed charge and the external supplier on the same scale. Their absolute error bounds add. This comparison can also be made directly as E − R. No assumption that a double has twice a single’s energy enters the identity.

The replay measures the field part of the first contrast. No total work for either contrast is recorded. A reports exposure words 98 and 182 for its booking. H and B both carry the unacquired pair 65535, 65535. Those words cannot calibrate a proper-time difference. A field update alone gives no elapsed time. The records give no numerical rest energy, including zero.

**Why the second reading matters.** Adding any amount k per weak load shifts E and D by 2k and R by k. Every [registered operation in this menu](test_reference.py) preserves the load count. Even perfect fixed-inventory work leaves E − D unchanged while the proposed mass changes by k. Two separated copies shift by 2k, so their additivity residual cannot price the donor either. This result applies to these comparisons. An independent energy measurement for the same effective excitation could bypass this construction.

**Test of the Collider weight.** The separate radius-3,000 [work meter](https://github.com/muellerberndt/large-defect-collider/blob/33f0a2034a9d32d954c0a69feb614d87e5c643c7/docs/LSS/work-meter.js) starts at rung 2. Supplied donor and bank energies (2, 1) and (3, 2) give the identical full record of rungs 2, 4, 2, 4, 2. Changing only the donor from (2, 1) to (3, 1) gives 2, 6, 4, 6, 2. The detector resolves a difference. The native donor removal energy is absent. No energy from this other apparatus is transferred to the lead.

[OW-02](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) remains **Open**. Once a stationary excess is established for the dynamically selected localized excitation, one 511 keV calibration predicts 1,022 keV for two separated, noninteracting copies. Compare with independent joint work in a common apparatus that can resolve a close-pair interaction. Keep alternative modes and the supplier in the balance. The species remain tied on the present records.

## Reproduce

Release `20261203-electric-seams-v1`. Level 202 radius 7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Work control radius 3,000 manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The adjacent Collider checkout and mounted electric archive supply the inputs. From the research repository run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance.supplier ../large-defect-collider --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance/test_supplier.py
cd Lean
lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance/Supplier.lean
```
