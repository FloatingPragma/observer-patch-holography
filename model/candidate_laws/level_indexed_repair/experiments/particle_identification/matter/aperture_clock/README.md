# The same collector ticket can follow opposite readings on an interior clock

**The scientific payment reaches observer 369 on its first receipt in one preparation and its second receipt in the other.** The payment in both cases is ticket (328, side 0, ordinal 1). Observer 369 compares its arrival with an independently released standard. Farther downstream, outlet 272’s entire compact book agrees across the two preparations, including the collector payment at its own entry 2, credit 1. This gives the [all-donor outlet calibration](../../../collective_current/signed_source/calibration/README.md) a complementary instrument on a prepared complete Level 202 sphere. [Forecast](PLAN.md) · [32 native book sets](books.json.gz)

## Prepare one change using a paid local contact

Numbers here denote twice the physical triangle number plus the register lane. The interior clock 369 is at triangle 184, lane 1. Outlet 272 is at triangle 136, lane 0. Its side 1 pays the unprotected physical collector 279. All working registers start with one resident except for two vacant receivers, 328 and 369. All input marks on the guides are zero. The guide geometry, initial ready sides, reserve and common launch stage are supplied. At a fixed priority the ready sides, stocks and receiving order are identical before priming.

One prime from 335 fills 328 on ticket (335, 2, 1). Alternatively a prime from 1841 fills the same vacancy on ticket (1841, 0, 1). Both cost exactly one paid contact and settle. At its first receipt 328 identifies the setting by its payer. Only the second primer advances 1841’s paying door. Once the primer has cleared, launch the same unit from 1806. In both arms it follows 1806 → 1801 → 1888 → 1841. From there the short route goes directly to 328. The long route goes 1841 → 1846 → 1843 → 332 → 335 → 328. Both then pay 369 through the same directed ticket. All intervening receipts match the preceding payer’s notebook. The standard travels down a separate guide to 369 from 374. The two paths first meet at the timing aperture.

## Which payment arrived first?

Observer 369 calls its comparison +1 if 328 pays before 374, and −1 for the reverse. The decision uses its two positively identified incoming payers. Each is recorded on 369’s own clock. Which release funded each input is determined along the separate paths up to their meeting. The reader can recover the sign from the aperture book alone. [Local reader](aperture.py)

| Independently released standard | Scientific flight of five payments | Scientific flight of nine payments |
|---|---|---|
| Three payments | Standard first (−1) | Standard first (−1) |
| Seven payments | Scientific first (+1) | Standard first (−1) |
| Eleven payments | Scientific first (+1) | Scientific first (+1) |

With the seven-payment standard and descending priority, the full compact books of 369 are `04 03 00` and `03 04 00`. The last word in both books is the payment to 272 at credit 2. At 272 the two words are `04 01` in both cases. They record the receipt from 369 on entry 1 and the collector debit (272, side 1, ordinal 1) on entry 2, both at credit 1. Ascending priority changes 272’s shared book to `03 01` and gives the same clock verdicts. With either source alone, 369 receives just one unit and stays occupied. With both shuttered it receives nothing. Neither control causes a collector debit. [Routes, dated tickets and outlet readings](readings.json)

The earlier all-donor result concerns the positions of missing and additional terminal tickets on two complete Level 0 preparations. Here a different meter distinguishes the priming histories even when the entire compact book of a physical Level 202 outlet agrees. With the seven-contact standard and equally likely primer settings, 369 identifies the setting on every trial. Any detector given only 272’s identical book and the same prior information succeeds with probability at most one half. The native measurement is an order of arrivals. Its sign changes when a paid primer advances the switch and the scientific flight takes four additional working contacts around a hexagon. At the central setting it crosses the seven-payment reference. This accounts for the observed change on one freely followed input. An intrinsic charge of either sign, an electric work scale, proper elapsed time and momentum transfer require additional calibrations. Once both payments have reached 369, the outgoing unit’s funding origin is ambiguous.

## Complete-sphere scope and reproduction

Use the actual recursive sides and physical collector rule of the [whole-sphere outlet comparison](../../outlets/full/README.md). All exterior working stations have at most one resident and cannot initiate a payment. Every reached site's three physical sides and their locations in the kernel are checked. All working issues have matched receiver tickets. Every terminal issue must map to a physical collector. Induction on the next service therefore extends these journals to this prepared complete sphere through settlement. The finite number of paid contacts is a property of each observed route. The service schedule supplies a common launch phase for comparing races.

From this directory, `python3 -I -S -B aperture.py` scores the local clocks and outlets using only the standard library. With Python 3.11 or later, NumPy and a C11 compiler, `python3 -I -B check.py --acquire` regenerates all 32 journals and compares their exact content and the published readings. [Geometry, acquisition and bilateral checker](check.py)
