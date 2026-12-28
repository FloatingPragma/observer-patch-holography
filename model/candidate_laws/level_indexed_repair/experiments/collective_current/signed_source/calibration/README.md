# Can a different outlet calibration restore opposite responses?

**Only a meter that gives all six outlets the same score passes both openings.** Such a meter reads zero displacement for every donor. All 38 working donors were tested on each opening, with the three- and four-grant histories of the earlier experiment reproduced for donor 8. Each fresh fork used three background grants plus zero, one or two at the tested donor. All six collectors reported through clearance. The four no-donor baselines were reused within their own background and opening, giving 308 distinct runs. [Registered protocol](PLAN.md) · [All ticket locations, local clocks and exact certificates](results.json)

Assign arbitrary real values to outlets 32 through 37. Let the relocation of one background grant from 0 to 1 change the score of the missing ticket by Dm and the score of the added ticket by Dp. Equal and opposite requires Dp + Dm = 0 on every donor. Both scores use the location of an actual terminal debit in the arm containing it. The ticket key comprises issuer, door and ordinal; its local entry and receipt credit are retained.

| Trials | Exact rank across six scores | Scores that survive | What those scores actually read |
| --- | ---: | --- | --- |
| Calibration, seed 1901 | 4 | Outlet 35 can differ from the common value at the other five. | Both shifts vanish for all 38 donors. |
| Held, seed 1879 alone | 4 | Outlet 33 can differ from the common value at the other five. | Both shifts vanish for all 38 donors. |
| Both seeds together | 5 | One common value at all six. | Every shift vanishes. |

**A held success and six failures.** Before acquiring the held two-grant trials, we fixed the nonconstant score that distinguished outlet 35 on the calibration opening. For held donor 0 the one-grant data predicted the added outlet would go *into* 35. The actual pair was 32 → 35. Each paid side 1, ordinal 23, at its own entry 133, credit 65. Across the complete held menu the score forecast passed **32/38**, including 16 of 20 nonzero predictions. Donors 16, 26, 27, 30, 32 and 36 failed. The complementary score gives the same decisions. The original +1 at 32 and −1 at 36 reproduces the published donor-8 shifts of (+2,−1) and (0,−1). [Forecast frozen before the held two-unit acquisitions](forecast.json)

## Five comparisons suffice, even with a donor-specific gain

Allow any positive relative gain for each donor and opening. Whenever the **same missing ticket** occurs in L and R, its change is zero for every calibration. The two added outlets must then have equal scores for an opposite response. In all 41 such comparisons the missing record agrees even on the issuer's entry, credit and raw paid word.

| Seed | Donor | Missing outlet in both arms | Added outlet L → R | Required equality |
| --- | ---: | ---: | --- | --- |
| 1901 | 4 | 32 | 36 → 33 | f36 = f33 |
| 1901 | 7 | 33 | 36 → 32 | f36 = f32 |
| 1901 | 28 | 36 | 34 → 32 | f34 = f32 |
| 1901 | 37 | 32 | 37 → 36 | f37 = f36 |
| 1879 | 36 | 36 | 35 → 34 | f35 = f34 |

The last comparison connects the outlet left free on seed 1901. Observer 36’s missing debit is entry 136, credit 66, in both arms. On L, 35’s added debit is entry 133, credit 65. On R, 34’s is entry 135, credit 66. All use side 1. The missing ticket is ordinal 24. Both added tickets are ordinal 23. Five independent equalities suffice and are minimal for the equal-gain equations: fewer than five linear conditions on six real scores always leave more than the common offset. The five displayed equalities also form a minimal connecting tree among the identical-missing comparisons.

The identical-missing comparisons alone give components {32,33,34,36,37} and {35} on 1901; on 1879 they give {32,34,35,36}, {33} and {37}. Across both, every outlet is connected. The reader additionally enumerates all weak orderings of the scores on each opening. A positive gain can match a pair precisely when both changes vanish or their signs are strictly opposite. This recovers the two individual families shown above and the constant family on both.

The exclusion covers **one fixed scalar value per terminal outlet**, read through the relative location of a missing and an additional ticket under these background changes. Another source preparation or an instrument reading the incoming history, exchanged work, local clock or travel direction tests a different observable. There is presently no electric-charge or force calibration for these outlet scores.

The complete clock test lets the detector assign any score to each of the 27 observed combinations of station, credit, entry and paid ordinal. Two donors admit a nonzero opposite response. The other 74 give zero throughout this family. [Clock gates and independent gain controls](clock_readers/README.md)

## Reproduce

From this directory run the following. The native acquisition requires the candidate’s dependencies; the algebraic reader uses standard Python. The held acquisition verifies the forecast input fingerprints before it admits any doubled donor.

```sh
python3 -B record_scan.py calibration
python3 -B record_scan.py held-reference
python3 -IBS analyze.py forecast
python3 -B record_scan.py held-double
python3 -IBS analyze.py results
```

**A clock-sensitive control survives.** After examining the records, assign one to a terminal payment by 34 at its own receipt credit 65 or 67, and zero to every other payment. For held donor 34 on seed 1879, all four debits use side 1. In background L the missing ticket is at 35 (ordinal 23, entry 133, credit 65) and the added ticket is at 34 (ordinal 24, entry 139, credit 67). In R the missing ticket is at 34 (ordinal 23, entry 134, credit 65) and the added ticket is at 35 (ordinal 23, entry 133, credit 65). The meter therefore gives shifts **(+1, −1)** here and **(0, 0)** on the other 75 comparisons. This post-hoc result bounds the exclusion to outlet-only scores. An independent calibration would be needed to read these clock windows as an electric response. Run `python3 -IBS clock_control.py` to verify all 76 comparisons. [Receipt check](clock_control.py)
