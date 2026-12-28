# A paid reserve counts successive mobile shortages

At physical observer (1017,1) on the complete Level 202 sphere, one preloaded unit absorbs the first of three incident one-unit shortages. Two preloaded units absorb the first two. After the reserve is exhausted, a different observer records each surviving shortage on a subsequent positive intake. In a separate donor configuration a single downstream observer recovers the preloaded amount from its own three intakes. [Registered tests](PLAN.md) · [Readings and tickets](readings.json)

## 1 and 2a · Three sources and an independently funded trap

Write a physical register as twice its triangle number plus its lane. The trap is 2035. Its three source paths are 2044 → 2035, 1936 → 1943 → 1940 → 2035, and 1622 → 1617 → 1992 → 2033 → 2038 → 2035. The source switches independently leave one unit unfunded on an otherwise saturated initial payment or supply the full amount. The intermediate stations confirm the missing predecessor through their other actual receipts and ensuing payout. The prepared ready sides guide the three inputs. Ordinary service continues after release.

In the primary preparation 2044, then 1940, can each receive one unit from an admitted reserve and make a real payment into 2035 before release. The matched deposit tickets are (2044, side 2, ordinal 1) and (1940, side 0, ordinal 1). The trap records them at its credits 1 and 2. Preparing the donors one side earlier when they make their deposit gives precisely the same ready doors at release, with the same balances everywhere outside the trap at a fixed source setting. The preload is independent of the source switches.

| Deposits | First incoming shortage | Second incoming shortage | Third incoming shortage | Trap credits at the three payouts | Units left after each |
|---|---|---|---|---|---|
| 0 | 2044 sees it | 1940 sees it | 2038 sees it | 2, 4, 6 | 0, 0, 0 |
| 1 | Absorbed | 2044 sees it | 1940 sees it | 3, 5, 7 | 0, 0, 0 |
| 2 | Absorbed | Absorbed | 2044 sees it | 4, 6, 8 | 1, 0, 0 |

An absorbed shortage has two incoming payments and a full three-payment payout. The three neighbors confirm all three payments. A transmitted shortage has two incoming and two outgoing payments. Its designated downstream receiver counts the other positive receipts of its intake and closes that intake by its own next payment. For example, in the two-deposit case 2044 receives from 2021 and 2047, and makes its next payment at credit 8. The missing payment is from 2035. In the no-source controls the trap receives and pays all three doors on every visit, preserving each preload.

If the trap begins a visit with `r` unused reserve units and `k` of its three usual incoming payments are missing, it pays the first `min(3, r + 3 − k)` doors. The reserve remaining is `max(r − k, 0)`. The outgoing neighbors record exactly `max(k − r, 0)` missing payments. Opening funding, matched deposits and subsequent receipt or issue counts fix every quantity in this application. Each absorbed shortage costs one reserve unit on this flow. Its physical energy and particle species remain open.

## 2a · A single downstream observer counts a reserve supplied by others

In the held comparison the depositors are 1940 and 2038. Observer 2044 takes no part in preloading. With all sources enabled it reads its first three successive intakes, each closed by an actual issue. Every one contains receipts from 2021 and 2047. Exactly one lacks a payment from 2035. The first, second or third such intake identifies zero, one or two deposited units, respectively. This detector uses only 2044's own words. Its calibration requires the enrolled three-pulse train.

## 2b · A control that separates a new source from a returning shortage

All eight source patterns were crossed with all three preloads. Two empty-trap controls have an additional missing payment from 2044 on the third intake. With only the middle source enabled, the trap's second intake is missing a payment from 1940. Its second payout omits 2044. At 2044 the short intake closes after payments from 2021 and 2047, and its own next payout omits 2035. The trap thus receives a returning shortage with the third source disabled. With the middle and last sources enabled, the third intake is missing both 2044 and 2038. All other measured incoming contacts in the 24 primary trials match the enabled sources. The capacity relation above applies to the actual number arriving in all 72 measured trap intakes. An extra downstream click cannot by itself establish an additional independent source.

## Reproduce

Run `python3 -I -B check.py` in this directory to decode the archive and verify the local readings. Add `--acquire` to regenerate all 24 primary and three changed-donor preparations on physical collars of radii 16 and 17 and compare their bytes. The edge of the readout lies at radius seven, and at most nine ordinary half-services follow the localized preload. A boundary change can propagate by at most one contact per half-service, and both collars produce identical participant notebooks. These computational limits do not date any observer's measurement. [Checker](check.py) · [Native station books](books.json.gz)
