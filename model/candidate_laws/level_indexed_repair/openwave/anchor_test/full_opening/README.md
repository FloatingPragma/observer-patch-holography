# Can W buy the same job for less after every surplus has left?

**2a · OW-02 and OW-03.** Yes. Two earlier releases each save one grant on W’s later job. Together they save two. All 38 working stations remain occupied throughout. In a separate control **every receipt clock agrees** at the cut, yet W’s price differs by one. A payment to collection explains the difference.

[Native books](books.json.gz) · [Results](RECEIPT.json) · [Independent replay](read.py) · [Acquisition](acquire.py) · [Earlier test with vacant traps](../README.md)

## What W checks

Use level-indexed repair v0.1 on the [whole Level 0 opening](../../free_persistence/README.md), placement 1, seed 5007. Each worker starts with four units and settles to one. On copies of this same opening, give one grant at 2, at 34, at both in that order, or at neither. Clear after **every** grant. Each extra unit reaches collection. Nobody adjusts a door.

W is worker 35. It starts at credit 54. After preparation, try zero, one or two grants at buyer 13 on separate copies. Then give the same probe grant at 18. W must remain silent through preparation and bidding. During the probe W must receive from 28 at credit 55, pay 22, receive from 22 at credit 56 and pay the collector. Both working contacts have matching tickets. Only W records the final issue.

| Earlier grants | Observer 3’s credit before bidding | W’s payers on the probe without bidding | Least bid at 13 | Final doors differing from the winning pair |
|---|---:|---|---:|---:|
| None | 97 | None | 2 | 13 |
| 2 | 98 | 28 | 1 | 4 |
| 34 | 98 | 28 | 1 | 10 |
| 2 then 34 | 100 | 28 then 22 | 0 | 0 |

On the pair the probe follows 18 → 31 → 28 → 15 → 28 → **35** → 22 → **35** → collection. An unnecessary grant at 13 delivers W’s entire sequence **before** the probe. W then hears nothing during the probe. The laboratory supplies the cuts and the probe. A clock here counts incoming payments. No elapsed duration is assigned to silence.

**No cheaper bid elsewhere.** With no preparation, try one grant at each of the 38 workers on separate copies. Across bid and probe combined W hears only 28 on 32 copies and nothing on six. No copy supplies the necessary receipt from 22. For any fixed funding, [legal clearing orders](../../charge/coverage/all_sites/README.md#why-the-result-covers-every-site-on-any-finite-such-screen) give the same directed counts. Changing timing cannot create the missing ticket. With either single preparation the zero bid fails. Thus the measured minima also hold when the buyer may fund any working station.

**A stronger task gives a different restriction.** Ask for the same final holdings, ready doors and next service lane as the winning pair. Paying 13 leaves the discrepancies above. Funding the missing original donors instead attains the same minimum, restores that endpoint and matches all final receipt counts. Of all 741 unordered two-grant preparations, repetitions included, only {2, 34} followed by the probe reaches those final doors. This census uses the service rule. Reversing 2 and 34 also passes in the native books. The matching endpoint uses the same cumulative inputs. It supplies no independent exchange rate.

## When all the receipt clocks agree

On these four preparations 3’s credit predicts W’s price. Try another preparation. Pay 25 and clear. On a second copy also pay 32 and clear. At its credit 55 worker 32 immediately sends the extra grant to collection. This is the only extra payment. The laboratory knows the extra admission, and 32 records the debit. **All 38 workers have identical incoming words and receipt counts across copies.**

The next probe from 18 shares its first 30 payments through arrival at 32. On the first copy 32 pays collection. On the second it now pays 21, who pays 22, who pays W. W’s second receipt completes the job. From the first cut, exactly three of 38 one-grant locations buy it, namely 21, 22 and 32. From the second cut no bid is needed. Even pooling every receipt clock cannot price this job without further records.

## How long did the same purchase take?

[Observer 22's two echoes](ECHO.md) distinguish fixed hop durations from a clock based on 22's own payments alone. The second route adds six round trips at the same bid. A turn-dependent wait still fits the same receipt clock.

## Scope and replay

This is a retrospective comparison. We selected the sites and job by searching known routes. The laboratory supplies the releases and clearance. Earlier payments change later routing while the working inventory returns to one everywhere. The two savings establish replaceability for a specific task. They do not establish two localized surviving products, physical rest energy, a clock rate or a new OpenWave award. The final repair law remains open.

Run `python3 -IBS read.py` here. It checks the [original paid opening](../../charge/coverage/signed_exits/arrival/books.json.gz), reconstructs each one-surplus trajectory from the measured door responses and compares every new compact entry and next lane. In the results, negative entries are issues and 38 denotes collection. The two intake priorities each have 88 programs. The archive stores one copy per priority after both traversal orders agree. Each program lists the pre-probe grants, then the next lane and local hexadecimal books after each grant including the probe. Absent stations made no entry. Run `python3 -IB acquire.py` with NumPy and a C compiler to repeat both traversals. [Checksums](MANIFEST.sha256)
