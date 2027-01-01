# H can date a payment that both report streams miss

**2a and 2b · Level-indexed repair v0.1.** H 662999 learns exactly the same X and Y report numbers, dates and round trips on two copies. Yet P 662994 needs **76 grants on one and 77 on the other** to buy the same 360 issues. A second pair changes the price at D 663006. H can distinguish the copies by checking whether it paid anyone between two successive receipts from P.

[Selection and replication plan](PLAN.md) · [Native records](books.json.gz) · [Independent replay](check.py) · [Earlier prediction given a schedule](../BOTH.md)

## What the observers compare

Use one bounded Level 202 placement. P, H and D start with 321 units each. In the [FS opening](../../../README.md) F receives two units at P’s eighth intake. In VS, F gets one and Y two. Both give S one unit at 16. P counts receipts from H, H counts receipts from P and D counts its completed triples with intake. Once after intake 32, P spends three more units, one at each door. H sees one extra receipt. We hide the position of the command.

Each row below compares two positions. Both commands precede the price check. Entries give the earlier command first. X and Y use separate registrations on identical payment histories.

| Opening | Command after P intake | Later X, Y reports | Price cut at P and D | H’s receipt count at cut | Grants at P | Grants at D |
|---|---|---|---:|---:|---|---|
| FS | 38 or 39 | 12, 25 | 40 | 41 | 76 or 77 | 85 on both |
| VS | 35 or 36 | 12, 24 | 37 | 38 | 74 on both | 82 or 83 |

Later reports start after H’s 32nd receipt from P. The replay checks equality of the **entire lists** through receipt 129 within each pair, including dates and round trips before and after the purchase. The [earlier opening readings](../BOTH.md) agree too. No function of those readings and lists can give both prices correctly. The prices agree again at cut 128.

## The missing observation

In FS ask H whether it made an issue between receipts 39 and 40 from P. In VS use receipts 36 and 37. **No** identifies the earlier command, **yes** the later one. This bit is available before the purchase.

Ordinarily H pays all three doors between successive P receipts. After P’s intake $j$, H has already issued that triple. P’s extra payment and its next ordinary payment then both reach H before H issues again. Thus receipts $j+1$ and $j+2$ have no H issue between them. The replay checks all 128 gaps on each copy. Exactly one has this property.

Use H’s answer in the earlier calculation, retaining its opening readings, known doors and D’s [reference income](../../../../../../books.json.gz). In FS, F has paid P 31 versus 30 times by the cut. In VS, F has paid D 29 versus 28 times. The affected buyer spent the same amount on both copies. One fewer receipt therefore costs one extra grant. The calculation predicts both streams and all 16 price pairs. This resolves command timing on these releases. Proper duration and physical energy remain open.

## Replay

Run `python3 -IBS check.py` here. It reconstructs 79,706 delivered payments through settlement and checks both registrations and every purchase. In the [native environment](../../../../../../README.md#replay), `python3 -IBu acquire.py` repeats the four histories in both traversal orders and both registrations. [Acquisition](acquire.py) uses the original trial with the indicated schedule. The two pairs were selected after exploration. The archive records the replication.

SHA-256 of the decompressed JSON is `fb836fd1b5686a58870dda92e04727f0df271f8644446ba448301dd10944410b`.
