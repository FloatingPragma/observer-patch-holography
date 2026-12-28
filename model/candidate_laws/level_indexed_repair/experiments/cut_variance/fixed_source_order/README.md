# Can observers hear the order of two equal deposits?

On one bounded Level 202 opening, observer 45 counted **two incoming payments** from sending its request through receiving the direct reply from 66 when home 4 paid first, and **one** when home 6 paid first. Observer 66 sent the reply at the same local credit as the request in both trials. Grant size, grant homes, the request and the reply protocol were identical. On two other openings the witnesses could still tell which home paid first, yet the early echo duration stayed the same. Once all the source work cleared, both source orders produced identical echoes and identical free-probe flights on all four openings. [Plan](PLAN.md) · [Readings](readings.json)

## What the observers did

The laboratory admitted one unit each at 0 and 2 and let them clear. It then admitted one each at 4 and 6, changing only which came first. Observer 1's first incoming payment triggered the second admission. In a separate copy of each eligible trial, 1 attached the identity of that first payer to its next outgoing ticket. A second observer received the code. The native replay checks that reporting the identity left every source payment on its ordinary door. Both ends record the source and report tickets. [Paired journals](books.json.gz)

In the exterior copies, the source carried no reporter code. Observer 45 used three new units and a fresh request marker. After recording the direct request from 45, observer 66 marked its next payments as replies. We matched the first marked direct 66 → 45 ticket. In 45’s own journal we subtract its receipt count at request issue from its count at the marked reply, including that reply. In 66’s journal we count any further payments it receives after the request and before it issues its reply. The two observers can match the tickets without synchronizing their clocks. Relating either count to elapsed time under that observer’s modular flow requires independent calibration. Each test used both ordinary reply service and three extra units at 66. A zero at 66 means no *incoming payment* between the named events. Each event still has its own journal entry.

| Opening | Who received 1's identification? | Receipts at 45 through early reply, 4-first / 6-first | Receipts at 45 after clearance, 4-first / 6-first | Payments in either complete late free flight |
| --- | --- | --- | --- | ---: |
| 1500 | 2 | 2 / 1 | 2 / 2 | 545 |
| 1501 | 4 | 3 / 3 | 1 / 1 | 840 |
| 1502, held | Neither first payment reached 1 | Gate unavailable | 3 / 3 | 1,491 |
| 1503, held | 2 | 3 / 3 | 2 / 2 | 1,312 |

The table uses ordinary service at 66. Three extra units at 66 preserved the early 2 / 1 difference on 1500 and all the order ties elsewhere. On 1500, 45's first fresh incoming payer was 68 with 4 first and 66 with 6 first. With the extra reply funding, 66 also distinguished the orders on its fifth fresh receipt. At the same journal entry 3903 and local credit 1949, its payer was 45 or 43 respectively. The [reader](check.py) matches each positive claim to an issue and a receipt with the same marker on the same door. The free-flight count includes the final issue to the absorbing boundary.

## What this establishes for excess gravity

The complete source inventory was one ordinary unit at **each** of 0, 2, 4 and 6 in either order. The unfinished work at the early test differed. The paid records place the two spendable units at **1 and 6** with 4 first, and at **1 and 4** with 6 first. An ordinary change in the distribution of unfinished work can therefore account for the early difference. The records establish a transient service effect. A conversion of receipt ticks to a light range, a physical mass or an acceleration would need independent calibration.

After clearance, every home's settled stock, ready door, credit, debit and issued-door counts agreed. The finite settling theorem predicts that the same grants in two legal orders give the same final stocks and hands and the same paying multiplicities. The past journals can still record two different histories. The new, unmarked unit released at 45 followed the same paid flight through its final absorbing door in both trials, including all local issues and receipts. The tested late direct-return journals likewise agree. [Settling theorem](../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean) · [Native acquisition](measure.py)

There is an exact information comparison on each opening with two source witnesses. If the laboratory selects 4 first with probability `p`, the payer label shared by 1 and its recipient has conditional entropy `−p ln p − (1−p) ln(1−p)` at this fixed opening and ordinary inventory. The laboratory supplies the mixing weights. Equal weights give one shared bit. Every function of the two enrolled **late** probe records has the same value for either order, hence for every mixture. The shared bit alone cannot predict a nonzero late contrast on these meters.

In a [matched-work follow-up](matched_work/README.md), the same two histories were compared with one spendable unit still at the same home in both orders. On 1500, 45 then counted two receipts through the reply in both histories. On all three eligible openings the complete enrolled return journals agreed, as did the combined service after adding one more unmarked unit at 45.

For OW-19 the [shared-record gravity theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) needs the normalized regional entropy contrast omitted by the ordinary source on a calibrated proper ball, the ordinary-source first law, fixed-volume stationarity and the area–curvature relation with their errors. One payer bit and these meters do not yet establish those premises. The experiment leaves the OW-19 assessment unchanged.

Run `python3 -I -S -B check.py` here to verify the tickets, the holders of unfinished work, and the archived readings with the Python standard library. Run `python3 -I -B measure.py` with NumPy and the [native engine](../../../engine.py) available to regenerate all four openings and compare every decompressed byte of the books.
