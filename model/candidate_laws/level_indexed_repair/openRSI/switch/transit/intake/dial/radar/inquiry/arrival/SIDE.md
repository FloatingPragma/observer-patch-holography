# Predict the dispatch before the sponsor reports it

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observer 23 learns of credit 4 at 19. How many more receipts at 23 precede the payment carrying that news to 40? Two other workers can predict the answer.

[Earlier wait bound](LEDGER.md) · [Signed records](side.json.gz) · [Check](side.py) · [Native comparison](side_native.py) · [Clock comparison](SPANS.md)

## The deciding issue

Use doors 00020001 with only 38 empty and 40 starting first as in the [control](LEDGER.md#test-and-deliberate-violation). At 38 give zero through six extra units after local entry 11, 12 or 13. Repeat both intake priorities and both traversal orders. Register each of 10, 38 and 40 separately with 19 and with 23 on copies. The eight signed books are identical across the six registrations at fixed settings.

At their own seventh receipts both 10 and 38 hear credit 15 of 23. The next two issues by 23 go first to 40 and then, if funded, to 10. Before that, one unit arrives from 40. Count the other replies from the sides.

* At entry 13, 10 has the opening unit plus seven receipts less six issues. It sends to 23 through door 0.
* At entry 12, 38 has seven receipts less five issues, plus any grant already delivered. Keeping one, it needs three spendable units to reach 23 through doors 1, 2, 0. Two extra units suffice. A grant after entry 13 comes too late.

Thus the next dispatch to 40 carries credit **18** if at least two units arrive by entry 12 and **17** otherwise. Both 40 at credit 6 and 10 at credit 8 read exactly that mark on all 42 settings, 20 high and 22 low. At fixed priority 10 has the same signed prefix through this reading in every case. The two records report the same dispatch credit via separate issues.

Observer 23 first learns 19's credit 4 from 38 at credit 14 in ordinary priority and 15 in reversed priority. Observer 40 first hears 4 at credit 6 in both. Thus waiting at 23 takes three or four of its receipt ticks in one order and two or three in the other. This comparison measures no duration between adjacent issues.

## Check on the unpulsed panel

For each relay, 8 or 23, consider issue $j$ to its sponsor immediately following the two side issues when both recipients heard relay credit $j-1$. Those two issues used the same intake. The relay retains one unit. Its next intake supplies one sponsor payment and one payment per immediate side reply. Therefore its credit on dispatch is $j$ plus the number of replies. With a reply the next side issue carries that credit too.

Read each side's last receipt in that intake. With a resident unit, consecutive receipts form one block since the next opportunity spends every extra unit. At a vacant side the first receipt can be adjacent to one in another intake. In the 32 such comparisons the first door goes to the collector and even a second receipt in the same intake cannot pay the relay. In all cases the opening, earlier signed entries and closing balance determine the reply.

Across the [3,240 releases](LEDGER.md#test-and-deliberate-violation), 103,432 comparisons give zero replies and 32,036 give one. All 135,468 dispatch credits reconstructed from the signed contacts agree. These counts use matching by door and ordinal, separate from the registered readings above.

Run `python3 -IBS side.py` here. With model dependencies, `python3 -IB side_native.py` repeats the registrations.
