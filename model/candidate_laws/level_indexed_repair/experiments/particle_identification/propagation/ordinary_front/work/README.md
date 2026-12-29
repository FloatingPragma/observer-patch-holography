# Whose work reaches the 95-contact receiver?

A separate receiver 92 working contacts from the same source [detects a delayed change of work](reach/README.md) on its receipt 658. The [uniform stock-four solution](BULK.md) explains how the first bit can arrive through already funded contacts.

**On its 45th receipt, A can read a distant source choice and immediately pay J one unit. Changing the source’s initial funding changes the news on that receipt. A can pay the same task even when the source started with zero.** Withholding the immediate transfer from J leaves A unable to pay.

The enrolled event is passage 8 in the ordinary bounded Level 202 opening, with stock four, seed 1477, the five original marked sources and 3,226 triangle homes. S is the original source of bit 2. On the unmodified run its signal reaches A in 95 contacts, saturating the shortest-path bound even on the complete geometry. The modified settlements here use the bounded opening. J, A and B are identified by physical register in the earlier passage and in this archive. [Original observers and chronology](../../../joint/pair_line/return_scan/natural/information/README.md) · [Intervention plan](PLAN.md) · [Native records](books.json.gz)

### A positive source test and a positive work test (2a, 2b)

The three neighbours of S are 94, 96 and 96 working contacts from A. Only side 0 toward U can transmit bit 2 to A by the 95th service. Let S pay none, one, two or all three of its first doors. Each choice of a single door and each pair is tested. Each arm is repeated with the label erased. An additional five-unit arm tests saturation of the first service. The 18 preparations compensate any change in stock at a separate register 103 contacts from A, outside the causal past of the four observed payments. All other stocks and hands match.

| Actual test | Side 0 paid and bit present | Side 0 unpaid or bit erased |
| --- | --- | --- |
| A’s 45th receipt from J | word `fc`, bit present | word `ec`, bit absent |
| A’s next issue to J, number 48 | word `f9`, bit present | word `e9`, bit absent |
| Tasks A could pay just before / just after receipt 45 | 0 / 1 | 0 / 1 |
| J’s receipt for that task | credit 63 | credit 63 |

At **U**, spending all available work on a fresh copy after its first intake gives **six ordinary payments if S paid side 0, five otherwise**, with the same result on erasing the bit. At **A**, the work tests give 0,1,0,0,0 payable tasks across the four contacts. At J they give 1,0,1,0,1. B can pay once after the third contact. The original A receipt and subsequent return use the same paid doors across the funding choices.

Immediately before the original encounter A has one resident and **zero spendable surplus**. Offer it its task and it refuses. On a fresh copy of that cut, allow only J to make its ready payment. J’s issue 65 becomes A’s receipt 45. A can then pay once, on its issue 48 and J’s receipt 63. Both tickets match the unrestricted run. This test withholds J’s payment on one arm. The interventions and destructive price tests use separate copies and supply no grant to A.

### All initial source stocks through A’s 71st receipt

Leave the rest of the ordinary opening unchanged. For any nonnegative initial stock and any of the three initial doors at S, **the sequences of payers and payees at A, B and J agree through the first 256 services**, within the implementation’s supported funding range. A has then made 74 issues and received 71 payments. The message payloads can differ. A reader using only these local mechanical histories, or local work and ready-door prices at their cuts, cannot infer the initial funding at S. The service numbers describe finite simulation cuts; the observer dates are their own issue and receipt numbers.

Write F for a station’s cumulative issues and I for its cumulative incoming payments before its next issuing visit. With opening stock s its new issue count is

```
F' = max(F, min(F + 3, s - 1 + I)).
```

This is nondecreasing in F, s and I, including s = 0. If a given side is the r-th door to pay, numbered 1, 2 or 3, its cumulative issues after F total payments are exactly floor((F + 3 − r)/3). That is nondecreasing too. The incoming count at each station is the sum of the directed counts from its working neighbours. Induction over the alternating visits bounds every station’s issue count and **every cumulative directed contact count** between the zero-source-stock run and a saturated-source run for each fixed first door.

Stock 385 suffices for all 128 source visits, even without any receipts. Each visit then pays all three sides once. These per-side upper bounds apply to every larger stock and every possible first door at S. Changing the order of those three issues cannot alter which neighbours get paid in that service; the receiver processes its own fixed order.

At every one of the 256 cuts, the three zero-stock runs and the saturated run gave exactly equal counts on all incoming and outgoing contacts at A, B and J. The bounds force these counts for each intermediate stock. Fixed receiver priority and fixed local door order recover the mechanical words. Separate held runs with 37 units and first door 2, and 389 units and first door 0, reproduce the same three local mechanical books. The finite-time bound is specific to these sites, openings and times. At the first neighbour U, the lower and upper books differ. U nevertheless starts with four units, enough to issue on all three doors on its first turn even if S pays nothing. A source bit can advance with those already funded payments.

These records establish a locally spendable unit accompanying a front that transmits source information. Its purchase at A responds to the last payer. Changing the initial amount at S cannot modulate the measured work at A on this finite domain. Identification with the energy of an electromagnetic quantum requires an independently calibrated coupling to that excitation.

Run `python3 -IBS read.py` to check the original passage, the bilateral payment words, the local task prices and the bounding histories. Run `python3 -IB acquire.py` to reproduce the acquisitions. [Reader](read.py) · [Acquisition](acquire.py)
