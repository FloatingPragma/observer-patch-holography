# Can Ada receive the clock mark carried by a caught payment?

Yes, on this Level 5 preparation. When station 1574 forwards its retained reading to Ada, her journal shows a Bea credit **one newer** than when the relay receives the same funding locally. The reading depends on the incoming history. A positive source and the neutral source still give identical records throughout the selected laboratory and both messenger trials.

## At 1574's 2,320th credit

The [parent experiment](../README.md) caught the same 1571 → 1574 ticket after four different grants. We reran the entire opening with seed 87491 and placement 1, including 83,561,081 payments before clearance. We admitted the one grant at each donor in a separate copy of this cleared bank. We retained the original record pages, clocks and journals and checked every subsequent payment against the [archived source journey](../../README.md) up to this ticket. Station 1571 issues it at its debit 2,322. The “sign” below is the independently calculated ternary source response, oriented at donor 0.

| Donor | Source response | Payments from grant through catch | Ada and Bea marks retained by 1574 | Ada's final credit | Bea credit in Ada's public journal, forwarded / refill | Extra grants per arm | All messenger payments, forwarded / refill |
| --- | --- | ---: | --- | ---: | --- | ---: | --- |
| 0 | positive | 284 | 2,658 and 2,671 | 2,659 | 2,671 / 2,670 | 90 | 192 / 191 |
| 4 | negative | 274 | 2,658 and 2,671 | 2,659 | 2,671 / 2,670 | 93 | 195 / 194 |
| 10 | positive | 250 | 2,655 and 2,668 | 2,656 | 2,668 / 2,667 | 89 | 191 / 190 |
| 2 | zero | 256 | 2,655 and 2,668 | 2,656 | 2,668 / 2,667 | 89 | 191 / 190 |

Before the catch, 1574 retained the marks 2,643 and 2,657. The receipt increased these numbers by 15 and 14 or by 12 and 11. Its ten page slots retained the same nine filled entries and one empty slot in all four trials. The complete public journal at 1574 has 4,643 entries and agrees across all four. Ordinary stations' public journals omit the copied clock pair. We first recovered those marks by replaying the continued bank and then tested whether a named observer could receive one.

## A paid report and its control

The caught surplus pays 1573 on 1574's first job in **both** arms. In the forwarding arm, a new grant at 1574 funds its next job to 1569, which takes the newer marks. In the control, a grant at 1569 funds the same continuation there. Holdings then agree and the subsequent list of requested grants and paid contacts is identical within each matched pair. The courier apparatus activates each successive relay and supplies a grant when a turn would otherwise be unaffordable. The totals above include the payments needed to turn toward the next relay.

The fixed 101-hop path from 1569 ends with 4097 paying Ada (observer 0). We used the clocks on **all four source trajectories** to select that path. We excluded relays already carrying a Bea mark newer than Ada's pre-report mark so that unrelated fresher contacts would not obscure the control. These are access trials on the four enrolled preparations. No unseen donor was used to test path selection. Bea receives no intervening payments.

Ada can compare her final incoming public ticket with the matched refill ticket. On each pair, the payer, local credit and directed contact ordinal agree. Only the reported foreign credit differs. Ada already sees two different dates in the refill controls. The extra one-credit increment establishes that forwarding from 1574 delivers the newer Bea mark in each pair.

## What can the observers identify?

We compared the complete public journal digest, every post-clearance local payment and receipt with its retained readings, and the final holdings, door, clocks, labels and page copies at seven stations (1574, 1571, 1573, 1569, 834, 839 and 857). All seven public journals individually agree across donors. The copied marks at the first three stations distinguish the two date pairs in the table. The other four retain their opening reports.

The positive donor 10 and zero donor 2 have **identical seven-station reports and identical entire returned messenger records** in both arms. This includes their funding and payment lists, bilateral journal words, opening relay clock marks, dated relay receipts and Ada's complete final public receipt. No function of those records can assign these two sources different signs. Donor 0 and donor 4 give the same pair of displayed foreign dates, but differ in messenger costs and Ada's journal version. Upstream, 4097 takes part in eight events before the catch for donor 0, four for donor 4 and zero for either donor 10 or 2. The grant site itself can distinguish its own enrollment. The collision concerns the specified readings. A detector for electric charge on the isolated caught product remains open.

## Reproduce

Run from this directory. The first command uses only the Python standard library. It checks the source calibration, local tickets, funding, both ends of the courier payments, copied marks and the exact positive/zero collision. The second uses NumPy and the reference native engine to rerun the full settlement and both courier trials; it checks the decompressed archive byte for byte. The compressed archive stores complete courier books, local event reports and SHA-256 digests of the ten expanded public journals at the catch.

```sh
python3 -IBS read.py
python3 -IB acquire.py
```
