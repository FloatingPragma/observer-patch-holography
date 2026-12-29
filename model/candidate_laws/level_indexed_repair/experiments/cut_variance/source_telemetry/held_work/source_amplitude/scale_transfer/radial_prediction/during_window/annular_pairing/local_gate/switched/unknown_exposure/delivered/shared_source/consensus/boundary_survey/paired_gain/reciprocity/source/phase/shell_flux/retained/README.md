# Weighing admitted work before it clears

Observer 24 could make **473 payments after its first receipt, versus 472 before**. The receipt came from 13 when home 4 supplied the unit, and directly from 43 when home 43 supplied it. At that cut the unit was still inside the region. Boundary payments alone gave the wrong number of admissions in both cases.

On bounded Level 202 opening 1500, annular placements 10 and 11, stop each route on its first arrival at 24. Homes 4 and 24 lie in contact shell 6 around observer 0. Home 43 lies in shell 7. The ball through shell 6 contains every home linked to 0 by at most six contacts. Both placements gave the following readings.

| Source preparation | Outward payments through boundary 6 | Inward payments | Extra payable work held inside | Admitted in ball 6 | Admitted in ball 7 |
|---|---:|---:|---:|---:|---:|
| Blank | 0 | 0 | 0 | 0 | 0 |
| From 4, stopped at 24 | 1 | 1 | 1 | 1 | 1 |
| From 43, stopped at 24 | 0 | 1 | 1 | 0 | 1 |
| From 4 to 24, plus one still held at 43 | 1 | 1 | 1 | 1 | 2 |

For any set of homes, every internal payment reduces the payer's balance and increases its peer's by one. The two changes cancel when added. Hence **work admitted inside = outward payments − inward payments + change in work held inside**. Taking the difference between adjacent balls gives admissions to an individual shell. The reader applies this identity to all nine balls on all eight cuts. A boundary contact appears once, using one endpoint’s own journal. Both original donor journals are absent from every measurement. The verifier combines the participating observers’ journals offline. Delivery of the entire comparison to observer 0 was outside this test.

**How the retained balance was measured.** On separate copies before and after each cut, permit just one enrolled station to pay repeatedly, with no grant or incoming replenishment. Count successful issues until the next attempt is refused by the registered native service. For 4 and 43, all three neighbours report the actual receipts. For 24, use its issue journal and check receipts at its reporting neighbours. Observer 4 could pay 307 times throughout. Home 43 could pay 545 times, increasing to 546 only in the silent-storage control. At other reporting homes, receipts less issues give the change in balance under the specified two-donor preparation. None of these measurements changes the original transport record.

**What could still be hidden.** Leaving an extra unit at 43 changed neither the visible transport journals nor the spending records at 4 and 24. Its neighbours' extra receipt on the independent spending test distinguishes the two preparations. If the apparatus cannot release and weigh work at a silent home, unmeasured storage there can remain ambiguous. These shells count contacts. Interpreting the measured work as a static gravitational source would require its own physical calibration and implication to ranges, motion or light.

Run `python3 -ISB read.py` to verify the [stored readings](readings.json) against [the raw journals](books.json.gz). Run `python3 -IB acquire.py` with NumPy to recreate the preparations, the stopped routes and all spending tests. For a copy outside the experiment tree, supply `--phase` pointing to the enclosing `reciprocity/source/phase` directory.

[A payable source while every balance is released](ordinary/README.md)
