# Which payment came first?

At each of six held survey cuts, observers weighed one unit of work. Its source was restricted to home 4 or home 43. The source meter used boundary exits and the other homes’ incomplete turns. Two receipts in a later probe gave an independent answer. When the source was 4, the receipt at 45 preceded the receipt at 66. When it was 43, the order reversed. All twelve predictions in the [registered plan](PLAN.md) held.

The preparation uses the bounded Level 202 opening 1500 and parks earlier balances. In each annular placement, observer 229 completes 93 inward launches, completes launch 94, or completes 94 with just its last inward payment withheld. For each cut, two copies continue separately with the same one-unit dose at different homes. After the dose reaches the boundary, each copy continues its own bank with the same 21-unit probe funded at 26 and 144. The cuts overlap, so twelve correct classifications count twelve checked records on this finite family.

| Placement and cut | Source 4, credits at 45 and 66 | Source 43, credits at 45 and 66 | Sources distinguishable when both later source books are withheld? |
|---|---|---|---|
| 10 or 11, after 93 | 1976, 1992 | 1977, 1992 | Only the source-43 order is certified |
| 10, after 94 or withheld 94 | 1976, 1992 | 1976, 1992 | Only the source-43 order is certified |
| 11, after 94 or withheld 94 | 1977, 1994 | 1977, 1992 | Both orders are certified |

A is 45’s receipt from 26, door 0, issue 656. B is 66’s receipt from 43, door 2, issue 658. Both carry payload 31. Each date in the table belongs to its recipient. In placement 10 after 94, both dates stay fixed when the order changes. The order follows a chain of local journal entries and matched bilateral payments. Reading it required pooling journals offline. Delivery of the complete proof to any single observer remains untested.

Both source books were withheld for **all twelve weighings**. With both source books also withheld from the later probe, both target receipts remain recognizable from the recipients’ journals and their opening counts. Eight chains still certify the order. Four source-4 cases lose their only available connection. Their order remains undecidable on the smaller collection of books. This comparison establishes a source-sensitive order in this instrument. Inferring attraction from it still requires a finite connection to observers’ ranges, motion or light deflection.

Run from this directory with assertions enabled:

```sh
python3 -ISB read.py
python3 -IB acquire.py
```

The first command checks the archived raw records against [the decoded readings and causal paths](readings.json) using the standard library. The second regenerates all twelve records and compares them with [the archive](books.json.gz), using the reference simulator and NumPy. Both accept `--base` pointing to the enclosing `range_test` directory when run elsewhere.
