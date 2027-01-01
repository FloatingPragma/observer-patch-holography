# One payment distinguishes two orders that the reference books miss

**2a and 2b · [Observer records](books.json.gz) · [Acquisition](acquire.py) · [Independent replay](check.py)**

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=leaf-order) · OW-03

Observer P, register 0, counts payments from H. On the eighth payment P reads the number of receipts H had recorded when issuing it. In the **reference** setting, exchanging the opening supplies of D’s two leaves preserves P’s and H’s complete local books. In the **comparison** setting the same exchange always flips P’s reading between **15 and 16**. The only change of setting is D’s first door at opening. There are no later grants, commands or random draws.

| Leaf exchanges at opening | Reference date | Comparison date |
|---|---:|---:|
| Neither | 16 | 15 |
| D only | 16 | 16 |
| C only | 15 | 16 |
| Both | 15 | 15 |

This comparison works for **any** weighting of the preparations. For example, draw either “neither” or “both” with arbitrary odds. Exchanging D’s supplies preserves every reference result trial by trial. In comparison the date changes from always 15 to always 16, outside every mixture of the first two preparations. The experiment supplies the openings. It needs no assumption about their relative frequencies.

## The prepared apparatus

This is a separate eight-register experiment inspired by [the Community passive comparison](../../../../../../../../../../../../../../../../openRSI/community/path/turn/PASSIVE.md). Each row and setting uses a fresh opening. The two placements are cuts with collecting boundaries, on Level 2 and the bounded Level 202 patch. Only the eight named registers participate. Each has one resident unit plus the listed surplus. All source masks are blank.

| Register | Level 2 | Bounded 202 | Surplus before exchanges | Cyclic payments starting at first door |
|---|---:|---:|---:|---|
| P | 0 | 0 | 1 | H, exit, exit |
| H | 33 | 3 | 7 | P, C, D |
| C | 96 | 8 | 5 | C₁, C₂, H |
| D | 38 | 10 | 6 | D₂, H, D₁ for reference or D₁, D₂, H for comparison |
| C₁, C₂ | 129, 103 | 19, 21 | 4, 0 | C, exit, exit |
| D₁, D₂ | 35, 37 | 23, 25 | 5, 3 | D, exit, exit |

## Why the date changes

P’s 17 issue and receipt symbols agree through settlement in all cases. The first seven dates from H are 3, 5, 7, 10, 11, 13 and 14. P gets the eighth date on local entry 16. At fixed placement and receiver priority, H’s first 35 entries agree across all eight nominal openings, including the dates received from P. Entry 35 ends H’s seventh round of purchases from P, C and D. H has spent its seven extra units and all 14 receipts.

The branch records and service replay give the following rule for the next replies.

- C replies immediately exactly when its supplies were left in place.
- D always replies immediately for reference. For comparison it replies immediately exactly when its supplies were exchanged.
- With one immediate reply H pays P at 15. With two it pays P at 16. If neither replies immediately, both reply on their next visit and H pays P at 16. The empty visit adds no entry to either observer’s clock.

**Control.** Remove one opening unit from H. P still sees the same 17 symbols and seven earlier dates, then always 16. H’s own books can now differ. For the nominal reference comparison at fixed C, both buyers’ entire issue and receipt words, delivered dates, direct marks and first-door reports agree under the D exchange. Enlarging the observers to include the branches changes the test. D first distinguishes its own exchange on local entry 17 with default priority or 16 with reversed priority. C distinguishes its own exchange on entry 11 or 10 respectively.

## What the second reading establishes

A description retaining only the reference answer loses a measurable distinction. Two classical bits suffice to retain it. They give the reference answer and whether the exchanges agree. In fact, the four preparations require dimension **at least four** in any positive matrix representation with a common state per preparation and a fixed binary effect per setting. Every pair of preparations disagrees with certainty on some setting. For that effect their supports lie in the orthogonal eigenvalue-zero and eigenvalue-one spaces. Four diagonal states attain the bound for these answers.

Consequently the extra reading is a classical parity comparison. It does not establish a qubit phase, a delayed choice on an already released preparation, or a probability law for preparing the orders. The openings were found by searching small supplies and door orders. The two placements check the same local construction.

Run `python3 -IBS check.py` here to reconstruct all eight books, both streams of delivered dates and the direct reports on 64 openings, including both receiver priorities and the control. Run `python3 -IB check.py --native` with NumPy and a C compiler to regenerate the records and compare both service traversal orders on every opening.
