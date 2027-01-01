# Which customer gets the clearing payment?

**2a and 2b · Bounded Level 202, seed 1486.** Keep the two [phase settings](ADVANCE.md) and give relay 23 one extra unit at a fixed local threshold. The first payment that brings its outstanding balance back to zero goes to **40 when the arrivals coincide and 10 when they alternate**. Each customer can recognize that particular receipt from a direct registration with 23. Both also receive ordinary payments.

[Records](clear.json.gz) · [Acquisition and reader](clear.py) · [Two-intake comparison](README.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=clearing-payment)

## One unit at 23

Use the same initial placement at 21 or 38 and the same five units in A or D. Only the timing of the four units at 8 changes between A and D. That grant has already been made when 23 probes. The common one-unit grant at 38 is still scheduled and can fall after the probe when the initial unit was at 38.

Let $h$ be 23's first issued door, numbered from zero, and put $b=2m+1-h$. Give 23 one unit after the intake first bringing its receipts above $b$. This is the same intake $n$ selected by the earlier coincidence clock. Use no arrival labels to trigger the grant.

In the example with 40 first, opening 00020101 and $m=23$, we have $b=47$ and $n=34$. At 23 count one credit per receipt, one more for the grant and one debit per issue. The excess was zero before intake 34. The outlets in order 0, 1, 2 lead to 40, 10, 38.

| Setting | Unit | From 38 | From 10 | Doors at intakes 34 and 35 | First issue clearing the balance | Customer’s own receipt |
|---|---:|---|---|---|---|---|
| A | 21 | 10 | 01 | 201 then 20 | Door 1 at 34 | 10 on receipt 25 |
| A | 38 | 01 | 01 | 20 then 120 | Door 0 at 34 | 40 on receipt 17 |
| D | 21 | 10 | 10 | 201 then 20 | Door 0 at 35 | 40 on receipt 18 |
| D | 38 | 01 | 10 | 201 then 20 | Door 1 at 34 | 10 on receipt 25 |

**Why the output changes.** There is always one arrival from 40. With neither side present, the grant funds a second issue, through door 0. With one side present the grant funds a third, through door 1. With both sides present, the three-issue limit leaves one unit outstanding. Only 40 pays at the next intake, so the second issue there, through door 0, clears the balance.

## How each customer knows

On direct receipts from 23, the first gateway field 0, 1 or 7 gives $h=0,1,2$ respectively. Subtract $b$ from the reported receipt count at 23. Use only the current and earlier direct reports.

* **10** accepts the payment reporting a difference of 2.
* **40** accepts a difference of 1, or a difference of 4 immediately following 3.

These rules identify the same signed issue as the balance calculation. For D with 21, 40 reads 50 then 51 and accepts the latter. With 38 it reads 49 then 51 and accepts neither. In D the complete signed issue and receipt sequences at **both customers** are identical across these placements. The registered reports supply a distinction their payment counts alone miss.

**Control.** Delay the one unit at 23 until its receipt count exceeds $b+4$. Both customers reject every payment. The grant clears through door 2. The complete 160 arrival bits on each side agree between the immediate and delayed experiments. Each side pays 40 times. The four active trials have the same two full lists per side in each output class when used equally.

The native instrument registers one pair at a time. Register 23 with 40 and with 10 on separate copies. All eight signed sequences and the grant cuts match between copies. Exactly one customer accepts the clearing payment in each immediate case. This is a reading on matched copies. It does not establish simultaneous monitoring of three stations. The five issues in the two intakes always use doors 20120. Exclusivity concerns the clearing payment. Two paid signals and a classical service queue suffice. A quantum superposition and its probabilities remain open.

Run `python3 -IBS clear.py`. With simulator dependencies, `python3 -IB clear.py --native` repeats 160 immediate trials and 160 delayed controls under both registrations and both service traversals. This covers all ten matched openings, both priorities and $m=23,47$, with the [reflected arm](README.md) included.
