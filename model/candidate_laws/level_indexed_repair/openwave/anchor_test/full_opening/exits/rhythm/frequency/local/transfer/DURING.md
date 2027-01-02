# What can a neighbour spend during a pulse?

**2a and 2b · OW-02, OW-03 and OW-30.** On the prepared train, observer 18 can tell how many payments 11 can still make before receiving again. At one phase a neighbour receives the only unit it can spend and immediately pays a third observer. The third observer records the advance without reading either clock report. A grant can buy the same advance without the pulse at that instant.

[Plan before purchases](https://github.com/FloatingPragma/observer-patch-holography/blob/152843d520657c187295dc84707274c27d7591d3/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/rhythm/frequency/local/transfer/PROMPT.md) · [Payments](prompt.json.gz) · [Independent replay](prompt.py) · [Acquisition](fund.py) · [Later price](BALANCE.md)

## Where the payment goes

Use complete Level 0 opening 1744, stock four and placement 1. On separate copies clear a grant at 34 (A), one at 37 (B), both in that order, or neither. Fund 1 at launch and 0 on its second new receipt. Give 32 two units at its 54th receipt. Number issues and receipts separately from launch, starting at one. Each count belongs to its own observer. When 18 receives directly from 11 it reads the increase in 11's reported receipt count. [The same pulse rule](../../README.md) accepts an increase of five or consecutive increases of four and three.

With B, 18 marks a pulse after **241 issues**. Observer 11 pays 18, 0 and 14 on three consecutive entries, issues 303 through 305. Without B the third payment has to wait for another receipt at 11.

* At 14 the 102nd receipt from 11 arrives with exactly as many earlier issues as receipts. The original single unit must stay. This payment is the only unit now available. On the very next entry 14 pays 13. This is its 81st payment to 13 and comes **before** its 82nd receipt from 13. Without B the order reverses.
* At 13 this payment arrives after **244** of its own issues with B and **246** without. The same observer, incoming contact and ordinal identify it. Neither 14 nor 13 needs any report of 11's credit.
* With A, 18 marks a pulse after **247 issues**. At 11 issues 311 through 313 pay 14, 18 and 0 consecutively. At 0 the gap from its 104th to 105th receipt from 11 is **three** of its own issues with A and **six** without. Observer 0 is a funded reserve. This comparison gives no increase in its capacity to pay.

Both advances occur on the untouched pair. Over ten turns on each of the [100 earlier releases](../start.json.gz), all 1,000 comparisons agree. These repeat four preparation responses under two priorities. In successive turns add five to each ordinal from 11, four to the two ordinals between 14 and 13, fifteen to the issue positions at 11 and twelve to the readings at 13 and 18. This is a retrospective comparison of overlapping records.

## Why 18 can read the balance

On the [ordinary service](../../../../../../../../SPEC.md), an unfunded worker starting with one unit receives at most three in an intake. It pays all of them on its next service before any further intake. Induct from one intake to the next. On these openings the $i$th payment from 11 to 18 is issue $3i$ from 11. Write $C_i$ for the receipt count of 11 on that payment, after subtracting the reading at launch. Thus

$$R_i=C_i-3i$$

is exactly the number of further payments 11 makes **before another receipt**, between zero and two. The last unspent unit is excluded. In particular an increase in $C$ of five means a change in $R$ from zero to two. Increases of four and three mean an increase by one followed by no change. This explains the detector in terms of payments. It uses the same credit information as the detector. The downstream comparisons use separate records. The replay checks the identity on all 3,312 direct payments with sufficient following entries in the 24 new runs without a grant at 11.

## Buy the third payment

At the end of an intake following exactly the indicated number of issues at 11, give it one grant or none. The job requires three consecutive issues before another receipt, one to each neighbour. A missed intake fails. The table gives the minimum cost **on fresh copies** for the one permitted purchase at 11.

| Issues at 11 | Blank | A | B | Both |
|---:|---:|---:|---:|---:|
| 302 | 1 | 1 | 0 | 0 |
| 308, quiet comparison | 1 | 1 | 1 | 1 |
| 310 | 1 | 0 | 1 | 0 |

All **144** planned prices agree. These repeat twelve distinct combinations of preparation and position. The three funding splits at 0 and 1 are 368 and 307, 374 and 301, and 350 and 325. Each was checked with both intake priorities, four preparations, three positions and two turns separated by 45 issues at 11. Each missing third issue appeared with one grant. Grants pay directly into the balance without advancing the credit count. Buying the missing payment at 302 reproduces the early arrival at 13 **without** a pulse at 241. Buying at 310 reproduces the short gap at 0 **without** a pulse at 247. On blank after buying at 302 the later marks include 247, 260 and 272.

**The two separate prices at 11 do not compose.** In all 48 attempts to buy at both positions on the same copy, paying at 302 makes issue 311 follow 310 without an intake. There is then no second buying opportunity. This includes blank, where both purchases would have been needed. The same failure occurs on the shifted turn. The untouched pair still performs both jobs. Over fifteen issues from 11 each neighbour receives five units in every case by the three-door rule. This is an advance in the delivery of a payment. It establishes neither a net increase per turn nor an independent rest energy. The 511 keV conversion on the [original job](../../../../TWO.md) cannot simply be applied to these two prices. The drive, identification of a free mode and conversion of these intervals to physical time and wavelength remain open.

**The two deliveries can share a price.** On blank, one grant after 302 both advances the receipt at 13 and shortens the gap at 0. [The full release](lasting/README.md) confirms both changes for 121 consecutive turns on the larger budget.

Run `python3 -IBS prompt.py` here. It reconstructs the 216 signed prefixes through at least 330 issues by 18, checks the local admission points and matches each issue to its receipt. With the reference dependencies, `python3 -IB fund.py` repeats the native acquisition in both traversal orders. The comparisons use no scheduler time.
