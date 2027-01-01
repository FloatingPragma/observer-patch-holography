# Which short survey lets observer 0 find the marks?

**2a and 2b · OPH-15 and OW-26.** Keep the [four-home mounting](BLIND.md) and clear one grant at a time. Admit one unknown science buyer, then a fixed list of grants. Repeat, with no marks in the books separating purchases. Require this list to restore every recurrent opening. Observer 0 must recover the science terminal, its numbered door and the two [reference prices](README.md) for any sequence of buyers.

The shortest nonempty restoring lists have six grants. Of 211 such lists, **exactly seven** suffice using 0's signed door numbers. **Only six grants at 0** suffice if 0 reads just issue versus receipt. For each of the other 210 there are two different two-purchase experiments giving identical signs but different ordered terminal or price readings. These statements concern this fixed protocol on an aperture, not all ways of making a measurement.

[Eleven native banks](local.json.gz) · [Classification and replay](local.py) · [Longer survey read in both directions](BLIND.md)

[Without the surveys](PASSIVE.md) even the four books together can leave three different registered prices at one terminal issue. The path still has a unique reconstruction.

## Local decoding

At Level 2, seed 2026, reversed priority, the warm-up 7,7,33,33,65,65 leaves the next doors at 0000 and writes six entries at 0. The observer knows that warm-up, the door chart and the fixed survey. Withhold the science list, purchase boundaries, number of purchases, funding, collector and every other observer's book. The end of the book is the end of a complete survey.

From each of the 54 recurrent openings follow one grant through clearance for each possible buyer. Append the chosen survey from that closing record. Keep just the resulting local entries at 0. For the seven lists below no candidate word is a prefix of another at the same opening. At the first difference 0 can eliminate a candidate. Once the buyer is identified, the entire word length and the next opening follow. Repeating proves the claim for arbitrary finite buyer sequences, including science grants that write nothing at 0. On an ongoing stream only the next few entries are needed.

| Survey | Number of lists | Maximum entries to distinguish the buyer | Maximum receipts in that prefix |
|---|---:|---:|---:|
| 0,0,0,0,0,0 using signs | 1 | 8 | 3 |
| 0,A,0,B,0,C using numbered entries | 3 | 8 | 3 |
| A,0,B,0,C,0 using numbered entries | 3 | 9 | 4 |

Here $(A,B,C)$ is a cyclic shift of $(7,65,33)$. Receipts advance 0's credit clock. The prefix may end on an issue. The table bounds identification of the buyer, not how long the other homes wait for the survey to finish.

The reader tests every fixed list of lengths one through six. A list that moves 0000 cannot restore every opening. All 211 survivors return every opening. Of the other 204 lists outside the table, 183 give identical local words for two buyers at some opening. For the remaining 21 the ambiguity can take two purchases. For **all 204** the reader checks a collision on complete two-purchase words with different ordered answers even with the door numbers retained. For the six alternating lists the same test fails when the door numbers are hidden. Every opening used by a witness can be reached from the warm-up, since the measured circuit visits every opening with each buyer and the surveys restore those openings.

## The same book can hide a different price

After warm-up buy 0,33,33,65 to reach 0102. Compare two science orders, each with its survey after **each** science grant. At the terminal payment by 65 on outlet 2, price the last pair at 0 and 33 against the balanced reference.

| Science buyers | Last paid doors at 0 and 33 at this mark | Balanced count per 36 |
|---|---|---:|
| 65,33 | 2,2 | 10 |
| 33,65 | 2,0 | 7 |

Use 7,7,33,33,65,65 for the survey. The entire books at 0 agree, including the numbered entries. No reader of that book can return the two different prices. With six grants at 0 the signs alone distinguish the orders. The four native banks reproduced this prediction.

For the positive test we forecast recovery on the same 216 science purchases as the [triangle survey](TRIANGLE.md). Each of the seven fresh banks gave back every buyer from 0's single book. Reconstructing the withheld funding, cuts and four signed books matched all seven banks exactly. The classification and control were chosen from the transition table before those runs.

On the [four earlier surveyed banks](books.json.gz) the initial six grants at 0 are also known. Retrospectively the signs recover all 3,456 science purchases. Removing the predicted queries reproduces the four ordinary banks, including 6,912 price comparisons. The calibration is still the balanced one on each outlet. The source of the marks is now explicit. The laboratory provides a repeating intervention, and 0 locates the marks internally. No inference of a passive order on ordinary books, a physical clock rate or a gravitational strength follows.

Run `python3 -IBS local.py` for the classification and books. Use `python3 -IB local.py --acquire` in the reference environment to repeat the eleven banks.
