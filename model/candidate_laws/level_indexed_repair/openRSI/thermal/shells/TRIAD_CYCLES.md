# Three probes of the same preparation exclude an eleven-entry clock

**2a and 2b · OW-27.** Keep preparation Y of [the three-clock comparison](BRACKETS.md) alone. On its successive paid probes the three observers can reject a clock that reads only the current receipt gap and up to eleven earlier signed postings, if their relative rates stay fixed across the probes. Pulse 23 by itself admits a table using eight earlier entries. The extra requirement here is stability across pulses.

[Full paid chains](receiver_843.json.gz) · [Door order](two_wells.json.gz) · [Replay](triad_cycles.py)

[A sharp test with twenty earlier entries on two pulses](TWENTY_SIGNS.md)

## A cycle of strict containments

Use the same bounded Level 202 opening 1477, placement zero, one initial unit per worker. Grant 8,192 to 2124 and clear. Then grant one at 843 and clear, 23 times in sequence. Number transfers within each pulse as in [the original test](RECEIVER_843.md). Each pair below is two consecutive receipts on that worker’s own book. A is 1122, B is 1229, C is 1608.

| Pulse | Enclosing interval | Enclosed interval |
|---|---|---|
| 4 | C, 463–1301 | A, 505–563 |
| 16 | A, 153–925 | B, 914–916 |
| 23 | B, 452–682 | C, 481–505 |

At each observer the two local words agree exactly from eleven entries before the first receipt through the second receipt, including contact, sign and label mask. Each word has fourteen postings. This is a retrospective comparison under each receipt priority separately. A pause between probes writes no posting at these observers.

Suppose equal such words on one observer imply equal local duration. Allow arbitrary positive durations and different rules at different observers. On each probe compare clocks by positive affine maps with arbitrary origins. Require their relative rates to be the same on the three probes. A common change of time unit on each probe cancels out.

The one live unit follows a single chain. If every earlier receipt on that chain precedes every later one strictly in the comparison, each outside duration exceeds the inside duration in common units. This uses only order. It does not price the transfers. The matched local intervals now have three fixed positive durations a, b, c after conversion. The rows force **c > a, a > b and b > c**, an impossibility.

All three comparisons use the same donor and the same evolving preparation. Each containment uses one pulse. The identification of local durations and relative rates connects different pulses. If rates vary, write the local rate at station i on pulse j as $r_{ij}$ in common comparison units. Retaining the local word clock forces

$$
\frac{r_{A4}}{r_{C4}}\frac{r_{B16}}{r_{A16}}\frac{r_{C23}}{r_{B23}}>1.
$$

This follows by multiplying the three strict inequalities for durations divided by rates. Longer memory, changing relative rates, or other calibration data remain possible. The test supplies no independent measurement of proper time.

## An independent interval on B

The original pulse-23 interval B, 206–208 on X (donor 732), agrees with 120–186 on Y through seven earlier postings. The eighth differs. A different gap, B at **72–76 on pulse 13 of X**, agrees with that same Y interval through **nineteen** earlier postings. The twentieth differs. A table using eight earlier entries must therefore transfer the Y price to this new X gap if it applies across both preparations and probes. It need not assign that price to X at 206–208. The cycle above does not require this cross-preparation transfer.

Run **python3 -IBS triad_cycles.py** to reconstruct the signed contact identities from the archived chains and door orders. The label mask 31 on these windows is checked separately by **python3 -IB triad_cycles.py --native** in the model environment. It repeats both donors, both receipt priorities and both traversal orders, checks every pulse chain and compares the complete local bytes.
