# Which side pays first?

**2a and 2b · Bounded Level 202.** In the [ten matched openings](README.md),
a three-grant operation makes the two singles differ in a joint timing
measurement. In a late window both individual arrival streams have exactly
the same distributions between singles, even with intake numbers retained.
A detector keeping earlier records can already distinguish the singles.

Use relay 23 for sources 21 and 38. Its side payers, in order, are 38 and
10. For sources 10 and 3 use relay 8 with side payers 3 and 21. An intake
at the relay contains one payment from its sponsor. At each side payer,
apply its grant after the group that first takes its own receipt count to
48 or more. Compare the two ways of splitting three grants equally often
for each single. We never tell the relay the split. No common
trigger time is needed.

Let $p$ be the common slot of the two payments in relay intakes 25–28,
numbered from zero. Read their slots relative to $p$ modulo four in
intakes 125–128. Each side repeats that word five times through 144.
The last column uses the two first-report trips starting on home sponsor
turns 125–128, including service.

| Original single | Grants in payer order | Relative slots | Second minus first | Home trips |
|---|---|---|---|---|
| First | 2, 1 | 1, 2 | +1 | 5, 7 |
| First | 1, 2 | 3, 0 | +1 | 7, 8 |
| Second | 2, 1 | 3, 2 | −1 | 5, 8 |
| Second | 1, 2 | 1, 0 | −1 | 8, 11 |

The first side gives slots 1 and 3 equally often for either single.
The other gives 2 and 0. Jointly the other always pays one intake later
for the first single and one earlier for the second. The same individual
distributions hold for the entire timed words from intake 70 through
160. Any unequal weighting of the two grant splits, common to both
singles, breaks equality on the first side.

**Earlier control.** The second side reveals the split at intake $66+p$
for either single. Keeping records from the start, the first side's
distribution already differs at intake $67+p$ ($p=0,1,2$ on this menu).
One intake later the full incoming records separate the two preparations
without error. Including relay issues gives the same two thresholds.
The second side alone keeps the same distribution throughout. Conditioning
on the grant split also removes the late ambiguity. The equal weights are
supplied. Classical routing explains the records. This establishes a
relative timing measurement for the stated late comparison and leaves
quantum coherence and physical elapsed time open.

The operation was found by exploring payment splits. [Replay](split.py)
the [80 native releases](split.json.gz) with `python3 -IBS split.py`.
Run `python3 -IB split.py --native` for both service traversals. Each of
the ten openings uses both priorities, both singles and both splits.
