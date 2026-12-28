# Can an unresolved wait imitate a change in flight time?

**2b · Clock compatibility on the alternating three-relay mount.** Station 2 pays 1, which pays 4. Each observer dates an entry by counting its receipts. Allow an unknown position within each credit and an independent clock origin. The [calculation](relay_times.py) asks which assignments of finer dates fit the records of Level Indexed Repair v0.1. The final law remains open.

## A constant duration fails on the same turn

On opening 1501, placement 8, three matched turns have the following dates. Count from the start of the alternating train.

| Issue at 2 | Receipt at 4 |
|---:|---:|
| 12 | 6 |
| 54 | 22 |
| 69 | 30 |

Let a credit at 4 last $g>0$ credits at 2. A date stamped $c$ falls in $[c,c+1)$ on its own clock. If every issue-to-receipt duration for this turn is the same, then successive issue spans must equal the corresponding receipt spans. The first pair gives $41<17g$. The second gives $7g<16$. These inequalities conflict. All eight placements with the fourth grant at 1 on each design opening have the same extreme bounds. The other eight permit $26/11<g<160/67$ in this pairwise test.

This difference looked like a source detector. Guess that the fourth grant was at 6 when the interval is nonempty, and at 1 otherwise. The rule succeeds on 32 of 32 original placements and just **42 of 64** additional ones on openings 1499, 1500, 1503 and 1504. Keep the 22 mistakes. A compatible pair of clock rates alone does not establish a source or a constant duration.

## The same books allow constant travel with variable service

Here is a finer assignment that works on all 96 trials. We chose the parameters using the original 32. In each trial assign the observed window a common length of 84 units. Set a home's unit to 84 divided by its total receipts. This normalizes the duration of a credit at 6 to one unit on the design window. Each entry must lie in its own stamped interval with an independent origin for each book. Require strict local order with the last entry less than 84 units after the first.

* Give every payment the same travel duration 0.0775. At the five interior homes give each reply a wait of 0.01, with one exception.
* At 1, on a receipt from 2 followed by an issue to 4, inspect the sixth and third previous payers, excluding the current one. Use 0.29 if both were 6, and 0.06 if they were 6 and 2 respectively. Otherwise keep 0.01, including when there are fewer than six previous payers.
* For each of 16 books and 2,976 entries the program solves difference inequalities at 45,600 subdivisions per unit. It checks all local intervals and orders again by substitution, recomputes the waits from the local slots, and checks all 1,488 transfer durations.

This is a compatible assignment, with rates chosen using complete totals. The observer hasn't measured those finer dates. The test respects local order and transfer matching, without identifying scheduler order with time.

## Five previous payers cannot suffice in this class

Keep these units and window widths. Allow an arbitrary common travel duration $v$ and a common interior wait $w$, except on the specified turn where a deterministic function of the last few payers may set the wait. The following three paths from 2 through 1 and 4 to 15 occur on 1501, placement 8. Entries are numbered from one. Slots 0, 1, 2 at 1 denote 6, 4, 2 respectively.

| Path | Start at 2, entry and credit | End at 15, entry and credit | Previous six slots at 1, oldest first |
|---|---|---|---|
| A | Receipt 257, 129 | Issue 44, 22 | 010200 |
| B | Receipt 335, 168 | Receipt 53, 27 | 210200 |
| C | Issue 372, 186 | Receipt 61, 31 | 010200 |

The last five slots agree. A wait $z$ determined by at most those five slots would give durations $3v+z+3w$, $3v+z+2w$ and $3v+z+w$. Then $A+C-2B=0$. But the stamps at 15 and 2, with units $7/3$ and $7/19$, give the strict bound

$$
A+C-2B > (22+31-2\cdot28)\frac73-(130+187-2\cdot168)\frac7{19}=0.
$$

The strict sign uses the excluded upper ends of the intervals. The six-payer lookback is therefore sharp for this class. It bounds how far back a suffix rule must look. It gives no memory bound for a different clock, variable travel times, a different rule for other turns or a reader with internal state.
