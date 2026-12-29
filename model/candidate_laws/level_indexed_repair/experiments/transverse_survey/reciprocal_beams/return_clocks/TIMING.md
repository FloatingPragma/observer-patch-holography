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

## What would the caller need to imitate recoil?

On a **different mount**, [2035's two echoes from 2044](../../../particle_identification/joint/coast_masses/kicks/NATIVE.md) give an interval ratio $K=r/s$ and a proposed velocity $u=(K-1)/(2\sqrt K)$. On the paid credit clock the response repeats with period three in the spending arm. Keep that result. The following sensitivity test asks how much freedom an alternative, programmable clock would need to make $u$ affine in the dose. It tests local dates at 2035 only.

**A resolution bound from the zero-dose controls.** Use the three starts of the target at dose zero. Require a common velocity for these starts. Allow each caller entry stamped $c$ a finer date in $[c,c+w)$ with $0<w\le 1$, in strict local order. A deterministic caller must assign identical offsets on identical local prefixes. The four stamps are $0,s,s,s+4$ for the first question, first reply, second question and second reply. The three starts give $s=2,3,4$. The first question has the same local prefix, so its offset $a$ is common. A shared $K$ must satisfy

$$
\frac{4-w}{2+w-a}< K < \frac{4+w}{4-a}.
$$

Cross multiplication gives $8-10w-w^2+2aw<0$. A width at or below $\sqrt{33}-5$ credits (about 0.745) therefore excludes even a common intercept.

The bound is sharp as an infimum. For larger widths choose $a>0$ small enough to leave a strict overlap and choose $K$ inside. Put the first reply at $s+b$, launch again at $s+b+e$ and put the final reply at $s+4+H-b$, with $H$ just below $w$ and $e>0$ small. Then

$$
b=\frac{4+H-K(s+e-a)}{2+K}.
$$

At $H=w,e=0$ the two strict bounds ensure $0<b<w$ for every $s$. By continuity choose $H<w$ and $e>0$ with $0<b<H$ and $b+3e<w$. The two other issues on each turn follow its question at offsets $e,2e$ from that question. Intervening receipts from 2038 can be dated at their stamped integers. The caller first needs $s$ when the first reply arrives. This construction allows a sufficiently small change of either sign in the slope for the finite spending panel if the caller remembers the preparation.

**Four distinguishable earlier histories are necessary and sufficient in this class.** On the spending panel, doses 0 (one-door shift), 1, 4 and 7 give byte-identical inquiry words at 2035. A deterministic clock that uses the inquiry plus fewer than four distinct prior conditions must identify at least two of these readings. A common affine response with nonzero slope requires four different values. Count any retained absolute credit or origin information used by the rule as prior memory.

Conversely, 2035 received $n=0,1,2,3$ payments before the inquiry in these four trials. On all ten spending trials, including both zero-dose controls, the caller can form $j=0$ if $n=0$ and $j=3n+2-s$ otherwise. This equals the dose on this menu. At width 0.8 the [exact check](kick_precision.py) sets $a=0.005,e=0.001,H=0.797$. It verifies that $u=1/13+\sigma j/10000$ works for each $\sigma=-1,0,1$ by bounding $K$ between 1.16 and 1.18. All eight storage trials have identical earlier caller records and inquiries. No deterministic rule using those entries can split them.

These three slopes are **deliberately programmed counterexamples**. The wider clock can use information about the preparation to imitate a response. These dates have no independent calibration or claimed agreement with other instruments. A useful control is to reset the caller at the inquiry grant, keep its incoming clock stream, and require a second instrument to date the same questions and replies independently.
