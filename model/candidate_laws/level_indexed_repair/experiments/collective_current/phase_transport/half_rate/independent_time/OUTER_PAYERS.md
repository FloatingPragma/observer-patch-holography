# Reading a free oscillation without assuming simultaneous arrivals

**2a and 2b · OW-03 and OW-30 · Level-indexed repair v0.1.** Each time P pays, U counts how many jobs it performs before P pays again. On two bounded Level 202 patches the answer for six successive intervals is **2, 4, 2, 4, 2, 4**. Starting the same pulse later gives **4, 2, 4, 2, 4, 2**. The control gives six threes. No other receipt has to be simultaneous with a clock payment. A comparison of three exterior books times the oscillation under an explicit repeatability assumption.

[Reader](outer_payers.py) · [Extra books](outer_payers.json.gz) · [Source and controls](TURN_PAIR.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=outer-payers)

## Read the jobs

Use opening 3 and the twelve instructions in the [launch experiment](TURN_PAIR.md). The laboratory supplies the opening and the trigger at X. An attempted pulse gives X and then H an opportunity to pay from existing funds. After preparation there is no further command on the measured history. Run to settlement. Leave the payments unlabelled. The native repeat acquires three additional books and verifies the original launch tickets, purchases and all original books byte for byte.

At U count outgoing payments strictly between consecutive incoming payments from P. Write $P_k$ for receipt number $k$ from P. The reader checks the matching incoming payments at U's three neighbours. Both intake priorities give the same result. The columns start at $P_5$. Each digit counts a whole interval.

| X's instruction in receipt numbers | Both Level 202 patches, through $P_{15}$ | Complete Level 5, through $P_{12}$ |
|---|---|---|
| None, or X alone at 9 or 12 | 3333333333 | 3333333 |
| 3, 9 or the attempt at both 3 and 9 | 2424242333 | 2423333 |
| 6, 12 or the attempt at both 6 and 12 | 4242424233 | 4233333 |
| Two successes at (3,6), (6,9) or (9,12) | 3333333233 | 3323333 |

On each patch the first six intervals total **18 actual jobs** for every instruction. Their distribution distinguishes the two single-pulse phases. The same counting rule is blind to the difference between no pulse and two successes over these intervals. The [earlier two-payer test](TURN_PAIR.md) distinguishes those settings. On Level 5 the alternation breaks much sooner.

## Time the signal from outside

| Role | Level 202 | Level 5 |
|---|---:|---:|
| Detector U | 65180 | 2034 |
| Payer P | 65157 | 2045 |
| Exterior A | 64130 | 2020 |
| Exterior B | 65158 | 2046 |

Name a **receipt** by sender, recipient and ordinal on the directed link. In particular $PU_k$ denotes $P_k$. Follow the signed [exterior comparison](PASSIVE.md) in the new releases.

$$
PU_k \leftarrow AP_k \rightarrow PB_k \rightarrow BP_k \rightarrow PA_k
\rightarrow AP_{k+1} \rightarrow PU_{k+1}.
$$

Each arrow starts at one named receipt, takes a specific payment in the following outgoing group and ends when that payment arrives. The left arrow is subtracted in the sum of durations. It describes an ordinary forward response to $AP_k$. The first and last responses both use P's payment to U. Their delays cancel if they repeat. No response **by U** occurs on this path.

The receiver, incoming and outgoing doors, entire current groups and two preceding local turns match separately on each of the six arrows across intervals starting at $k=2$ through 14 on Level 202, and through 11 on Level 5. On the sphere the next comparison fails. Across all twelve settings at fixed mounting and priority even the complete earlier local turns agree for each corresponding arrow at fixed $k$.

**Assumption.** Give a passage the same duration for repeated local data as specified above. Different contacts may cost different times. Work within each mounting and priority. The four middle durations then sum to a constant $T>0$. U sees a period $2T$ over the alternating interval. The same exterior comparison times the later loss of alternation. Allowing the entire earlier local history to affect delays still matches corresponding intervals *between* instructions for the same apparatus, but can break regularity *within* a run.

**Finite tolerance.** If each passage differs from its own reference value by at most $\epsilon$, an interval differs from $T$ by at most $6\epsilon$. For a complete cycle sum two paths. The last response on the first cancels the first on the next exactly. Thus the cycle differs from $2T$ by at most $10\epsilon$. The records set no physical value for this error.

**Two possible clocks.** In a consistency check, put $PU_k$ at $48k$ plus the receiving slot number. Go back 12 on the first arrow and forward 12 on the next five, applying each receipt's own slot offset just once. These dates permit the recorded local orders and payment dependencies with strict inequalities. If a longer memory is allowed, move every third delivery from P to U one unit later. The same orders still fit and two-interval durations now include 95, 96 and 97. These are assignments to matched events, with no simulator time used.

The [fifteen-station calculation](DOORS.md) instead assumes coincidence within intakes and allows handling to depend on which neighbours paid. It concerns five ordinary passive openings. Here the clock argument uses the external payments of the actual pulse trials and permits unequal receipt dates even within an intake. Both methods leave proper seconds, continuous frequency aliases and the independent rest energy of this excitation open. Counting 18 jobs in each case cannot measure that energy.

Run `python3 -IBS outer_payers.py` here. With simulator dependencies add `--native` using `python3 -IB outer_payers.py --native` to repeat the acquisitions.
