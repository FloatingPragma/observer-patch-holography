# Can an observer change the opening and keep the same comparisons?

**Yes at one of nine calibrations.** The two [panels](THREE.md) distinguish 120 terminal answers at every setting. At just one they can start at any of the 120 answers and consistently translate all their comparisons. At the other eight, only the 24 openings with first reading 4 work.

This is a Level 2 experiment with level-indexed repair v0.1. The final law remains open. The apparatus supplies the chambers, grants, withdrawals, pilots and feedback. The two panels have separate receivers on the same runs. They compare deterministic records. The test changes the initial reading of the instrument. It makes no claim about changing an observer's velocity or location.

[Plan](OPPOSITE_PLAN.md) · [Native runs](opposite.py) · [Books](opposite.json.gz) · [Independent replay](opposite_read.py) · [Finite classification](transport.py)

## 2a · Calibrating with a return

Mark just the opposite catchers 33 and 88 on the first ring, using pilots 38 and 77. Before B, pay the six workers in order 301542. Count the marks before each worker receipt. Call the counts $p_0$ and $p_3$. For offsets $a,b$ use $s=p_0+a$ and $t=p_3-1+b$. Buy $s+t$ copies of U followed by $s-t$ copies of V on each other ring, reducing both numbers modulo three. This saves seven pilot grants of three units apiece at each B. A still drives the first ring alone.

Ask each panel to find the earliest return of its opening reading, looking at one through ten B commands. **Only setting 00 returns, at ten.** The calibration uses fresh runs of each length. It needs no matrix labels. Test the selection against the earlier [three-counter instrument](THREE.md). The selected setting retains all 240 changes of terminal answer, including every A and all B changes outside the calibration path.

For each setting, start again and buy both continuations of every newly observed answer in order of discovery. The first panel drives this search. The second can reproduce the entire search from its own receivers. Identical repetitions are stored once. The replay checks both ends of every payment in the 2,208 retained trials. Each triple always gives the same eighteen worker issue counts modulo three before the closing surveys. These surveys preserve the counts modulo three. With the fixed external protocol, the next answer therefore depends only on the current triple and setting.

| Offsets | First B return from any answer | Answers where A and five B commute | Openings that preserve all comparisons |
| --- | ---: | ---: | ---: |
| 00 | 10 | 120 | 120 |
| 01 | 30 | 24 | 24 |
| 02 | 30 | 24 | 24 |
| 10 | 20 | 24 | 24 |
| 11 | 30 | 48 | 24 |
| 12 | 30 | 48 | 24 |
| 20 | 20 | 0 | 24 |
| 21 | 15 | 0 | 24 |
| 22 | 15 | 0 | 24 |

The first two columns of results follow the registered predictions. Periods beyond ten are computed by composing measured changes. The last column asks a further question suggested by the trials. The table counts commands. It supplies no duration per command.

## 2b · Changing the opening

At setting 01, ABAA and BABB both give 023. Start one A later. AABAA gives 467 and ABABB gives 206. Both panels have all four readings directly. No single translation of 023 can give both new answers. For every failed setting the checker finds a comparison of this kind.

In general let $o$ be the opening. A proposed new opening $y$ forces the translation $o w\mapsto y w$ for every command word $w$. Choose one observed word per answer. Test whether the resulting table is a bijection that respects both outgoing edges at every answer. Induction on word length proves that this checks all words. The requirement concerns equality of reports across preparations. No period, particle label or target number of answers occurs in it.

### What the requirement forces within this apparatus

Keep the measured A and B on the five first-ring answers. A leaves the other rings alone. On B let **any** of the 24 [measured actions](RELEASE.md) in $H=\langle U,V\rangle$ act on both other rings, chosen solely by the first answer before B. This gives $24^5$ possible functions. The pair starting at 0 and 1 distinguishes all of $H$, so write the answers as $(i,h)$ with $h\in H$. A change on the pair multiplies $h$ on the right. Only the reachable answers are required to translate.

1. The permutations generated on the reachable answers act transitively. If every opening translates, a permutation fixing $o$ fixes every $y$ by commuting with its translation. Hence the action is free. Its order equals the number of reachable answers.
2. Projection onto the five first answers has order 60 by the [ordinary calibration](FRAME.md). The number of reachable answers is at most $5\cdot24$. Thus the action has order 60 or 120.
3. The subgroup preserving first answer 4 acts by right multiplication on the second coordinate. This embeds it in $H$ because a trivial multiplier fixes $o$. At order 60 this subgroup would be the ordinary stabilizer of 4. That stabilizer contains three distinct involutions. The measured $H$ contains only one. Hence the order must be **120**. The kernel of the projection has order two and is central. A split extension is impossible by the same involution count.

### Exhausting the possibilities

The subgroup preserving 4 now maps bijectively to $H$. Its projection defines a surjection from $H$ onto the ordinary stabilizer. Enumerate these maps by trying every image of U and V in the stabilizer and checking multiplication by each generator at all 24 elements. Let $s_i$ be the power of A carrying 4 to $i$. The loop $s_i B s_{B(i)}^{-1}$ preserves 4 and its multiplier is exactly the unknown drive at $i$. For each surjection we only have to try the two preimages of each of the five projected loops.

This leaves 768 tables to check. Exactly **48** reach the full set and translate at all openings. It suffices to check $(i,1)$ for each $i$, since left multiplication by any member of $H$ commutes with the drives. Only after selection, label the paths with the [binary matrices](COVER.md). Check a bijection and both generators at every answer. Exactly 24 tables give the lift with B of order five and 24 give the lift with B of order ten. The transfer criterion alone leaves this choice open.

Every surviving table uses five different actions. A **single residue modulo three** cannot suffice for a fixed function of that residue. This bound allows richer individual readings to do better. The minimum sum of shortest positive-word lengths in U and V over the five entries is ten, counting an empty word at zero cost. The cost counts drives, irrespective of how many grants each takes.

Require U before V with each exponent in 0, 1, 2. Just two tables survive. Each entry below gives the two exponents in order.

| Table | 0 | 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- | --- |
| First | 22 | 02 | 20 | 10 | 01 |
| Second | 22 | 10 | 01 | 02 | 20 |

The [isolated launch records](selection.py) let us test all 720 survey orders and 15 catcher pairs. Require each exponent to be an affine function of the two marks modulo three. The first table has sixteen working combinations, eleven on opposite catchers. The second has four and none on opposite catchers. Thus opposite catchers select the first **table** in this class. Several orders implement it. The chosen order 301542 yields mark pairs (2,1), (4,6), (4,2), (2,6), (2,5). Their sum and difference with the stated zeros give the first row.

The apparatus was designed using the earlier lift. The classification explains which constraints suffice inside it. The [five-level frequency choice](HARMONICS.md) still needs an independent physical reason. The records do not show that a freely moving excitation carries these transformations, or give its electric response, spin or rest energy.

## Three return comparisons suffice

**Repeat BAB, BAAAB and AAABAB.** For each word separately ask whether its first return takes the same number of repetitions from all five openings. Obtain the openings with zero through four A commands. Require the complete terminal triple to return. The numbers may differ between words. This test needs neither a prescribed period nor a label for any intermediate reading.

Within the class above, these three comparisons select **exactly the same 48 tables** as the full change-of-opening test. Necessity follows because a bijection that respects both commands preserves the first return. Here is an independent finite proof of sufficiency.

For one word follow a cycle of length $k$ on the first ring. List the first answers immediately before every B along those $k$ repetitions. Multiply the corresponding table entries in order to get $h$ in $H$. Starting the other rings anywhere in their orbit, a return requires a multiple of $k$ repetitions and the first return takes $k$ times the order of $h$. Changing the starting point on this cycle only conjugates the product.

For example, write $d_i$ for the five drive entries. BAB has fixed first answers 0 and 1 and a cycle through 2, 3 and 4. Thus its three periods must satisfy

$$
\operatorname{ord}(d_0 d_2)=\operatorname{ord}(d_1 d_0)
=3\operatorname{ord}(d_2 d_1 d_3^2 d_4^2).
$$

The [independent enumeration](transport.py) checks this equation over the full $24^5$ choices, skipping the last two entries when the first two orders disagree or are indivisible by three. It leaves 73,728 tables. Repeating the cycle test for BAAAB leaves 1,536. AAABAB leaves 48. The checker compares the surviving tables entry for entry with the set obtained from the stabilizer. The three words were chosen by searching this family. No minimality among word tests is claimed.

### A second sphere

[Predictions and station numbers](RETURN_PLAN.md) · [Native runs](returns.py) · [Books](returns.json.gz) · [Independent replay](return_read.py)

At setting 00 each of the two new panels on the complete Level 3 sphere measured first returns **6, 3, 4**, in that order, from all five openings. At each of the other eight settings, BAB alone distinguished the opening with no preparation command from the opening after two A commands. In order 01 through 22 the pairs were (12,2), (12,3), (3,6), (12,4), (12,3), (6,3), (12,4), (12,3).

Both panels agreed with every intermediate Level 2 prediction across 193 separately prepared trials. Each trial ends with one survey on each ring. The counts come from comparing trials of increasing length. No observer uses a simulator step as a clock. The same chosen apparatus works at two sizes. Its periods alone give no physical conversion between levels.

### Do the two local counts agree on interval lengths?

**The same pair of intervals comes in opposite orders.** This further check uses the [Level 3 books](returns.json.gz) for three repetitions of BAB, opening with no A preparation, setting 00. At 257 mark the receipts from 512 and count those from 0. At 156 mark those from 159 and count those from 133. Each has 42 marks. Use the first mark of each seven-mark survey as its start. Compare successive starts, including the left endpoint only. The matching of the six surveys comes from the common controller. It does not impose simultaneity.

| Receiver | Pilot marks per interval | Worker receipts in the five intervals |
| --- | ---: | --- |
| 257 | 7 | 5, 4, 2, 1, 4 |
| 156 | 7 | 5, 2, 3, 1, 4 |

Suppose the two clocks are to assign the same lengths to these intervals after a fixed positive rate conversion. Absorb the conversion into the weights. Let $u,v$ be the nonnegative values of a worker receipt at 257 and 156. Allow separate constant values per pilot receipt. Subtract interval three from interval two. The pilot contributions cancel, leaving $2u=-v$. Only zero worker weights work. If the two readings may differ by at most $\epsilon$ per interval in the common unit, $2u+v\le 2\epsilon$. The remaining common count comes from the supplied pilots. The test leaves variable rates and readers sensitive to order open.

Even the **complete books at those two catchers** are identical across all nine offsets for this word. At 00 the two terminal panels read 447. At 10 they read 401, the opening answer. The first is the central partner of the second in the calibrated frame table. No function of those two catcher books alone distinguishes the different terminal readings. This explains why calibrating by returns needs the later panels.

### Can two independent readers agree on how many commands passed?

**Yes, including the order of the commands.** Keep just one bit per entry, issue (x) or receipt (o). On Level 2 worker 70 reads alone. Worker 65 uses its own book and one closing bit from 67. On Level 3 the same roles are 2, 7 and 133. The two readers recover every command on the 2,208 Level 2 and 193 Level 3 trials. They use no pilot books, direction labels, terminal panel answers or command counts. The laboratory still supplies the opening, funding rule, survey orders and a finished book with a known end.

The [decoder](binary.py) builds the words for one command at each of the five first-ring openings by composing the earlier isolated launches. Each grant settles before the next. The stop reports and resulting opening determine which local word comes next. Pilot grants miss the workers and the other rings are disjoint. Thus the same table applies to each repetition in the ideal protocol. The test on the new books is retrospective.

* Discard the fixed preparation AAA and reserve the last five entries of each worker for the closing survey. At worker 2 in ring order, A starts with x and B with o. Read the calibrated number of entries for that opening and command. Update the opening and repeat.
* At worker 1 in ring order, A leaves no entry at openings 1 and 3. It takes the ring to 2 or 0 respectively, where the next command always leaves entries. For these two openings read B, AA or AB. At all others read A or B. At each opening the first five bits of the alternatives are distinct. Read a full block before updating the opening.
* A final silent A can still be missing. At opening 3 worker 1 can tell from its closing survey. At opening 1 both endings give xoxox. The first bit of worker 3's closing survey is x without the A and o with it. In particular AAA and AAAA give the same entire binary book at 65 and different closing bits at 67. One extra bit is necessary in the worst case for this reader and sufficient.

This decodes a shared command count once the records close. It neither equates durations per command nor tells either reader which of the nine controller settings was used. Run `python -IBS binary.py` to check the two readings.

Run `python -IBS transport.py` for the classification, `python -IBS opposite_read.py` for the receipt checks and `python -IB opposite.py` for the native comparison. Run `python -IBS return_read.py` and `python -IB returns.py` for the Level 3 checks.
