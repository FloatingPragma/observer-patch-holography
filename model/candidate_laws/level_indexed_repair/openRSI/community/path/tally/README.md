# Can a second observer choose when to read B?

**2a and 2b · [One release on a path](../README.md) · [Four readers](../../MARKS.md) · [Matched comparisons](check.py)**

When every other last door returns to its original reading, B almost always gives a different answer at the [first such return][first]. Using a count kept at P to choose later comparisons, B's **first two answers have exactly the joint frequencies of independent conditional draws**. The third answer is determined by the earlier three readings including the start. The difference is visible even if the readers only compare whether B repeated.

These are empirical frequencies over all starting entrances in specified intervals. The comparisons share records. No claim of independent trials or autonomous relaxation follows.

## One counter outside B

On the three-reader path the outside report consists of the last numbered issues of A and C. With D attached it also includes D's last issue. Read the doors just before each receipt from P at A. In each of these releases the previous trip has cleared. Match entrances by directed issue and receipt number. Matching the exterior can be done after exchanging records. Only the counter reading is required locally at P.

P keeps a signed count $q$ from the opening. Between two consecutive sends to A add one for a miss, subtract one for a repayment from A. Read the count just before each new send. This tally can decrease. Use the following comparison schedule for **each** starting entrance.

1. Write $q\bmod 36=6h+l$ with digits from 0 through 5.
2. Starting after this entrance, wait for $1+l$ occurrences of the original outside report. Compare B there.
3. Wait for $1+h$ further occurrences and compare B again.
4. For the withheld comparison wait another $1+l$ occurrences.

The schedule is supplied and was chosen to test the conditional transfer. It uses neither B's answers nor a target door. A match need only restore the exterior at the comparison. The exterior may change in between.

## Why the first two answers agree exactly

The measured last-door lists make a single cycle of length $n$. At every position, the number of repayments in one tour gives the following change in the tally.

| Contacts | $n$ | Repayments | Change in $q$ | Outside groups of sizes 1, 2, 3 |
|---|---:|---:|---:|---|
| A, B, C | 21 | 8 | 5 | 1, 4, 4 |
| D at A | 55 | 24 | 7 | 3, 11, 10 |
| D at C | 55 | 21 | 13 | 3, 11, 10 |

Each change is coprime to 36. Thus at **each fixed full starting list**, including B, the 36 starts one tour apart give every pair of digits once. For one exterior let $d$ be the number of distinct answers at B. Each occurs once per tour at that exterior, in a fixed cyclic order. Successive matches advance by one in that order. Because $d$ divides six, the first two displacements modulo $d$ are independent and uniform on this census. For every allowed ordered triple of B readings including the start, the measured count is $36/d^2$.

Thirty-six tours are minimal for this exact table with equal coverage of every full starting list. A common number of repeats must be divisible by both $2^2$ and $3^2$. The same argument shows that any fixed number of comparisons can be made to look independent by reading more digits on a sufficiently long release. Each such claim needs the corresponding record length and the registered comparison schedule.

## Restarting the comparison

Simply applying step 2 afresh at the end of each wait changes the second reading. Conditional on a fixed full start, only the original low digit is then available to distinguish the subsequent paths. Two starts one or more tours apart with the same low digit see the same subsequent sequence of low digits and exterior matches. Six equally frequent possibilities cannot supply four or nine equally frequent ordered pairs. Reusing the original low digit for every wait also fails.

There is a rule that **can** restart. At any current reading do the following once, then discard the starting digits.

* Take step 2 using the current $q$.
* From the resulting match advance by whole tours of $n$ entrances until $q\bmod36$ first equals $6l+h$, the starting digits exchanged. Use zero extra tours if already there. Read B at this final match.

A whole tour preserves every last door in the scored records. The signed increment is invertible modulo 36. The requested residue therefore occurs within 35 additional tours. Restarting now uses the earlier high digit as its low one. The following restart restores the original order. This rule depends on the measured period. It needs no group size, ordering of B's doors or rate of passage of time. In the longer releases **all 98,496 comparison endpoints** give the same door lists as the original three waits on 32,832 starts. Each opening reaches the 35-tour bound somewhere.

## The third answer exposes memory

In cyclic group positions write the four successive readings as $b_0,b_1,b_2,b_3$. Both successful schedules imply

$$
 b_3-b_2=b_1-b_0\pmod d.
$$

In particular, a repeat on the third step occurs exactly when there was a repeat on the first. With three independent conditional draws those repeat indicators would disagree with probability $2(d-1)/d^2$. The table sums that prediction over all starts of **one release**. The direct restart column counts changed second answers compared with retaining the original two digits.

| Tour | Starts | First possible match repeats B | Scheduled first repeats | Changed on direct restart | Expected repeat disagreements | Measured disagreements |
|---|---:|---:|---:|---:|---:|---:|
| 21 | 756 | 36 | 324 | 432 | 336 | 0 |
| 55, either attachment | 1,980 | 108 | 864 | 1,116 | 876 | 0 |

The [independent comparison with Q](../../../switch/returns_clock/MEMORY.md) uses the very same longer books. It gives 108, 864 or 1,980 third returns per 1,980 starts under three schedules that agree through the earlier triple counts.

A different check asks whether the third answer equals the **starting** one. Under these schedules the total displacement is $2(1+l)+(1+h)$ modulo $d$. For each low digit the high digit makes it uniform. The counts are again 324 and 864 respectively. A rule that returned to the starting answer with certainty after three waits could agree on every earlier comparison and would differ here.

These schedules transfer conditional frequencies to particular comparisons on the law. Neither gives a memoryless transition for B. Each starting entrance defines its own series of waits. No elapsed time, autonomous clock choice, excitation energy or unique transition is inferred.

## The second return can take 36 or 72 tours

Under the restarting rule the original tally residue is restored after the second comparison. If B now gives its starting answer, the whole list has returned. Let $m$ be the number of tours since the start, $g$ the change in $q$ per tour. Then $mg=0$ modulo 36. Thus $m$ is a positive multiple of 36. Two waits cost at most $2(6+35)$ tours, so the only possibilities are 36 and 72. On the 55-cycle even a single first wait of exactly one tour is impossible. It would require $g=5(l-h)$ modulo 36, which has no solution for $g=7,13$ in the allowed digit range.

One short tour of exterior reports and P's tally through the closing send predicts the split without reading B. A second return requires $d$ to divide $2+l+h$. The first $1+l$ matches determine the tally at the ordinary first comparison by periodic extension, adding $g$ for each whole tour. The unique extra delay $z$ from 0 to 35 brings that tally to the exchanged residue. The second match before its own extra delay then costs a cumulative $z+(2+l+h)/d$ tours. Round this up to the next multiple of 36, keeping an exact multiple. This is the first allowed end.

| D touches | C site | Returns after 36 tours | Returns after 72 tours |
|---|---|---:|---:|
| A | 33 or 138 | 670 | 194 |
| A | 5 | 668 | 196 |
| C | 33 or 138 | 708 | 156 |
| C | 5 | 684 | 180 |

The [replay](check.py) checks the return and the exact wait from that short input at every start on both periods. Thus a rule with the same first two answer distributions and at most $2d^2$ tours for two waits is distinguishable on a second return, even before reading the third answer. This compares P launches between matched A entrances. It assigns no physical duration.

## Releases and checks

Use the same sites, door charts, source T and absorbing boundaries as the [three-reader](../README.md) and [four-reader](../../../../experiments/tidal_shape/reply_area/four/README.md) releases. On the three-reader paths use seeds 1477 and 2026, both priorities, and one deposit of 9,000 units, raised to 25,000 in the restart check. On the four-reader paths use seed 1477, both attachments and priorities, and deposits of 60,000 or 170,000. There is no later grant. On all three placements start at entrance 46 for the shorter period and 82 for the longer one.

Run `python3 -IBS check.py` on [the first books](books.json.gz) and [the longer books](restart.json.gz). The reader verifies both digests and every payment, matches P's reply bits to trip endings, and checks the common prefix of door lists and tallies through 54 tours. All comparisons including waits beyond the last start use recorded entries. Run `python3 -IB acquire.py` with NumPy and a C compiler to regenerate both sets, checking both native traversal orders. The archived reader and native runner use the reference service rule.

[first]: ../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/release/collar/README.md
