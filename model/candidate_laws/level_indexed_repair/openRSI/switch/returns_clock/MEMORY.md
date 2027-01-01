# Does a clock change keep the same comparison?

**2a and 2b · Level-indexed repair v0.1.** A counts receipts from P. At the same 23,760 starting entrances on the same twelve [long releases][archive], three rules give identical counts for every ordered triple of B’s initial and first two answers at fixed exterior. On a third comparison their predictions range from the smallest possible return count to the largest. **The first wait already distinguishes the rules.**

Each release starts with 170,000 extra units at T. Use entrances 82–136 for enrolment and 137–2,116 as starts. A, C and D report their preceding last doors, with B withheld. At each selected recurrence of this exterior restart the same rule. The [replay](memory.py) checks all the books and uses recorded endpoints throughout. Each row below counts returns to the starting B door per release.

| Selector | First | Second | Third | First wait of 55 receipts |
|---|---:|---:|---:|---:|
| [P exchanges two digits][p] | 864 | 864 | 864 | 0 |
| [Q restores the starting answer](README.md) | 864 | 864 | 1,980 | 306 or 426 |
| Q with one changed digit | 864 | 864 | 108 | 108 |

These returns concern a single last-door reading. The later entrance has a larger ordinal on A’s clock. The earlier issues and receipts remain in the [books](../../../SPEC.md#observer-notebooks-and-agreement). None of these operations reverses an agreed record.

## The missing clock comparison

At fixed exterior write the cyclic index of B's door as $i$ modulo the multiplicity $d$. Read Q’s count as $j+dk$ modulo $d^2$. Choose the first later match whose rank among subsequent matches is $j$ modulo $d$ and whose two digits equal $(k,\delta-j-k)$ modulo $d$. Take $\delta=0$ for the original Q rule and 1 for the change. For a singleton always take the next match.

Because Q advances by 509 or 521 per tour of 55 entrances, the target always occurs within $d^2$ tours. The permutation
$$
(i,j,k)\mapsto(i+j,k,\delta-j-k)
$$
gives successive positions $i+j,i+j+k,i+\delta$. Each pair of first two positions occurs $36/d^2$ times at each starting position. The three singletons force $3\cdot36=108$ returns. Only those return at the third step when $\delta=1$.

**A measurement without B.** Count exterior matches through the first endpoint modulo $d$ to get $j$. Let $x$ be the difference of Q's two marks. Compute
$$
 k=(x+j)\bmod d,\qquad
 \delta=\big((x+j-k)/d+j+2k\big)\bmod d .
$$
Indeed $x\equiv k+d(\delta-j-k)-(j+dk)$ modulo $d^2$. The starting clock value cancels. For $d>1$ this identifies the setting in **44,928 of 44,928** trials across the two Q rules. A single reading suffices once the exterior and its multiplicity are registered.

**A measurement at A.** For P to wait one tour its tally would have to advance by $5(l-h)$ modulo 36, where $l,h$ are its starting base-six digits. Neither measured advance 7 nor 13 is possible. Unshifted Q waits exactly one tour on 306 starts with D at A and 426 with D at C, including every singleton in either case.

The second comparison gives a stronger check. Select separately for each rule the 864 starts where B's second answer matches its initial answer. All four doors have then returned, so A's elapsed count is a multiple of 55. Two exchanges restore P's tally modulo 36. Its increment per tour is coprime to 36, hence the wait on that schedule is a positive multiple of 36 tours. **P takes 36 or 72 tours. Either Q rule needs at most 18.** Across all starts, including failures to return, P and unshifted Q select the same first entrance only 144 times and the same second entrance zero times.

## How much waiting is necessary?

Here assume a periodic continuation of the census. Require a deterministic rule restarting at each chosen match, strictly positive waits, the exact uniform table of the first two answers at each starting door and a certain third return at every start. Then **the smallest possible worst wait at this exterior is $d^2$ tours**.

Fix one starting door. It occurs once per tour. Mark the occurrences at which the next two answers both repeat that door. The marks have density $1/d^2$ among its occurrences. Each mark must lead to another mark on the first wait, since the next three answers all repeat and the rule restarts. The forward gaps between marks average $d^2$ tours over a period. Some first wait is at least this long. Unshifted Q attains the bound. Its marks have $j=k=0$ and return exactly after $d^2$ tours. In the finite books all 426 such starts per release satisfy this wait.

The same proof works for $r$ jointly uniform answers followed by certain return, with bound $d^r$. Read $r$ base-$d$ digits from the same counter. Advance the position by the first digit, shift the digits left and append minus their sum modulo $d$. The first $r$ positions recover the digits by differences. Their increments with the next one sum to zero. The matching clock target occurs within $d^r$ tours by coprimality. This construction uses the minimum $d^r$ supplementary labels needed for deterministic prediction at a fixed starting door. It assumes sufficient tours with the same stride and equal coverage of every label. Only $r=2$ is tested here.

Run `python3 -IBS memory.py`. The schedules and registration are supplied. The waits count A's receipts, with no assumed common time or inferred rate of physical relaxation. Equal tables alone cannot justify treating different endpoints as the same event.

[p]: ../../community/path/tally/README.md#restarting-the-comparison
[archive]: ../../community/path/tally/restart.json.gz
