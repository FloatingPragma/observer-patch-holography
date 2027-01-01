# One bit of A’s wait distinguishes the two directions

**2a and 2b · Level 2 and two bounded Level 202 placements.** At each selected return, B's answer looks like a fresh draw among all the answers compatible with A, C and D. Keep one extra comparison. **Did A wait at least 28 entrances after subtracting whole tours of 55?** Now every change of B’s answer has zero reverse count at the same bit. That is **1,116 of 1,980** starts on every release and schedule.

This tests a time-reversal hypothesis for the observations **and the rule selecting them together**. A directed selection rule can create the entire difference. It would be unsafe to infer a microscopic arrow of time from it.

## What the readers compare

Use the twelve [stored releases][archive] with 170,000 extra units at T. A counts payments from P. At each entrance compare A, B, C and D’s last numbered issues. Entrances 82–136 register a cycle of 55 distinct lists. For each start at entrances 137–2,116, keep the first selected endpoint under [P’s digit exchange][p] or either [Q restart][q]. All restore the exterior consisting of A, C and D. Use B only for scoring. These comparisons share records and overlap.

For a fixed exterior with $d$ possible doors at B, each ordered pair of doors occurs $36/d$ times. This gives the [conditional redraw](../README.md) at the first comparison. Write $i,j$ for the positions of the full starting and ending lists in the registered tour. A’s count $w$ satisfies

$$
w\bmod55=(j-i)\bmod55=r.
$$

For different lists the reverse requires $55-r$. Exactly one residue is at least 28. The total variation distance between the measured distribution and the distribution swapping the endpoints with the same wait is therefore $1116/1980=31/55$. The one bit attains the full distance. As controls, dropping the wait or keeping just $\min(r,55-r)$ gives distance zero. No seconds or synchronization enter these comparisons.

## Can changing the clock remove the difference?

In a separate test discard the raw count and give the 55 gaps arbitrary strictly positive durations repeated each tour. Keep the endpoints and the resulting duration. Here are the **smallest possible** distances from reversal, in units of one start out of 1,980. Each column may use its own clock.

| Attachment | C | P | Q | Q with offset 1 |
|---|---|---:|---:|---:|
| D at A | 5 | 1,086 | 976 | 976 |
| D at A | 33 or 138 | 1,084 | 992 | 992 |
| D at C | 5, 33 or 138 | 1,084 | 1,050 | 1,050 |

Place the phases on a circle of circumference one tour. Distinct endpoints can have equal forward and reverse durations only if both waits contain the same number of whole tours and the endpoints are diametrically opposite. For each unordered pair, group its two directional counts by whole tours. Sum the smaller count at each number of tours to get the pair's weight. Making the pair opposite would remove twice that weight from the unmatched count.

Chords joining opposite points must cross pairwise in the interior. Conversely any such family can be realized. Its sorted endpoints consist of the first ends followed by the second ends in the same order. Give each arc between consecutive endpoints equal length, assigning positive durations to the entrance gaps inside it. Every chosen chord now spans half a tour. The [reader](check.py) finds the largest total weight by including or skipping each chord, keeping only crossing candidates when including it. It then constructs integer durations and verifies the attained distance directly.

A stationary reversible explanation that fixes the door labels under reflection and treats the selected wait as time-even would require distance zero. Reversal of the records themselves is never performed. A model with a different reverse protocol, additional directional labels or durations changing between tours needs a separate comparison. These exact census distances carry no statistical claim for noisy readings.

Run `python3 -IBS check.py`. The replay verifies the archive digest and books, reconstructs the first endpoints and tests both controls and all price bounds.

[archive]: ../../../../../../../../../../../../openRSI/community/path/tally/restart.json.gz
[p]: ../../../../../../../../../../../../openRSI/community/path/tally/README.md#restarting-the-comparison
[q]: ../../../../../../../../../../../../openRSI/switch/returns_clock/MEMORY.md
