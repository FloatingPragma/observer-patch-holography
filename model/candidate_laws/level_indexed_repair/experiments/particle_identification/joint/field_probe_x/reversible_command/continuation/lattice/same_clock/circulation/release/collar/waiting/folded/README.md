# Symmetric waits still fail reflection positivity

**2a and 2b · Level 2 and two bounded Level 202 placements.** A keeps just one bit of the [folded wait](../README.md). P and both Q schedules give the same independent fair first two bits. Even the three-bit counts agree with their reversals. Yet every stationary continuation gives **−2** where reflection positivity requires at least zero.

## What A measures

Use the twelve [170,000-unit releases][books] and the same starts at entrances 137–2,116. Keep the 11 exterior reports of A, C and D occurring twice per tour of 55, giving 792 starts per release. On each wait count A’s receipts from P. Write $S=+1$ if the count is divisible by 55 and $-1$ otherwise. This asks whether the folded residue is zero. No B reading enters the test.

Restart after each selected entrance. At each exterior every first pair occurs 18 times. The third sign obeys

| Rule | Third sign | Left statistic $F(a,b)$ |
|---|---|---|
| [P exchanges digits][p] | $S_2=S_0$ | $b-a$ |
| [Q with offset $\delta$][q] | $S_2=\sigma S_0S_1$ | $b(1-\sigma a)$ |

For Q, $\sigma=(-1)^\delta$, positive at offset zero and negative at offset one. The three displacements sum to $\delta$ modulo two. P repeats the first displacement.

## Reflect through the entrance after two waits

Treat each sign as unchanged under reversal of its interval. The two sides read $F(S_0,S_1)$ and $F(S_3,S_2)$, with the sign nearest the entrance second in both arguments. Any **stationary extension** must obey the same triple rule one step later. Hence $S_3=S_1$ for P and $S_3=S_0$ for Q. On the four equally frequent initial pairs, the product is twice zero and twice $-4$. Independent fair signs have the same first pair and give the square of the mean, zero here.

**Check without assuming stationarity.** All fourth waits are recorded for both Q rules and give the predicted mean. P has 9,328 of 9,504, with at most 23 missing per release. Either value of a missing sign gives zero or $-4$ by the measured triple rule. At least 373 measured products per release are already $-4$. No completion restores positivity.

Run [the replay](check.py) with `python3 -IBS check.py`. The tests concern the supplied selection rules and these time-even marks on overlapping windows. They assign no duration to an entrance and imply no microscopic arrow of time.

[books]: ../../../../../../../../../../../../../openRSI/community/path/tally/restart.json.gz
[p]: ../../../../../../../../../../../../../openRSI/community/path/tally/README.md#restarting-the-comparison
[q]: ../../../../../../../../../../../../../openRSI/switch/returns_clock/MEMORY.md
