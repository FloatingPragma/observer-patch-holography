# Two observers test a clock by comparing messages

**2a and 2b · OW-26 and OW-27 · Level 202, bounded opening 1486.** Two observers can check how many times information had to pass between them. Their histories rule out a regular receipt clock for 8 of 11 funding mixes in a stationary comparison. Even a clock using the latest 80 receipt intervals at 19 faces a contradiction. A clock with more memory still admits two accounts, one with equal rates and one with a large rate change.

[Plan](FRONT_PLAN.md) · [Native instrument](acquire_fronts.py) · [Archive](fronts.json.gz) · [Independent reader](fronts.py) · [Gravity prediction](RELEASE.md) · [Source check](GRANT.md)

## The readings

Use the [same four starts](README.md), with X units at 3 and the remaining 1040−X at 10. At each of eleven settings, repeat on the same copy three times with a clearance between purchases. At each receipt of 19 and 40 read the [latest carried mark](../../../service.c) from the other. Each observer subtracts the other observer's count at the supplied cut, taking zero if the information predates it. These are updates through intermediaries. They can wait. No observer reads a service step as time.

For receipt i let f(i) be that mark. Assign zero links for f(i)=0. Otherwise assign one plus the opposite count of links at f(i). The histories are monotone and every opposite receipt through f(i) is in the causal past. By induction this computes the longest alternating chain ending at i. Use the larger terminal answer. Dropping a last odd link gives a chain that starts and ends at the same observer. These counts cover the recorded order. Unreported physical influences could add relations.

| X | 0 | 104 | 208 | 312 | 416 | 520 | 624 | 728 | 832 | 936 | 1040 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Receipts at 19 | 96 | 108 | 120 | 132 | 144 | 156 | 168 | 180 | 192 | 204 | 216 |
| Receipts at 40 | 216 | 204 | 192 | 180 | 168 | 156 | 144 | 132 | 120 | 108 | 96 |
| Links, command 0 | 64 | 72 | 80 | 88 | 96 | 103 | 96 | 88 | 80 | 72 | 64 |
| Links, command 1 | 64 | 64 | 60 | 58 | 56 | 53 | 56 | 58 | 60 | 64 | 64 |

**Registered checks.** Repeats, priorities and worker traversals agreed. On four further controls put 936 at 21 and 104 at 10 or 38 with command 1. The signed endpoint books agree, as do the final marks 106 and 200. At receipt 5 of 19 the mark is 1 versus 4. The maxima are **65 versus 71**. All 42,432 marks on the 136 exposures agree with independent issue and receipt matching on the eight books. The acquisition checks both traversals before storing one copy. The following clock tests were developed after acquisition.

## Which clocks fail?

Assume both observers stay at fixed stations in a stationary comparison during a trial. Let $R_X$ be the proper duration at 19 divided by that at 40 for the same interval of the comparison. Allow a free phase between the observers. When an interval at 19 encloses one at 40, the first duration exceeds $R_X$ times the second for positive travel times. The reverse enclosure reverses the inequality.

**Uniform gaps.** If each station has equally spaced receipts with one whole period of its book per common exposure, the normalized dates at the two stations are $i/n$ and $j/m$ up to an offset. For X=208 and command 0 the records give $19[62]\prec40[63]$ and $40[190]\prec19[120]$. The offset of 40 would have to exceed $62/120-63/192$ and fall below $120/120-190/192$. The order rules this out, independently of either clock's gain. All 96 intermediate unbalanced exposures fail. Zero, 520 and 1040 pass this necessary test.

**Unmarked histories.** Try the [square-root durations](README.md#a-test-of-the-clocks) $k_i\sqrt{n_i}$ per whole exposure. At 19 two exposures at X=0 produce the same 384 signed entries as one at 832. Both start from the same local history. At 40 compare twice 1040 with once 208. Additivity requires $2\sqrt{96}=\sqrt{192}$, which fails. Any clock based solely on the entire signed book with no additional charge for hidden boundaries fails here. The carried marks distinguish those trials.

**Even with a recent history.** Compare X=416 and 624, command 0. Through the following receipts the local words and raw marks at both observers agree across the preparations. The marks give
$$
19[83]\prec40[85]\prec19[86]\prec19[122]\prec40[124]\prec19[125].
$$
Let B be the proper duration at 40 from 85 to 124. Any rule using that observer's given prefix assigns the same B in both trials. For 19 call the outer and inner intervals A and a. Use the outer enclosure at 624 and the inner at 416. Then
$$
A/a > R_{624}/R_{416} = 168/144 = 7/6 .
$$
At 19 each receipt is followed by one issue. The signed entries and carried increments repeat every three receipts from receipt 3 through 125. Any positive rule for a gap that uses up to 80 preceding gaps of these records and the current gap, invariant under translating the counters, repeats every three throughout the two intervals. It gives exactly $42/36=7/6$. This excludes that class, even allowing the entire measured prefix at 40. Absolute counter labels, other local signals and longer memories are outside the test.

**A second constraint with unrestricted memory.** At X=312 and 728 the two prefixes agree through 95 receipts at each station. Start with 40[1] to 40[93], before either observer has receipt 94. Keep the largest opposite interval enclosed by the marks, starting with 19[2] to 19[92]. Alternate, using 728 for each outer interval at 19 and 312 at 40. After 30 enclosures the remaining interval is 40[45] to 40[49]. The outer duration must exceed the inner by a factor $(15/11)^{15}>104$. This uses only that identical prefixes give identical elapsed readings and the two full exposure ratios hold. It requires no regularity between marks.

## Ask each of the other six observers

Use the same common prefixes, this time starting at 40[3] and ending at 40[93]. After 28 enclosures the interval is 40[45] to 40[52]. The required duration ratio exceeds $(15/11)^{14}>76$. On 40's receipt clock the raw ratio is only $90/7$. Check a different observer's book without knowing its gain.

For each of 8, 21, 38, 23, 10 and 3 take the latest receipt known before the long interval and the first reached after it. For the short interval take the first and last receipts enclosed by it. For example with X=312 and ordinary priority the two intervals at 23 are 8 to 282 and 138 to 154. If 23 is stationary over this comparison, the ratio of its two elapsed durations must be even larger than 40's. No dating of individual issues is needed.

Count every type of signed posting after the opening receipt through the closing one, including the final receipt. The long interval contains at most **31 times** as many of each type as the short one, on **every one of the six books**, both mixes and both priorities. At 3 and 10 the factor is at most 20. Thus even one such stationary observer with additive fixed nonnegative durations per posting type and positive elapsed durations rules out the proposed branch. The prices can differ by observer, type and preparation. If each occurrence instead has a positive price, some type at each stationary witness needs a largest-to-smallest price ratio greater than $(15/11)^{14}/31>2.47$. Extra cost between postings has to be included in any such pricing.

## What remains possible

The following finite constructions test sufficiency of the data. Give the clocks the local start cuts. Identify a receipt by the observer and its sequence of clipped marks so far. Across all exposures there are 4,702 such prefixes. Exactly 47 finish a book. No finishing prefix also occurs as a continuing prefix. A lookup using only the past can therefore recognize the final receipt on this panel. This is a fitted dictionary with no claim on future programs.

Set $s=i+f(i)$. It increases along each local history and each alternating transfer. On a transfer to i from j, $j\le f(i)$ and the opposite mark at j is below i. The last receipt at either end has no later receipt at the opposite end in the measured order. Set both starting readings to zero in their own units.

* For equal rates give an intermediate receipt time $s/312$ and a final receipt time one.
* For the square-root comparison give an intermediate receipt time $k_i 2^{s-312}$ and a final time $k_i\sqrt{n_i}$, where i in the subscripts labels the station. Dividing by the exposure duration preserves strict order because the power at least doubles on a transfer and the two square roots differ by a factor at most 1.5.

The reader checks all ordered pairs implied by the local sequences and latest marks, exactly. For cuts that also contain trailing issues, halve all receipt readings and reserve the last half of each duration for the tail. Unseen intermediary events can be inserted in order between these dates because the signed graph induces the checked endpoint order. On this finite domain positive flight costs can be chosen sufficiently small, leaving time for waits. This supplies no physical clock, unique flight time or angular survey. A measured elapsed ratio for the two nested intervals at 40 would distinguish the accounts. The equal-rate construction gives exactly $(93+92-1)/(49+47-45-44)=184/7$, about 26.3. The square-root branch must pass the strict inequality above.

Run `python3 -IBS fronts.py` here. To compare the native service with the archived readings use `python -B acquire_fronts.py` in the repository environment.
