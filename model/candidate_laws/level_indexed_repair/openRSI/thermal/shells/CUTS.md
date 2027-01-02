# Who can tell when the exposure ends?

**2a and 2b · PC-010417 · OW-26 and OW-27 · bounded opening 1486.** A clock priced by whole exposures needs to know which receipts belong together. At 19 and 40 the signed payment books can lose that information. **Either 8 or 23 can recover it independently**, using one payer bit per receipt from an agreed start. Neither needs further boundary notices.

| Reader | Write one when paid by | Distinct complete words | Latest receipt needed to identify the purchases |
|---|---:|---:|---:|
| 8 | 3 | 256 | 389 |
| 23 | 10 | 275 | 398 |

Under the [certain retrieval criterion](../pulses/FACTS.md) both readers predict the number of receipts in the block at **both** end stations. The two answers have to agree on every permitted history. This supplies the boundaries used by the [clock hypothesis](OPTICS.md). Whether the resulting durations predict physical pulse spacings is still an independent question.

## The agreement and its scope

Start at the cleared opening with the original correspondence between payment slots and neighbours. Keep the named witnesses and their receipt order. For each block the apparatus buys 1,040 units, of which $X=0,104,\ldots,1040$ go to the left pair and $Y=1040-X$ to the right. Shift H of X from 3 to 21 and K of Y from 10 to 38, with none or all shifted on each side. This gives 40 distinct purchase lists. Deliver jointly or in the [specified interrupted mode](PLAN.md) and clear before the next block. The answer is the list of purchases, including placement. The service mode itself need not be identifiable.

**How to read.** Each witness forms a list of possible bit strings from the payment rule, allowing either command, priority and initial service lane. With each receipt discard entries inconsistent with the observed prefix. When all survivors name the same purchase list, report it. At the predicted end check that the entire string is on the list and begin again. An incomplete final block does not certify a completed purchase. An input outside the menu can require a different reader.

**Why this works for any number of blocks.** [The checker](cuts.py) applies the cyclic service to all $40\times2^4=640$ cases. Every block restores the initial working balances and next payment slots. Subsequent payments use those quantities, the service lane, the incoming work and the fixed ordering rules. Accumulated records and carried marks persist and need no reset. The table already allows either lane at the next block. Each distinct complete word names only one purchase list. No complete word is a proper prefix of another. Thus the first word in any permitted concatenation is unique. Removing it repeats the same problem. Each reader can parse its own book with no common timestep and without consulting the other book.

The worst receipt in the table is exact for that report and menu. Sort the strings. The longest prefix shared by two different answers occurs between neighbours, since all strings with the same prefix are consecutive. One more bit beyond the longest such tie suffices in every case. The pair tied that long proves optimality.

**A forecast with payments still to come.** At the first receipt identifying the purchases, 8 has at least 52 receipts left and 23 at least 50. For each complete word the checker locates the first decisive prefix by comparing it with every word giving a different answer. It checks that exact receipt again by scanning the bits in order until all surviving possibilities agree. It then counts later issues to the adjacent end. **At least 17 payments to 19 or 40 respectively still follow** in every case. Each witness knows its earlier payments, so subtract that number from the predicted end total to report the remaining count. The lower bound also follows from balance. A witness gets no direct grant and cannot issue more than it has received. At its decisive receipt the matching issues for that receipt and for all later receipts still have to occur. At least 51 issues remain. Every three consecutive issues pay the end once. The replay attains 17 at both witnesses.

For comparison at a distance, match the end receipts with the witness's subsequent payments by order. This is a prediction made before those payments in the witness's own book. It does not posit a separate channel by which the other station receives the forecast.

By the [closed payment comparison](README.md#what-the-observers-actually-measured), the predicted lengths are

$$
 N_{19}=96+3X/26,\quad N_{40}=312-N_{19},\qquad
 N_8=3N_{19},\quad N_{23}=3N_{40}.
$$

Each end receives only from the adjacent witness. Comparing the successive reports with the matched receipts at each end fixes the cuts in those books too. An announcement made later gives a retrospective comparison. No signal is assumed to reach a different observer before its last receipt. For an extreme block the predicted end counts are 96 and 216. These are exactly the inputs to the [two independent optical trials](OPTICS.md#a-wider-separation).

## Native comparisons and a failed extension

* **192 archived blocks.** Join the [earlier records](records.json.gz) as strings within each opening, concealing all boundaries and the order list from the reader. At each witness all four 48-block lists decode exactly. This is a reanalysis of separate blocks.
* **44 native runs of three blocks.** On the [repetition experiment](FRONT_PLAN.md) ([native records](fronts.json.gz)), keep each of the 44 runs intact. Give each reader its unmarked tape across all three actual services. Neither receives the number three. Both recover every list, including at the two extreme purchases. Both also identify all four separate shifted controls. The reader uses no carried clock mark.
* **24 different schedules.** With the [earlier single-unit trains](../pulses/README.md) the purchases lie on the same grid and the end words still agree with the count formula. **Both dictionaries reject all 24 tapes.** The interruption convention is material. Other schedules could instead be mistaken for a permitted one. The test requires the promised apparatus.

## What would be lost at the ends?

At 19 every complete signed word repeats the six local codes 3,1,3,2,3,0. At 40 the pattern is 3,2,3,0,3,1. The three codes equal to 3 are receipts. The others are issues. Retain these words without carried marks, intermediate cuts or dates. At either station a total of N receipts fixes the whole word. Even the **pair** of end words cannot distinguish two blocks giving counts $(108,204)$ at 19 from two giving $(132,180)$ there. Both give 312 at each end. Yet the two sums of square roots differ.

Suppose station i assigns $k_i\sqrt n$ to a completed block of n receipts, with one fixed positive gain. Add the durations of successive blocks. At one end alone, with even the number of blocks unknown, the **optimal worst relative error is 20%** for the eleven mixes. Every possible sum divided by the gain lies in $[N/\sqrt{216},N/\sqrt{96}]$. Estimate it by $2N/(\sqrt{216}+\sqrt{96})$. The two relative errors at the extremes are equal. Both extremes occur at $N=864$, from four blocks of 216 or nine of 96. No estimate can beat the common error on that identical word. Restricting to the original six mixes gives $(\sqrt{17}-3)/(\sqrt{17}+3)$, about 15.77%, with 17 blocks of 108 or nine of 204. These errors concern the reconstruction of a proposed clock. They assign no uncertainty to an actual physical elapsed time.

**How many additional answers would give the exact duration?** On the six original mixes, let m be known, or read it from the two end totals whose sum is $312m$. For a given total at 19 count the histograms of length m from $108,132,144,168,180,204$ with that sum. That count is the exact number of extra labels required on that pair of books for elapsed duration alone. The square roots reduce to $6\sqrt3,2\sqrt{33},12,2\sqrt{42},6\sqrt5,2\sqrt{51}$. They are rationally independent. In the field generated by the square roots of $2,3,5,7,11,17$, distinct products have distinct sign characters. The prime square classes are independent by unique factorization, so all sign choices occur. Averaging the signed relation against each character isolates its coefficient. Thus different histograms require different answers. Sending the histogram index within the known total suffices for both end durations.

| Blocks | 2 | 3 | 4 | 8 | 10 | 20 |
|---|---:|---:|---:|---:|---:|---:|
| Worst number of labels | 3 | 4 | 8 | 49 | 93 | 912 |

This number grows on the order of $m^4$. There are $\binom{m+5}{5}$ histograms and at most $8m+1$ different totals spaced by 12. Conversely any four multiplicities and the two totals fix the other two multiplicities. In the terminology of [retrieval from declared records](../pulses/FACTS.md), the two end books can lose a fact that 8 and 23 each recover. This result uses the payer order from those other observers. It assumes neither a universal clock nor an underlying spacetime.

Run **python3 -IBS cuts.py** in this directory.
