# How much of 33's history must a predictor retain?

**2a · Sequential comparisons at 33.** A common device that produces the two marked 704-turn records with certainty needs **1,391 distinguishable memory values**. This is exact even if the device is quantum. On the entire family of 144 cyclic reply words the number rises to **336,191,472**. A 77-turn frequency test suffices to force that number without marks identifying the schedule or the clock origin.

[Exact replay](memory.py) · [Recorded prefixes](history.gz) · [Funding choices](HISTORY.md) · [One-step comparison](NEXT.md) · [Law](../../../../SPEC.md)

## What enters the device

Use [the same two continuations](HISTORY.md#a-forecast-that-survived-the-controls) after the Level 2 seed 1492 settlement with 14 million at 58. A turn is three issues on 33's own book, in order to 96, 38 and 0. The report is the three return bits. A trial can end inside a turn. No physical duration is assigned. At worker 7 the two schedules D33 and D39 withhold replacements on its own collector issues $(1,33,72)$ or $(1,39,72)$ out of 72. The two priority readings agree.

Test a **single repeated instrument**. Each step it outputs one turn report and passes memory to the next step. The initial preparation may depend on the schedule. Once started, the device has no further input. Count any usable clock, laboratory program, classical record, retained ancilla or feedback in its memory. A quantum instrument uses completely positive outcome maps summing to a trace-preserving map on a space of dimension $d$. Each subsequent use is identical. Any fixed number of future reports is one measurement on the current memory.

This asks what an autonomous account of the reports would need to carry. The actual funding apparatus uses the workers' counters. Supplying those counters or rereading a growing book for free changes the question. The [one-step construction](NEXT.md) represents separate conditional distributions with weights supplied for each class. It placed no bound on the memory of a common repeated instrument.

## First test with marked starts

The replay decodes the two measured suffixes on 33 directly and checks all the payments on the seventeen books. For this first question require the exact marked output on each preparation through the recorded 704 turns. The prediction of certainty uses the deterministic opening and funding protocol. One sample alone would give no such statistical guarantee. Nothing beyond those recorded turns is prescribed.

List every nonempty suffix of each output, one for each possible cut before the end. Identify equal suffixes. Keep a suffix if it is no proper prefix of another in the list. Call these the leaves. Any two leaves disagree before either ends.

| Marked preparation | Cuts | Different suffixes | Leaves |
|---|---:|---:|---:|
| D33 | 704 | 704 | 698 |
| D39 | 704 | 704 | 698 |
| Both, common instrument | 1,408 | 1,397 | 1,391 |

**Lower bound.** For each leaf take the memory at one corresponding cut. Reading the next reports identifies the leaf with certainty. In the combined test 76 turns suffice. Truncating every leaf after at most 76 turns still leaves distinct strings with none a prefix of another. A shorter suffix can be recognized as soon as it ends, with no end marker. There is a control for 75. Just after turn 612 the two preparations give the same next 75 reports and differ only on 0 at turn 688.

For any measurement trying to identify one of $n$ uniformly selected cuts with memories $\rho_i$ and effects $E_i$, the success probability satisfies
$$
 \frac1n\sum_i\operatorname{tr}(\rho_i E_i)
 \le \frac1n\sum_i\operatorname{tr} E_i\le\frac dn .
$$
In particular a 1,024-dimensional device succeeds on at most $1024/1391$ of this uniform leaf test. The decoder has no index or cut length as input. The bound also applies when an erroneous prefix is counted as failure, by allowing subnormalized memories. Exact success needs at least one dimension per leaf.

**Attainment.** Use one classical value per leaf. Output its first symbol, then move to any leaf extending the tail left after that symbol, allowing equality. Such a leaf always exists since the tail is a suffix, possibly empty. Start at a leaf extending the requested full output. Each step preserves the required remaining prefix. The replay runs this construction. A diagonal instrument on the corresponding orthogonal basis does the same.

## Second test with no clock origin

Now count every turn once in a full cycle. These are the inferred [periodic continuations](CALLS.md#what-was-run-and-what-follows-exactly) with enough storage. Only two schedules in this comparison have new books in HISTORY. Its other schedules follow by the branch argument. Require stationary **output probabilities**, so the same block law holds at every starting turn. There is no need to postulate stationary hidden memory.

For each schedule the measured words $A,B$ for 96 and 38 have lengths 123 and 703. The deduced word $C$ for 0 has length 81. [The twelve trial tests](HISTORY.md#which-schedules-pass-the-twelve-trial-tests) leave 144 different choices of $C$ among 576 schedules. Count these words equally in the pooled comparison. Each has four schedules. The joint period used for counting is
$$
 P=\operatorname{lcm}(123,703,81)=41\cdot703\cdot81=2,334,663 .
$$
The three positions range freely except that the positions of $A,C$ agree modulo 3. To check how many different windows occur we need no table of millions of turns.

1. Compare all circular windows of $A$ by their starting positions. They first become distinct at length 48. For $B$ this length is 61. Since $B$ has independent position, 60 cannot identify the joint phase even at one schedule.
2. At length $k\ge61$, group the $C$ windows by the pair consisting of their starting position modulo 3 and their $k$ bits. Every group combines with exactly 41 positions of $A$ and 703 of $B$. The residue can already be read from the $A$ window. This counts joint windows without any extra label furnished at the input.
3. For one word at a time, the first identifying lengths are 61 for 138 choices including D33, D39 and D2, 62 for three and 66 for three, including skips $(1,3,72)$. Pooled over the whole family, the numbers of distinct joint windows at 75 and 76 are 325,728,723 and 336,191,472 respectively. The latter is exactly $144P$.

### Why one more report is decisive

Suppose $h$ consecutive reports identify every possible current phase, including the choice of word when pooled. The exact stationary $(h+1)$-report frequencies then give a unique successor at each window. Iteration gives the entire periodic continuation with certainty given the window. The map to the next $h$ reports shifts each phase by $h$ and is a permutation of distinct windows. At the cut after the initial window, one common future measurement distinguishes all the corresponding memories. Thus $d$ is at least the number of phases. A classical cyclic permutation storing the word and current phase attains equality, with a uniform initial phase. The word register is included.

This test is shortest among **consecutive stationary block laws**. Through length $h$ alone a smaller stationary classical model works whenever the $(h-1)$-windows collide. Use one value per distinct $(h-1)$-window, initialized in its observed frequency. Emit the next report with its observed conditional frequency and shift the window. Equality of the two $(h-1)$-marginals ensures stationarity. This matches every required frequency through length $h$.

| Preparation information used in scoring | Smallest forced dimension for full cycles | Shortest sufficient block length |
|---|---:|---:|
| D2 alone, D33 alone or D39 alone | 2,334,663 | 62 |
| All 144, scored separately | 336,191,472 | 67 |
| All 144, pooled equally | 336,191,472 | 77 |

When scored separately, 67 forces each word's complete continuation. A common future measurement of length 76 then distinguishes even memories prepared under different schedules. For the shorter control, use separate classical registers for each schedule and compress at least one that needs 66 identifying turns by using 65-turn windows. The scoring label is never supplied to the running instrument.

## How much can 33's own clock supply?

Change one premise. Let 33 tell the predictor its own turn count modulo $q$ before each step, counted from the funding opening. Give the predictor this reading at no cost. When counting starts at an unmarked point in the run, the supplied clock has **kept going**. No clock at another worker is needed. Write $g=\gcd(P,q)$ and let $m$ be the number of distinct scheduled words in the required cyclic law. For the exact continuations the remaining memory dimension is precisely
$$
 d_{\min}=mP/g .
$$

For the lower bound use the full cyclic law just forced. A 76-turn history fixes the entire future. For each scheduled word select one such history of positive probability, further conditioning on any current clock reading with positive conditional probability. The future remains certain. Advance to a specified common clock reading and then by multiples of $q$. This visits $P/g$ different phases per word. At that same reading each future use receives the same sequence of clock inputs. The next 76 reports distinguish all $mP/g$ possibilities, giving the bound as before.

For attainment store the word and the integer quotient of its phase $t\bmod P$ by $g$. The clock gives its remainder modulo $g$. Advance the quotient cyclically when that remainder wraps. On initialization take the output phase uniformly in a cycle with the clock aligned. A count modulo 703 thus leaves 3,321 positions per word. A count modulo $P$ leaves only the word label. If instead the counter is reset to a common zero at the beginning of every unmarked sample, no saving follows. Immediately after the first 76 reports all $mP$ distinct futures are possible at the same counter reading. This difference concerns the events from which the observer counts, with no assignment of elapsed duration.

## What about the receipt clock?

Observer 33's [credit](../../../../SPEC.md) advances on receipts. Count from the settled opening. Before each turn give just this cumulative credit modulo $q$ to the instrument for free. Demand the aligned comparison, including which turn histories occur together with each credit reading. Sample uniformly over a joint period of reports and clock, so the counter keeps running at an unmarked start. Each turn adds the number of ones in its three return bits. Every word has
$$
 U=48P/123+329P/703+39P/81=3{,}127{,}794
$$
receipts in $P$ turns.

At a fixed current reading, the next 76 reports are still **one measurement** on the retained memory. The decoder can compute every intermediate credit from its starting value and the reports so far. The dimension bound by distinguishable phases at the same reading therefore still applies. No knowledge of any future reading is given in advance.

* For $q=703$, $U$ is coprime to $q$. Each phase visits every reading as successive cycles pass. Thus even with this free credit the dimension is exactly $mP$. The turn count with the same modulus saved a factor 703.
* For $q=U$ the exact dimension is **$3m$**. In every one of the 144 continuations, just after 3,238, 3,239 and 3,240 turns, 33 has received exactly 4,340 payments. The two intervening reports are both $000$. These are deductions from the recorded periods. The three cuts per word therefore give $3m$ different futures at the same credit. Conversely the 0 branch never has three consecutive losses, even across a period boundary. The cumulative credit is nondecreasing and increases by $U$ per period. Any residue modulo $U$ therefore occurs no more than three times per word in one period. For each credit reading list the compatible pairs of word and phase, and store just the index into that list. The report fixes the new credit and the next phase so the new index is determined. This attains 432 memory values for the whole family and three for one word.

The second comparison also works with unbounded credit counted from the same opening. Holding 33's receipt count fixed need not hold its next reading fixed. Issues between credits matter. No conversion of these counts to elapsed duration enters either comparison.

## Tolerance in the pooled test

Write $K=144P$. The ideal 152-turn distribution has $K$ equally likely pairs of 76-turn words $(i,\pi(i))$, where $\pi$ is a permutation. Let a candidate give word $i$ with probability $p_i$ and the correct next word with joint probability $q_i$. Reading the second word uses effects $E_{\pi(i)}$ on the memory after the first. Therefore $q_i\le p_i\operatorname{tr}E_{\pi(i)}$. The probability overlap with the target satisfies
$$
 1-d_{\rm TV}=\sum_i\min(1/K,q_i)
 \le K^{-1/2}\sum_i\sqrt{q_i}\le\sqrt{d/K} .
$$
This version requires no stationarity of the candidate. If only stationary 77-turn probabilities are available with total variation error $\epsilon$, the overlap for 152 turns is at least $\max(0,1-76\epsilon)$. Indeed retain the common mass of the first 77 reports. It continues uniquely unless one of the next 75 overlapping 77-turn windows is forbidden, losing at most $\epsilon$ at each step. Hence $d\ge K\max(0,1-76\epsilon)^2$. This is a tolerance bound, with no noise level assigned to the repair records.

The counts measure how much predictive information the detector and its protocol jointly require. They do not identify quantum degrees of freedom in the substrate, force nonclassical evolution or turn work into a spatial range. A classical construction already attains every exact minimum here.

Run `python3 -IBS memory.py` here. The replay uses the two archived receipt priorities, the finite period proof and exact comparison of binary strings.
