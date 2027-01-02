# Can two meters recover both purchases?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers **8 and 23** count payments to and from the two donors. At one clearance they can narrow the cumulative purchases to **eight possible pairs** and give the sum to within **one unit**. All six non-donors together can face the same eight choices even with every signed entry.

The two observers can recover **both amounts exactly** with a fixed follow-up. Clear 112 single units at 10, then 137 at 3. Keep one signed word per observer for the whole follow-up. Give them no indication of the switch, individual purchases, silent steps or intermediate clearances. This is the shortest successful fixed test using at most one switch of donor among individually cleared units with the specified two payment books. With unrestricted switches we prove a lower bound of 46. The optimum in that class is open.

[Exact replay](pair.py) · [Preparation and doors](../standalone.py) · [Single-meter limits and clearance argument](ADMISSIONS.md)

## What to compare at the cut

Use the [two calibrated launches](ADMISSIONS.md#what-the-observer-receives), command $c=0$ or $1$, and either known receiver priority. Admit work only at 3 and 10. Denote these amounts by $x,y$ in that order. Compare two clearances with the same protected balances. Only the two boundaries are supplied. In the interval record

| Observer | Incoming count | Outgoing count |
|---|---|---|
| 8 | $p$ from 3 | $q$ to 3 |
| 23 | $r$ from 10 | $s$ to 10 |

Form $C=(3p-r-q,\ 3r-p-s)$. The exact answer has the form
$$
 (x,y)= C + F_{\rm end}-F_{\rm start},\qquad
 F(a,b)=(a-\mathbf1_{b=2},\ b-\mathbf1_{a\ge1}).
$$

For the proof only, let $a,b$ be the numbers of slots advanced since the respective outgoing doors to 8 and 23 were used, modulo three. Equivalently subtract one from each donor's next slot index modulo three, using indices 0, 1, 2. The donors cycle through **8, 10, collection** and **23, collection, 3**. Hence their issue counts are $3p+\Delta a$ and $3r+\Delta b$. Their payments to one another are $p+\Delta\mathbf1_{a\ge1}$ from 3 and $r+\Delta\mathbf1_{b=2}$ from 10. Subtract all receipts from each donor's issues. The equal terminal balances give the formula. It applies to grouped admissions as well.

At launch $F_{\rm start}=(1+c,-c)$. At any clearance the possible correction vectors belong to
$$
 \mathcal O=\{(0,0),(1,-1),(-1,2),(0,1),(1,0),(2,-1),(1,1),(2,0)\}.
$$
Try all eight and discard negative answers. The sum of the coordinates of $F$ is $\mathbf1_{a=2}+\mathbf1_{b\ge1}$, between zero and two. Thus $C_1+C_2$ estimates total purchases from launch with error at most one.

| Information at the two meters | Maximum possible pairs | Worst error in each amount separately | Worst error in sum |
|---|---:|---:|---:|
| Known launch through a clearance | 8 | 3/2 | 1 |
| Arbitrary interval | 25 | 3 | 2 |
| Arbitrary interval followed by the test | 8 | 3/2 | 1 |
| Known launch followed by the test | 1 | 0 | 0 |

Errors are optimal worst absolute errors for real estimates. Half-integers round up in the error column for integer reports. For an arbitrary interval use $\mathcal O-\mathcal O$, which has 25 elements. Take the midpoint of the bounds for the quantity asked for. The examples below attain every listed width. They also show that an additional report identifying the pair at a single cut from launch requires eight possible values in the worst case. Sending the correction vector suffices.

## Equal books for different bills

Use $A$ for one unit at 3 and $B$ for one at 10, clearing after each. Write $P(x,y)=B^y A^x$. No purchase separators appear in the words.

* **Eight choices.** Take $(x,y)=(3-c,3+c)+o$ for any $o\in\mathcal O$. The eight programs $P(x,y)$ produce the same six nonempty signed books outside the donors. Both priorities pass. At 8 and 23 the readings are $p=r=2,\ q=0,\ s=1$.
* **Both meters are necessary for the one-unit guarantee.** Omit 8 and compare $P(3-c,3+c)$ with $P(6-c,3+c)$. Omit 23 and compare $P(2-c,6+c)$ with $P(2-c,9+c)$. In each comparison only the omitted meter distinguishes the two among the six non-donors. The totals differ by three.
* **Two arbitrary boundaries.** Start the interval at any one of the eight cuts above. Append $P(5-c-x,5+c-y)$. The six added words agree across all eight choices and the resulting next slots agree everywhere. Now append $P(15+c,15-c)$, restoring the calibrated launch slots at total purchases $(20,20)$. Finish the interval with any of the eight original programs. Its cost is $(20,20)+o_{\rm end}-o_{\rm start}$. The entire non-donor prefixes agree at both boundaries in all 64 combinations. This gives 25 different pairs. Holding the last choice fixed still leaves eight pairs with identical subsequent responses to **any** common follow-up. Even keeping all earlier signed entries cannot remove this uncertainty about the first boundary.

## Reading the follow-up

Prepare a lookup table once using the [single-unit clearing rule](../standalone.py). Enumerate the 2,080 cleared tuples of next slots for which the preceding outgoing links form a forest ending at collection. Both launches occur in this list. The checker confirms that either single admission preserves the list and that every tuple can be reached from each launch. The [clearance argument](ADMISSIONS.md#what-the-observer-receives) gives the same terminal slots for grouped admissions with the same donor totals.

For each tuple apply $B^{112}A^{137}$. Key the table by the two **concatenated signed words** at 8 and 23, with no other fields. Store the corrections before and after the test. All **2,080 keys are distinct**. Only one holder has surplus at a time, so reversing priority just relabels the incoming slots. Decode their payer identities before comparison. The opposite order $A^{162}B^{109}$ also gives 2,080 distinct keys.

After an exposure read the correction **before** the test and use it as $F_{\rm end}$. With a calibrated launch both costs now follow. For a new exposure without a known launch, run one test immediately before it and a second immediately after. Use the first test's **after** correction for $F_{\rm start}$. This protocol changes the preparation and excludes all test purchases from the measured counts. A retrospective follow-up cannot implement that first test for an already finished interval.

## Why fewer than 249 units fail with one switch

The proof produces collisions for every shorter fixed program in this class. An experimenter knows the commanded tape, and the two observers see only the two whole words from it. The question concerns exact recovery for every prior history.

1. The checker labels the cleared tuples by $\mathbb Z_{1040}\times\mathbb Z_2$. Starting at one tuple, apply $B^j A^i$ for $j=0,1$ and $0\le i<1040$ and label the result $(i+51j\bmod1040,j)$. All labels occur once. On every label A adds $(1,0)$ and B adds $(51,1)$. Thus every label is reachable and the actions commute on terminal slots. Let $T_{ij}$ advance by $i$ letters A and $j$ letters B.
2. Let $S_A,S_B$ be the sets where that unit is silent at both meters. Each has 911 labels. Let D contain labels where $AB$ and $BA$ give different concatenated words at either meter. There are just 48. Outside D, moving an extra unit past one opposite unit preserves both words and all terminal slots.
3. For a proposed tape W with $n,m$ letters A,B, respectively, put $X=S_A\cap T_{nm}^{-1} S_A$ and $Y=S_B\cap T_{nm}^{-1} S_B$. For a label in X compare stopping there with adding one silent A before stopping. The old meter books agree. To compare their test outputs, move the extra A in $AW$ to the end, one swap at a time. Unless a B step after prefix counts $(i,j)$ meets $T_{ij}^{-1}D$ at that label, the resulting words agree with $WA$. The final A is silent, so the two test results also agree despite different purchases. The same argument applies to Y with letters exchanged.
4. Consequently the shifted sets at the B steps must cover X and those at the A steps must cover Y. For $A^n B^m$ the respective shifts come from prefixes $(n,j)$ and $(i,0)$ with $j<m,\ i<n$. For $B^m A^n$ use $(0,j)$ and $(i,m)$. The checker takes these unions as finite sets. Among all first-order tapes of cost at most 271 only $(n,m)=(162,109)$ passes. Among all second-order tapes of cost at most 249 only $(137,112)$ passes. The direct decoding checks above prove sufficiency.

**Allowing more switches.** At prefix $(i,j)$ credit a B step with $|X\cap T_{ij}^{-1}D|$ and an A step with $|Y\cap T_{ij}^{-1}D|$. Even counting repeated hits, a successful path must earn at least $|X|+|Y|$. Maximize by taking the better of the two incoming totals at each grid point, starting with zero. For every $n+m<46$ the maximum falls short. This leaves open whether interleaving can improve on 249.

Run **python3 -IBS pair.py** here. These are finite consequences of the specified payment rule. They measure admitted work. Connecting that work to a particular source of energy or to a gravitational reading requires the [separate physical comparisons](../SOURCE_WINDOWS.md).
