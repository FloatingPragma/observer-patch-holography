# Can a pulse reveal the sender's clock setting?

**Yes, under the stated measurement model.** Two pulse positions suffice to recover a stationary pattern at one receiver. A second receiver can close the missing readings even when the pattern changes. For an ordinary unforced release there is a [more economical reader](README.md) using only passive comparisons.

This is a contact variant of Janus Interval. Janus is the reference candidate and the final law is open. The clock setting here selects a distribution of angular turns. Identifying that distribution with a rate of proper time remains open.

[Stationary plan](PLAN.md) · [Reader](reader.py) · [Evidence](results.json) · [Changing pattern plan](CHANGING_PLAN.md) · [Reader](tomography.py) · [Evidence](changing.json)

## 1 · Keep the front and test the following product

[Immediate sensitivity](../TRANSIT.md) fixes the leading response on a unique shortest path. Skipping a decision can [lose a pulse train](../alternate/SILENCE.md). Keep sensitivity and look one position later.

Restrict to a binary correction on one contact, using only a suffix of earlier disagreements and invariant under complementing that suffix. Require it to vanish on the passive four-position cycles with either constant or changing disagreements. Those cycles contain all two-bit words. Their only missing three-bit words are 010 and 101. Therefore the shortest nonzero correction in this class must use three earlier bits and reverse the decision on exactly those two words. The [rule](rule.py) implements it without a phase counter. It does not impose a new travel time.

Let a probe at $s$ reverse one pole at position $T$. Write $d$ for the number of contacts to a receiver $r$, $p_s$ for the parity of the number of shortest paths to $r$, and $w_t=z_t+z_{t-1}$ for the background product changes. Use [the binary equation](README.md#1--what-is-carried-through-a-contact). At $T+d$ the receiver product differs from the unprobed product by $p_s$. This follows by induction since every crossing at full speed uses the current disagreement once. Consequently, on any odd path count, a new message bit changes the corresponding first available output even with earlier message bits present. Recover consecutive bits in order given the initial profile, known sender and start, sufficient remaining positions and no other intervention.

At $T+d+1$ the difference is

$$
(L^{d+1})_{rs}+M_s(T),\qquad
M_s(T)=\sum_{s=v_0,\ldots,v_d=r}\sum_{i=0}^{d-1}
 (w_{T+i-1,v_i}+w_{T+i-1,v_{i+1}}).
$$

Sum over shortest paths only in $M$. Indeed one additional position allows either the immediate operator at every step or one crossing using the latest delayed term. The older member of the alternating test cannot yet have changed on that crossing. Its value is the difference of the two background changes shown in the sum. The term returning to the same home after two positions cannot contribute this early. All later crossings must be immediate. This also accounts for coincident fronts by binary addition, with no superposition assumption at later positions.

## 2a · A single receiver on a fixed pattern

When $Lk=0$, the passive $w_t$ alternates between zero and $k$, starting at zero. Therefore $M_s(1)+M_s(2)$ sums the edge differences of $k$ once along each shortest path. Every intermediate value cancels. The linear term cancels too. This leaves $p_s(k_s+k_r)$. The receiver knows $k_r$ from its own first change. It reads $d$ from the arrival position of the sender's opening envelope and $p_s$ from the leading change. No contents of received words enter. Subtract the passive product four positions earlier for each following reading. For adjacent homes the first test uses position minus one, which repeats the opening. The initial implementation mistakenly used the last product there. The [boundary test](test_tail.py) checks that a later product cannot affect that comparison.

Across the [marked probes](trial.py) there are 180 ordered comparisons on twenty homes and 5,520 on eighty within the book lengths. The latter include 1,440 even path counts. All contrasts agree. The immediate control gives zero throughout and misses 60 and 1,740 contrasts respectively. The empty controls give zero as predicted. These are multiple readings of the same releases.

Supply the chart and solve $Lk=0$ with the known entries. Every receiver recovers the full pattern by radius two on twenty homes and six on eighty. At radius five, sixty of the eighty still have alternatives. This threshold concerns this particular contrast. It need not hold for a reader of additional records.

At 16 and 78 withhold sender 27 from both reconstructions. The shortest paths from 27 have length six, with three routes to 16 and one to 78. Give each reader only the receiver's changes from opening at positions seven through eleven of a new trial. Both decode all 32 messages from 27. Removing the correction in the forecast gives 8 and 4 correct respectively. The four openings used in turn have the same $k$. Their equivalence follows from the relative equation, so their order cannot label a message through this input. The angular control on sixteen new releases gives 903 straight first turns among 5,280 predicted short choices and 546 among 8,800 long choices, compatible with $1/6$ and $1/16$ under the planned bounds.

## 2b · Remove stationarity

Keep the initial products fixed through a free run and replica probes with fresh draws. Subtract the local free reading and the known linear term to get $M$. Pulse at two from $s$ and at three from each neighbour $j$ one contact closer to $r$. Their nominal arrival positions coincide. The sum of the latter readings cancels the entire suffix of each path, even if a neighbour has even path count. The empty suffix at $r$ costs zero. Since $w_1=k$ this gives

$$
M_s(2)+\sum_{j\ {\rm closer}}M_j(3)
=p_s k_s+\sum_{j\ {\rm closer}} p_j k_j .
$$

Starting at the receiver, recover $k_s$ at every odd count. Now only $k\in\operatorname{im} L$ is required. The initial products themselves need not be unique. Check the rank of the rows of $L$ at the recovered homes. No single receiver reaches full rank by these contrasts. Of the 190 reader pairs on twenty homes 100 do, and of the 3,160 on eighty 1,260 do. This is a calculation with the supplied contacts.

For twenty homes use 0 with 19, then 1 with 18. For eighty use 0 with 78, then 1 with 77. Only the preparer sees copies of the opening words. On each chart the [two pairs](changing.py) independently recover the same initial pattern. Omitting the suffix subtraction but retaining the correct closer bits misses 14 of 36 and 99 of 212 comparisons. Each larger pair fills four unseen entries by the image constraint.

On the two free books all 980 later choices and relative products match, including 916 at authors outside the readers. Ten fresh releases with and without interventions test the same inferred patterns. All 5,680 choices and relative products match. Dropping the correction misses 1,748 choices and 2,068 products. Freezing the first choice misses 2,606 choices. No additional fitting is involved. These predictions concern two initial patterns and controlled changes of opening. The [single-release test](README.md#what-about-the-actual-directions) checks individual angular statistics on separate draws.
