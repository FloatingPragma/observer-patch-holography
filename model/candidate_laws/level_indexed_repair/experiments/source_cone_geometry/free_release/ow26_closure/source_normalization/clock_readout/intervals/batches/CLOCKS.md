# Can W predict the next return from the price and its whole book?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** Two preparations give W the same 94 signed entries, the same 31 reports from C and the same price of five at the exterior cashiers. They disagree on whether two constant tick lengths fit their shared delivery order. C's sixth receipt settles this comparison and predicts a later difference in W's own book. The experiment leaves physical clock calibration, gravity, particle identity and the final law open.

[Preparation and price](README.md) · [Prediction before extending the runs](NEXT.md) · [Reading](next_reading.py) · [Clock comparisons](rates.py)

## What C can add

Keep W's record under direct A on the previously measured [occupied schedule](forecast.py) through grant 33. W sees the start and end. Keep the signed book and the latest credit reported from C at each W receipt. W learns 0 six times, 2 nineteen times, 4 three times and 7 three times.

Search all 15 preparations and all positive subdivisions of 33 with clearance between grants. Reject a next batch only if the resulting W entries or reports differ from the selected book. For a fixed preparation and cleared total, the lengths already consumed are fixed. Carry C's reports between batches as in the [composition proof](README.md#why-the-interval-books-compose). Exactly three preparations remain. In each, stops at 7, 10, 13, 15, 16, 17, 18, 31, 32 and 33 are compulsory. Any subset of 1 through 6, 8, 9, 11 and 14 may be added. No other stops occur.

At its sixth receipt C records a latest credit of W. C can retain one bit, whether this credit exceeds 25. Extend the series by eight more single grants at W, with ordinary clearance between them. The 22nd entry below counts both issues and receipts after grant 33.

| Preparation | C reads at 6 | Two constant ticks through grant 33 | W learns at receipts 32 to 34 | W's 22nd new entry |
|---|---:|---|---|---|
| Direct A or B paid by the donor | 22 | Possible | 10, 10, 10 | Issue to …788105 |
| Direct B | 28 | Impossible | 8, 8, 8 | Receipt from …788151 |

All **3,072** predicted histories matched at both collar widths, including the first 21 identical ordinary entries after the stop. This checks a transfer from earlier measured intervals and known single-grant continuations. C is a second reader. The test compares the books afterwards. It gives W no additional channel for learning C's answer in advance.

## Which clocks can agree?

Write $W_i$ and $P_j$ for increasing real labels on receipts at W and its registered partner P. Ask whether labels of the forms $u+vi$ and $s+tj$, with positive $v,t$, can respect the reported order. Only positive delivered marks constrain the comparison. A zero supplies no cross-order. Units and offsets are free. The labels order these events. They carry no assumption of simultaneous repairs, a signal speed or an underlying cosmic time.

With direct A or donor B, all comparisons through grant 33 admit $W_i=i$ and $C_j=9j/2-3$. With direct B the reports give

$$
C_2<W_7<W_{28}<C_6<C_7<W_{29}.
$$

Thus four C intervals contain 21 W intervals, but one W interval contains one C interval. If both were regular, the ratio of C tick length to W tick length would have to exceed $21/4$ and be less than one.

The wait between grants could affect that number. Keep only the batch from 18 to 31. W and C have received 13 and 3 payments at the opening and 29 and 8 at the end. On direct B the books still give

$$
C_4<W_{26}<W_{28}<C_6<C_7<W_{29}.
$$

Two C intervals strictly contain two W intervals. The next W interval strictly contains one C interval. This alone excludes constant lengths, even with no intervening clearance. The discrepancy could be arbitrarily small on this shorter comparison.

## A sharp bound from two books

Let $D_W$ be the longest W receipt interval divided by the shortest on a common labelling. Define $D_P$ the same way. If W at receipt $i$ reports $j>0$, and P at receipt $l$ reports $k>0$, require $P_j<W_i$ and $W_k<P_l$. Over pairs of such entries set

$$
L=\max_{k>i}\frac{k-i}{l-j},\qquad H=\min_{j>l}\frac{i-k}{j-l}.
$$

The denominators are positive by order. Empty extrema give zero and infinity respectively. The infimum of $D_W D_P$ over the stated comparisons is $\max(1,L/H)$. Two constant lengths fit exactly when $L<H$.

* For $k>i$, the $k-i$ W intervals lie strictly within $l-j$ P intervals. The longest P interval divided by the shortest W interval exceeds $L$ when the maximum exists. The other nesting gives the reciprocal bound $1/H$ on the longest W interval divided by the shortest P interval. Multiply. At $L=H$ the strict signs still exclude equality.
* Conversely fix $W_i=i$. Choose $0<m\le M$ with $m<H$ and $M>L$. Take the maximum, over the P readings of positive W marks $k$ at $l$, of the functions
$$
k+\epsilon +\begin{cases}
m(j-l)&j\ge l,\\
M(j-l)&j<l .
\end{cases}
$$
Call this maximum $P_j$. Each function advances by between $m$ and $M$, hence so does the maximum. At $l$ it exceeds $k$. At any $j$ reported to W at $i$, every term at $\epsilon=0$ is strictly below $i$ by the bounds on $m,M$ or by order. Finiteness permits one positive $\epsilon$ preserving all these inequalities. With no W marks at P, take a line of slope $m$ sufficiently early.
* For $L<H$ choose a common slope between the bounds. Otherwise take $m$ up to $H$ and $M$ down to $L$. This proves sharpness. Exchanging the readers keeps the conclusion. Either counter alone can be made regular.

This theorem applies only to the two chains and their reported comparisons. A real instrument, additional readers or a lower bound on travel time could restrict the labellings further.

## Remove pauses between grants

On the [75 single grants](../README.md), none of the 45 W and partner books permit constant lengths across the entire series. With donor B plus direct A and C, W and A give $W_{56}<A_{13}<A_{15}<W_{57}<W_{86}<A_{16}$, forcing a product greater than 58. These intervals include the apparatus waits. Restrict each nesting to the interior of a single grant. Across the 45 records only six retain a product bound above one (three at two, three at four). Two more exclude equality at one. This restriction compares the extrema of all retained intervals within the series.

For a separate test, consider each of the 8,415 recorded W batches **by itself**. Drop the earlier credits at each home. Marks no newer than the opening become zero. Propagating the remaining marks along the recorded tickets gives exactly these relative reports because taking a maximum commutes with subtracting the opening and clipping at zero.

* Of 8,415 intervals, **208** exclude two constant tick lengths. In 65 the product bound exceeds one. These counts describe the selected intervals without sampling weights.
* The strongest case occurs on blank. Grant two units singly, then 25 together. The [native repeat](within.py) gives $C_2<W_7<W_{14}<C_3$ and $W_{22}<C_6<C_8<W_{23}$. All those receipts occur during the 25-unit batch. Hence $D_W D_C>14$, with infimum 14. The other 14 preparations allow constant lengths on that same batch, separately for each preparation.

The latter example was selected from the interval records before repeating it. It establishes how uneven the delivery counts must look on a shared ordering scale. It leaves open how actual clocks run and what sets their rates.

## Replay

Run `python -IBS next_reading.py` here after [the interval checks](README.md#what-was-run). With native dependencies run `python -IB extend.py` and `python -IB within.py`. Both use collar 10 and collar 14 with reversed traversal during the W grants at 14. Identical grant prefixes share a cleared preparation. Each continuation has its own live reports. The closing markers use separate copies. SHA-256 values refer to uncompressed JSON.

* [Extensions](next.json.gz) · `eb350f3dab919262b3595471fdfea74e959e13fd9a2fd14fd2aff838aa388875`
* [Two singles and one batch](within.json.gz) · `afc4734c53fb90f53acf4e6f8b77e6238891ddc0bed8f44f5bf3194a535063c1`
