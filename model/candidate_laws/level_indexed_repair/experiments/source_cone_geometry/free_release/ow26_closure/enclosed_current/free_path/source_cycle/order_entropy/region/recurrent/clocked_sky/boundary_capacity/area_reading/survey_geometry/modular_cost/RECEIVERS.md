# How much of the hub's record can the leaves recover?

**2a and 2b · OPH-15 and OW-26.** The three leaves together reconstruct observer 0's entire signed book in the [three-grant endpoint experiment](PULSE.md). Each of the 276 possible tuples of books has its own triple of leaf books. Even the carried labels in the missing book are predicted. This gives a comparison between a region and its exterior where the exterior can independently check the entropy of the full records.

With the grant at 0 allowed anywhere in the order, the leaves can need an extra report. Its exact size depends on the number $n$ of source grants. Five symbols always suffice. **From 18 grants on, exactly three are needed.** This counts the size of a single message alphabet sufficient on every allowed trial with known $n$. No communication cost or delivery channel is assumed in this statement about inference.

[Exact comparison](receivers.py) · [Original recordings for 1 to 4 grants](pulse.json.gz) · [Additional recordings for 5, 15 and 18 grants](receivers.json.gz)

## What is visible without the hub?

Use the [same fresh preparations](PULSE.md#what-33-will-hear) on the reversed Level 2 four homes, seed 2026. Choose one source leaf $C$ with the only native label. Give $C$ exactly $n$ grants and 0 exactly one. Clear one before admitting another. Each leaf sees its signed issues, incoming payments, order, receipt dates and carried payloads. The three leaves can identify $C$ and count $n$ from directly funded issues. They are not told the opening or the placement of 0's grant.

At $n=3$ and 0 first or last, each pair of leaves distinguishes only 159 records. With all three leaves, stripping the labels leaves 237. Keeping them gives 276, exactly the number of full records. At all four positions there are 432 full records but 399 triples of leaf books, of which 27 admit two different books at 0 and three admit three. Even the forward count at 0 differs on each of these 30 ambiguous triples.

At the fair endpoint reference the reader also checks the slope of the entropy for each of the 15 nonempty groups of homes under [the switch in source timing](PULSE.md#which-entropy-does-that-reading-predict). Compare the count of each group's record before and after a selected switch among the 324 equally weighted labelled trials. Every group including 0, and the group of all three leaves, replaces a record by another with equal reference count. Its slope vanishes. One leaf alone has four changes from count 12 to 32 and four from 12 to 52, with no other changes. Two leaves together have ten from 2 to 2 and two each from 2 to 3, 4 and 5. Thus the one-leaf and two-leaf entropies decrease when the probability that 0 goes last increases at balance. These marginal entropies cannot be summed to obtain the joint entropy. No source name is appended to these local books.

## One report for arbitrary placement

Let $A,B$ follow $C$ in 0's door cycle. A directly funded issue is one without an immediately preceding receipt. Observer 0 can pick its own such issue, count the receipts before it and read its door. It can also see from the book whether that issue came strictly after the last payment to $C$. When $n\ge3$, 0 learns $C$ as the sender of its first labelled receipt.

| Source grants $n$ | Minimum alphabet | What 0 reports |
|---|---:|---|
| 1–2 | 2 | Parity of its receipt clock at its own grant |
| 3–4 | 3 | Door of the directly funded issue |
| 5–11 | 4 | That door, splitting $A$ according to whether the last payment to $C$ had already occurred |
| 12 | 3 | Door alone |
| 13–17 | 5 | Door, splitting both $A$ and $B$ by that same comparison |
| 18 and above | 3 | Door alone |

An extra symbol for $A$ means that 0 paid $A$ on its own grant after the last payment to $C$. Use the ordinary door symbol otherwise, and apply the same convention to $B$ when it has an extra symbol. If no payment to $C$ occurred the test checks whether any payment to $C$ remains from the grant onward.

For $1\le n\le17$ the proof is finite. Enumerate each of three sources, 54 openings and $n+1$ grant positions. Form the four books by concatenating the cleared paths, carrying the initial source bit by union on every receipt. Group by the three leaf books. For every group the indicated report takes distinct values on all different possible books of 0. At each $n$ the largest group has exactly the displayed number of different hub books. It therefore requires at least that many different messages from 0, even with an arbitrary encoder. The reader checks the same finite test at 18 and compares the generated books byte for byte with the native records at 1, 2, 3, 4, 5, 15 and 18.

## Three symbols are necessary and sufficient for every $n\ge18$

Observer 0 reports which door it used on its directly funded issue. This suffices for the three leaves to recover the entire book at 0. The sender need know neither $n$ nor $C$. The leaves can even drop their labels for the reconstruction. They use their signed issues, receipt positions and the known door cycles. The inference depends on **clearing one grant before admitting another**.

### If the first door is known

The leaves count $m$ receipts from 0 altogether, so 0 made $m$ issues. Guess its first door. This fixes its entire list of recipients. Match the $r$th payment to each leaf with that leaf's $r$th receipt. If the leaf immediately paid back to 0, the very next issue of 0 must spend that receipt. Call this next issue forced. A return on the final payment is impossible.

All other issues, including the first, are free in the following limited sense. Each spends a receipt from a directly funded issue of $C$, except for the **one** issue spending 0's own grant. Let $j$ be its unknown issue number. Write $t_r$ for the issue sending the $r$th payment to $C$, $F(t)$ for the number of free issues through $t$, and $D_r$ for the number of directly funded payments from $C$ to 0 before that receipt in $C$'s book. Then
$$
 H_r=F(t_r)-D_r=\mathbf1\{j\le t_r\}.
$$
Every such payment counted by $D_r$ has already caused an issue at 0, possibly issue $t_r$ itself. Conversely each free issue through $t_r$ except the issue funded at 0 uses just such a payment.

Thus $j$ lies in a single gap, after the last $t_r$ with $H_r=0$ and through the first with $H_r=1$. Include the initial and final gaps at the ends. Each gap contains at most three consecutive issues, since 0 pays $C$ every third issue. Even with no such payment $m\le2$. The funded door identifies $j$ uniquely in the gap. Now every receipt and issue at 0 is known in order. If 0 never receives from $C$, its book is unlabelled. Otherwise the first receipt from $C$ brings the label. Earlier receipts and issues are unlabelled. All later receipts and issues carry the label since any other leaf returns only on receiving a payment from 0.

### The leaves can infer the first door

If $3\nmid m$, the three receipt counts fix the first door by cyclic order. Otherwise write $m=3k$. Index candidate first doors $C,B,A$ by $d=0,1,2$ respectively. Then $t_r=3r-2+d$. Let $\alpha_r,\beta_r$ indicate immediate returns to 0 on the $r$th receipts of $A,B$. Each sequence has exactly one return per three consecutive entries.

Compare the computed $H_r$ across candidates. The count $D_r$ never changes. Forced issues through $t_r$ count returns on payments strictly before $t_r$. Changing the first door from $C$ to $B$ adds one issue through $t_r$ and includes one additional earlier payment, the $r$th to $B$. Changing from $B$ to $A$ similarly adds the $r$th to $A$. Hence
$$
 H_r^{(1)}-H_r^{(0)}=1-\beta_r,\qquad
 H_r^{(2)}-H_r^{(1)}=1-\alpha_r .
$$
For any two viable candidates in increasing $d$, the difference is nonnegative and its ones must form a single interval, since each candidate gives a nondecreasing binary sequence.

For $k\ge4$ the extreme candidates cannot coexist. In the first three receipts there is an index where neither leaf returns, giving difference two. Adjacent candidates cannot coexist either. The smaller $d$ ends its payments at the leaf in the difference formula, so that leaf cannot return on its last receipt. The difference ends in one. Among the **last four** entries the first and last equal one and an interior entry is zero. This contradicts the interval condition.

For $k\le3$ count the receipts of 0 itself. There are $3k-1$ of them. Leaf $C$ issues $n+k$ times, paying 0 at least $\lfloor(n+k)/3\rfloor$ times. This gives $n\le7$ for $k=1$ and $n\le15$ for $k=2$. For $k=3$ each other leaf also pays 0 once, so $\lfloor(n+3)/3\rfloor\le6$, giving $n\le17$. Thus the first door is unique whenever $n\ge18$.

### Why a bit cannot suffice

Take the recurrent opening where 0 next pays $C$, $C$ pays 0, $A$ pays its first collector outlet and $B$ pays its second. The previous doors lead to collection. Put 0's grant after two, three or six of the first six $C$ grants. The first $C$ grant goes through 0 back to $C$, labelling 0. Its third and sixth grants also reach 0. Those two payments and 0's grant fund its next three issues to $A,B,C$ in that order. Each leaf collects on receiving that payment. In all three cases $C$ receives the second payment from 0 just after issuing on its sixth grant. The leaf books agree, including every label. Observer 0 spent its own grant through three different doors. All next doors and labels now agree, so appending any number of grants to $C$ preserves this ambiguity. This lower bound already holds for every $n\ge6$.

Run `python3 -IBS receivers.py` here. To repeat the additional 6,642 acquisitions use `python3 -IB receivers.py --acquire`. The [pulse reader](pulse.py) repeats the other 2,268. All report bounds concern the given initial labels, dose, one hub grant and cleared payments. They establish which histories the observers can reconstruct under these conditions. An area per symbol or a time per issue would require another calibration.
