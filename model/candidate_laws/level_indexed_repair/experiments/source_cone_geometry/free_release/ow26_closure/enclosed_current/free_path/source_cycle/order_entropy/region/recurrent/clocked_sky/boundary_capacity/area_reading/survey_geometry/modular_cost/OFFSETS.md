# One comparison between leaves changes the entropy at fixed work

**2a and 2b.** At leaf 7, the entire list of signed sweeps at its first outlet, including the receipt counts on that leaf's clock, can stay fixed while its path entropy rises. The same intervention fixes the work matrix by buyer and every frequency of unnumbered paths. Even all four individual cyclic books stay fixed up to their own choices of origin. The missing comparison is whether **the two leaves both spent their own grant first or both used a receipt first**. A second test changes even the entropy pooled across all 51 numbered paths at fixed mean sweep.

This tests replacing the three tables in [the path entropy law](PATHS.md) by local budgets. It retains work by buyer. It changes the association of a numbered outlet with its buyer and with its issuing homes. The three-table result is unaffected.

[Exact replay](offsets.py) · [Six native banks at fixed outlet sweeps](offsets.json.gz) · [Nine native banks for pooled entropy](pooled.json.gz)

[A six-bin change](LONG_PATHS.md) fixes even every one- and two-issue path frequency. [Together the changes](FORWARD.md) show why two shared counts are needed for the pooled entropy slope.

## The experiment

Use the same cleared Level 2 grants, reversed priority and seed 2026. After the common warm-up start each block at next doors 0000 in order $0,7,33,65$. Give one grant at 33 to reach 0010. Use one of the following three-grant orders there. Let $P=(33,0,7)$ and $Q=(0,33,0,7)$ denote **issuing homes** on a single path.

| Bits $ab$ | Three buyers $W_{ab}$ | Path from the intermediate 33 to 7 | Outlet at 7 |
|---|---|---|---|
| 00 | 0,33,7 | $P$ | first |
| 01 | 7,0,33 | $P$ | second |
| 10 | 33,0,7 | $Q$ | first |
| 11 | 7,33,0 | $Q$ | second |

Every order ends at 2200. Observer 0 always issues to 33, receives from 33 and issues to 7. Observer 33 pays the second collector outlet and then 0. Its one receipt arrives before the first of these issues if $a=0$, before the second if $a=1$. Observer 7 pays both collector outlets in order. Its one receipt likewise precedes the first or the second according to $b$. Observer 65 is silent. Both $P$ and $Q$ give exactly one positive turn, each other path zero.

Give grants $0,0,65$ to return to 0010 and run $W_{1-a,1-b}$. Use a common suffix of 206 grants returning to 0000. The reader constructs this suffix by completing the prefix for $ab=00$ to an Euler tour of the 216 recurrent opening and buyer pairs. It checks every pair occurs once. This defines four closed 216-grant words $B_{ab}$.

In either diagonal word $B_{00}, B_{11}$ the opening and buyer census is balanced. The first and second appearances of 0010 simply exchange their three-grant orders. In either off-diagonal word $B_{01}, B_{10}$ the unnumbered paths still have their balanced counts. All that changes is which numbered outlet at 7 received $P$ and which received $Q$.

## What the budgets miss

In each block every home has 54 grants. Observer 0 has 162 issues and 108 receipts. Each leaf has 108 issues and 54 receipts. At each home even the counts of each issue door by funding or by immediately preceding sender agree. Also the full matrix of issues by buyer agrees because all unnumbered path counts agree. Hence the work distances and volume agree. Changing $a$ alone keeps the ordered terminal outlets and turns of **every** purchase, and the entire book of 7, fixed.

Two controls distinguish local readings from their comparisons.

* **One cyclic history.** Use the four blocks $11,00,00,00$ and compare with $01,10,00,00$. The entire science book at 33 is cyclically shifted by 108 issues or 54 receipts. Every other book agrees entry by entry. Every budget invariant under the individual choice of cyclic origins agrees, including all local word counts of any length. Repeating the construction with one 11 and $h-1$ copies of 00 moves the nonzero $a$ by one block, giving a disagreement fraction $2/h$ for any $h\ge2$.
* **Fixed origins on repeated copies.** Choose $b$ fairly and set $a=b$ with probability $1-d$, $a=1-b$ otherwise. Use the same known start on every copy and pool marks before computing entropy. The entire signed and local funding record of 33 depends only on $a$, that of 7 only on $b$, the others on neither. For all $d$, every coalition missing at least one of 33 and 7 therefore sees the same distribution of complete books. This holds even with fixed starting ordinals. Disclosing the buyer schedule, a common timing channel or correlated reports from both leaves changes the comparison.

Both leaves together read $d$. In each block 33 checks whether its second issue was funded directly and 7 checks whether its first issue was funded directly. Those bits are $a,b$. Count disagreements. The block start and matched block index are supplied. On this preparation the leaves advance by equal counts per block and need no further grant boundaries. No one leaf alone can give this forecast in the repeated-copy test.

## The finite price

Let $d$ be the fraction of off-diagonal blocks, or its probability under the repeated-copy protocol. On the first and second lists of 7 the expected counts per block for $(P,Q)$ are respectively
$$
 (3-d,2+d),\qquad (3+d,2-d).
$$
Both lists have 36 marks. All other bins stay fixed. For reference law $q$ at $d=0$ and new list law $p$ the entropy differences therefore satisfy
$$
 \Delta H_{\rm first}+D(p\Vert q)=\frac d{36}\ln(3/2),
 \qquad
 \Delta H_{\rm second}+D(p\Vert q)=-\frac d{36}\ln(3/2),
$$
with the relative entropy evaluated on the corresponding list. This follows by pairing the changed probabilities with $-\ln q$. For $d=1/2$ the first pair of counts over four blocks moves from $(12,8)$ to $(10,10)$, strictly raising entropy. The second moves to $(14,6)$. No coefficient on mean signed sweep can remove these terms. Each list keeps even its full sweep distribution fixed. Pooling outlets discards the contrast.


## The entropy of all 51 paths can also rise

Keep the work table by buyer **and** the buyer counts by numbered outlet. Only the work table by numbered outlet will change among the three tables of [the path law](PATHS.md). Count all 216 paths per block in one distribution while retaining the door number as part of each outcome. The mean signed sweep on this same list stays fixed. No conditioning on a particular outlet is needed.

At 0000 start with grants $0,0,65,33$ to reach 0122. Use the following orders at that opening. Each ends at 0010. Then give $0,0,65$ and use the complementary pair of bits back at 0122. As before, complete the diagonal 00 prefix to a balanced Euler tour and keep the same suffix in all four words.

| Bits $ab$ | Three buyers | Issuing homes on the path starting at 0 | Terminal outlet | Signed turns | Balanced count |
|---|---|---|---|---:|---:|
| 00 | 7,0,33 | 0,33,0,7,0,65 | second at 65 | 2 | 1 |
| 01 | 0,7,33 | 0,33,0,7 | second at 7 | 1 | 2 |
| 10 | 7,33,0 | 0,7,0,65 | second at 65 | 1 | 2 |
| 11 | 33,0,7 | 0,7 | second at 7 | 0 | 6 |

In the first triple $a=1$ means the first issue at 33 is funded directly and $b=1$ means the first issue at 7 follows a receipt. This comparison reverses the previous convention for $b$. Both readers can identify those issues by local ordinal after the fixed prefix. Now $a$ controls 0 and 33, $b$ controls 7, and 65 sees neither. The complementary triple ensures that all paths **except** those listed have unchanged counts over each block.

As before let $d$ count the fraction of blocks with differing bits. The two four-issue paths each gain $d$ per block. The six- and two-issue paths each lose $d$. The two gained paths together use exactly as many issues at each home as the two lost paths together. The total turn change is $d(1+1-2-0)=0$. The individual outlet means now move in opposite directions. The same calculation on the pooled entropy gives
$$
 \Delta H_{51}+D(p\Vert q)
 =\frac d{216}\ln\frac{1\cdot6}{2\cdot2}
 =\frac d{216}\ln(3/2).
$$
Here $q$ is the balanced distribution on all numbered paths. The exact derivative for $0\le d<1$ is
$$
 H'_{51}(d)
 =\frac1{216}\ln\frac{(1-d)(6-d)}{(2+d)^2}.
$$
It is positive at balance and first vanishes at $d=2/11$, the strict maximum in this family.

For a direct comparison over $h$ blocks place 11 once, followed by $h-1$ copies of 00. Then change the first two blocks to 10,01, leaving the rest at 00. Only 7's cyclic book shifts, by one block. We tested $h=4$ and $h=11$. At 11 the step reaches the predicted maximum. The gained and lost pairs of counts change from $(22,22,11,66)$ to $(24,24,9,64)$, with $24^2=9\cdot64$. The repeated-copy test with uniform individual bits also works here. Any coalition missing 7 or missing both 0 and 33 sees a distribution independent of $d$.

## Both signs with the same individual book laws

Balance need not be the endpoint of the experimental variations. In the pooled test use **two** complementary pairs of triples before a common suffix. Return by $0,0,65$ between the pairs as well. Complete the prefix for pairs 00 and 01 to a tour visiting every opening and buyer three times. Each resulting word has 648 science grants.

For each pair select $a$ fairly and independently. At balance take $b=a$ in the first pair, $b=1-a$ in the second. Complementing either pair's two bits just reverses the order of its triples. The balanced transition counts therefore hold for each of the four choices of the two private bits. For the positive control take $b=1-a$ in both pairs. For the negative control take $b=a$ in both. In each case give the four branches equal weight. Both the vector of $a$ bits and the vector of $b$ bits remain uniform. The complete book distribution seen by 7 alone or jointly by 0,33,65 stays fixed. The sale and receipt counts agree branch by branch.

In the ninth pooled bank all twelve branches run consecutively, each closing naturally at 0000. Mix the balanced preparation with fraction $|t|$ of the corresponding signed control, $-1\le t\le1$. Pool the observations, with equal exposure per branch. The two increased counts are now $6+t$ each and the other two are $3-t$ and $18-t$. Work by buyer, buyer by outlet, and the mean signed sweep are unchanged. The entropy derivative at zero is $\ln(3/2)/648$ per unit of $t$. Thus the obstruction holds on a two-sided family with fixed individual book laws as well as on cyclic words.

## Scope and replay

The elementary comparison uses three grants. With a common opening and a fixed multiset of at most two grants there are at most two orders. If a local book differs, its distribution fixes the mixing probability of those orders. If no book differs, [matching tickets](PASSIVE.md) gives the same path counts. Thus three grants are minimal for hiding a change of the expected path counts from **every** single-book law under these restrictions.

Run `python3 -IBS offsets.py` here. The two archives have 15 uninterrupted native banks. Each test starts after the common warm-up and includes two traversals of its whole schedule. The reader recovers the paths by signed tickets before checking the supplied order, local funding positions and laboratory cuts. Run `python3 -IB offsets.py --acquire` in the reference environment to repeat every bank.

These controls test budgets based on individual books, the complete work matrix, and signed sweeps in the declared work geometry. Both controls change at least one of the three tables. Absolute cross-leaf phase information, a constraint on work by numbered outlet, a different area reading or another choice of entropy could change the prediction. No elapsed time or gravitational response follows from these comparisons alone.
