# One bit from the relay forces the worst rate for every star with at least four wings

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** For every $n\ge4$ the sharp universal success guarantee for **shared-local complete tables with independent unfiltered outer readings** is $2^{-n}$. Even if the independent classical simulator can choose all its source priors after seeing the target table, no larger rate always works. The relay need only report **yes** or **no** before erasure. Every wing is unbiased.

This resolves the unrestricted shared-local guarantee in this range. The example itself cannot be prepared by independent quantum sources. It leaves their guarantee open. The [one-third theorem](THIRD.md) covers two wings. A three-wing example below has exact threshold $4/27$.

[Trial conventions and general guarantee](POSITIVE.md) · [Quantum comparison](COMMON_COMMAND.md) · [Exact replay](four_masks.py)

## What the laboratories compare

Fix an identifier before any selection. Each wing i chooses an independent setting bit $x_i$ and records an answer bit, equivalent to a sign. Settings are independent of the sources. The relay has no setting. Its pre-erasure report says whether its word belongs to a fixed set. Independently retain the report with probability $\eta$, replacing it by a separate failure label otherwise. Every attempt counts, including the individual answers at failures. A competing independent classical relay may use all n source variables and private coins to select reports and failures. Each wing has access only to its own source variable, setting and private coins.

The [fixed-prior construction](POSITIVE.md) proves the lower bound even with missing outcomes. In brief, take a shared-randomness explanation and sample all local coins in advance, giving answer lists, one answer for each of two settings. For each local list s write $U_i(s)$ for the smaller probability of its two prescribed readings. The mass of a tuple of lists cannot exceed $\prod_i U_i(s_i)$ because all the minimizing settings can be used together and the unfiltered answers are independent. At each wing reserve $U_i(s)/2$ on every list. At each setting that consumes at most the marginal for each answer, since only two lists give that answer. Couple the remaining marginals in any way. The resulting independent priors dominate the original tuple masses times $2^{-n}$. Given a tuple, assign each report its original joint mass with the tuple times $2^{-n}$ divided by the available product mass. Ignore zero denominators, which have zero demand. The remainder goes to failure. Subtracting successes from the product outer law gives every required failure cell. Further independent erasure gives every lower rate.

## A shared table of permutations

Choose a uniform n-bit word a by shared randomness. The relay reports yes for words **2, 5, 9, 14** (all extra bits zero), and no otherwise. Each wing has a deterministic list. Its answer at setting zero is $a_i$ and at setting one it is $a_i\oplus f_i(a)$. Here $\oplus$ is addition modulo two. The word $f(a)$ specifies which wings change their answer between settings. Label bits from the least significant end, starting at zero.

Use this table on the low four bits.

| a modulo 16 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| f modulo 16 | 0 | 10 | 0 | 2 | 11 | 9 | 3 | 9 | 2 | 14 | 7 | 3 | 10 | 14 | 7 | 11 |

Set every extra bit of f equal to its bit zero. For any setting word x the answer word is $a\oplus(x\land f(a))$, with bitwise AND. The low-four-bit map is a permutation for all 16 settings. The entire finite check is

```python
for x in range(16):
    assert len({a ^ (x & f[a]) for a in range(16)}) == 16
```

where f is the second row. Once the low bits of a are recovered, each extra answer is its own extra input bit with a known flip. Thus every setting gives a permutation for every n in the construction. The visible answers ignoring the relay are independent fair bits.

## Why the relay cannot keep more

Include local coins in each source list in an independent classical explanation. Fair readings at both settings force the probabilities of the two constant lists to be $r_i/2$ each and of the two changing lists to be $(1-r_i)/2$ each, for some $0\le r_i\le1$. With all settings zero and a retained yes, the recorded answer word a must be one of the four selected words. Each has joint mass $\eta/2^n$ with yes.

Change just setting i. All other answers of the simulated tuple stay fixed. The four selected words differ in at least two positions pairwise. Thus deleting bit i still distinguishes them. The target assigns zero to a yes with these other answers and the wrong new bit at i. Since the simulated relay has no setting, the same tuples contribute to yes at both settings. They must all give the prescribed new answer at i. Repeating for every i forces the entire tuple of lists. Its product probability must therefore cover $\eta/2^n$ for each selected word. Thus

```math
\eta\le\prod_i q_i(f_i(a)),\qquad q_i(0)=r_i,\quad q_i(1)=1-r_i .
```

Use the four selected words. The four masks have low words **0, 9, 14, 7**. In every bit position exactly two masks are zero and two are one, including the copied positions. Multiplication gives

```math
\eta^4\le\prod_i r_i^2(1-r_i)^2\le 16^{-n}.
```

This proves the threshold. At equality choose every list uniformly and retain exactly the tuples prescribed by the table. The first answers determine a, so the relay can apply the yes or no rule. Each successful word has probability $4^{-n}$ and the remaining answers give the required failures by subtraction.

## Why the example excludes independent quantum preparation

Even an independent quantum simulator allowed to select failures obeys the same threshold. Ignore the relay. Independence gives a product of local density operators $\rho_i$. Let S be the positive operator for retained yes on the wings, normalized to have trace equal to the probability of that report. Summing all reports gives the product, so

```math
0\le S\le\bigotimes_i \rho_i.
```

Fix wing i. With every other setting zero, each possible string of other answers at yes identifies one selected word by deletion. Conditioning S on those remote answers gives a local positive operator. Its support lies in the intersection of the two unit eigenspaces of the effects for the prescribed local answers, since either answer is certain when its setting is used. Sum over the remote answers. Thus the local marginal of S is supported on a sum of such joint eigenspaces. Distinct local lists have orthogonal spaces, since at one setting they give opposite answers. Use just one projector per distinct list, even if the same list occurs on several words.

The joint S is supported on the product of the resulting local sums, since its probability of any local complement is zero. Measuring these list projectors on S gives a distribution of list tuples of total mass equal to the yes probability. Reading the corresponding list entries reproduces every yes cell because the answer effects act as zero or one on each space. The same deletion argument forces mass $\eta/2^n$ on each prescribed tuple. By the operator inequality each such mass is bounded by the product of the corresponding local projector probabilities under $\rho_i$.

At each wing complete these probabilities to a list prior. The effects preserve each list space and its orthogonal complement. On the remaining space couple the two single-setting answer distributions in any way, weighted by the probability of that space. This only increases list capacities and preserves both measured marginals. Thus all the product bounds above apply. Classical attainment also gives quantum attainment using independent classical registers. In particular the pre-erasure table at $\eta=1$ is impossible with independent quantum sources. It cannot serve as a counterexample within the class of targets prepared by such sources. This argument also applies to the following three-wing example.

## Three wings

For three bits instead take f in word order 0 through 7 to be

```text
0  4  1  1  2  4  2  0
```

The same permutation check gives independent fair bits. Report yes for words **1, 2, 4**, giving masks **4, 1, 2** respectively. Deleting any one bit still distinguishes the three selected words. Multiply their three product bounds. This gives

```math
\eta^3\le\prod_{i=0}^2 r_i^2(1-r_i)\le (4/27)^3 .
```

At $r_i=2/3$ all three mask types have product $4/27$ and the zero mask has product $8/27$. The relay keeps every prescribed tuple of a nonzero mask and half the prescribed tuples of a zero mask by private coin. It reports the membership bit on success. As above, subtraction verifies failures.

Run `python3 -IBS four_masks.py` for the permutations, product capacities and failure cells at three through six wings. The extra-bit argument covers all larger n. A [biased wing](BIASED_MASKS.md) gives a stronger obstruction for arbitrary three-wing tables.
