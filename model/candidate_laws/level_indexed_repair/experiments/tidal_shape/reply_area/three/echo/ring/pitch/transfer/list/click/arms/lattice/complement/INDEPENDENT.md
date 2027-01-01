# One reflection test without a round marker

**2a · Bounded Level 202, seed 1486.** Observers 19 and 40 compare four successive pairs of return periods. Under the [independent menu](README.md) a single comparison rules out a positive reversible transfer on this half-round spacing. It works even when neither observer can [locate a round boundary](OFFSET.md).

[Measured periods](books.json.gz) · [Finite closure](closure.py) · [Exact check](independent.py)

## What to measure

Every 64 turns each sponsor reads its period in a twenty-turn window. Match windows by number. Let $Z$ be one when the periods differ and zero otherwise. For four readings $a,b,c,d$ of $Z$, average $(b-a)(c-d)$. The second difference is read backwards because it reflects the first about the middle gap.

Use uniform opening labels and an independent uniform worker at each operation. Alternate funding that worker and funding everyone except that worker. Start at either operation with equal probability, independently of the label. The [sweep](GAP.md) used a fixed sequence. Here the measured period table and its finite closure predict the frequencies for fresh choices.

For **each** starting direction the $80\cdot6^3$ equally weighted paths give 1,488 positive products, 1,770 negative and 14,022 zero. The mean is $-47/2880$. Even changing the mix of directions preserves this result. The contradiction concerns these exact frequencies. A single outcome cannot decide it. Independent draws with the measured one-window frequencies have a positive rank-one transfer and give every finite period word positive probability.

## Why no other scalar reading works

Keep the [period codes](OFFSET.md) 0 through 3. Let $f$ be any fixed real function of the pair and use $a,b,c,d$ for those four successive codes. Write $R$ for the mean of $(f(b)-f(a))(f(c)-f(d))$. Expanding as in the [measured comparison](GAP.md) gives

$$
2(80\cdot6^3)R=-\sum_{i<j}w_{ij}(f(i)-f(j))^2.
$$

For 01, 02, 03, 12, 13, 23 respectively, the weights are **116, 116, 928, 1076, 166, 166** under either alignment. Thus $R<0$ for every nonconstant $f$. Gap reflection positivity requires $R\ge0$. In particular a stationary model with $C(k)=\langle v,T^kv\rangle$ for this reading and positive self-adjoint $T$ would give $R=C(1)-2C(2)+C(3)=\langle (I-T)v,T(I-T)v\rangle\ge0$.

## How short can the test be?

At uniform starting parity the hidden label and next direction form a stationary reversible walk. Every transition has the reverse probability because the two sets of shifts are opposites. So every site reflection test passes by conditioning on the middle hidden state. The observed two-window matrix is positive definite, with leading principal minors of its multiple by 960 equal to 36, 2159, 124320 and 10358784. Four windows therefore give the shortest failing reflection test.

* **For $Z$ alone, even the full three-window distribution admits a positive reversible fit.** Choose one of four stationary chains with weights 15, 16, 65 and 224 out of 320. The first two are constant zero and constant one. The third switches from zero with probability $8/15$ and from one with probability $1/3$. The fourth tosses a fair coin each step. Their mixture reproduces all eight triple probabilities.
* **For the stronger assumption of instantaneous readings under a positive contraction**, 19 alone has a three-window test. Its probability of a period change over one step is $47/120$, greater than $259/720$ over two. For an indicator these probabilities are $2(C(0)-C(k))$. A positive contraction requires $C(1)-C(2)=\langle v,T(I-T)v\rangle\ge0$.

The positive transfer on **complete** rounds survives. The interpretation of a sampled window, its physical duration and the source of the laboratory weights remain separate assumptions.

Run `python3 -IBS independent.py` here.
