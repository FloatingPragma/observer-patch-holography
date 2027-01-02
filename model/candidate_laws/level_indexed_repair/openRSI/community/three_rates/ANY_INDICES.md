# Three copies with arbitrarily many indices

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact mixtures](any_indices.py)**

All permitted three-copy tests in the [perfect-word experiment](COMPRESSED.md) are Bell-local through **$16/35$ for any finite number of indices**. With three indices this improves to **$25/54$**. With two indices [the stronger bound](CORNERS.md) applies. These results concern the supplied experiment, with no claim of a microscopic realization or a threshold valid for unrestricted copy budgets.

The key is that Bob can only ask a few different questions over the possible sign paths. He need only align the demands on certain sets of these questions, however many entries the original words contain.

## Events in the shared masks

Use [scalar compression](COMPRESSED.md#removing-the-indices-from-the-finite-check) and the [four distributions](CORNERS.md#four-distributions-suffice). Fix Bob's deterministic policy after preparation. For each success set, look at the possible physical replies on the way to each sign query. On any set of $d$ distinct indices queried on the same word $y$ at copy $h$, the probability of a constant demand $D_{hi}y_i$ is $2^{1-d}$. We can select these indices using **all possible physical signs** before fixing any sign masks $V$. For any fixed $V$, replaying all compressed signs visits exactly those paths.

We prove two lower bounds, all probabilities over the independent masks $D$.

1. The [half-success distribution](CORNERS.md) $H$ is available on a set of probability at least $1/8$, or $1/4$ for three indices.
2. All three special distributions $G_0,G_1,G_2$ are available on a set of probability at least $7/16$, including the set for $H$.

For either claim, whenever [insertion](COMPRESSED.md#which-lists-need-certificates) works, all four distributions $H,G_0,G_1,G_2$ are available. On proper active subsets one just uses the one- or two-copy rule.

Write $h$ for the first sign caller on three successes. Its demand on that success set is constant. If $h$ is also the first sign caller in either of its two-success sets, we can insert $h$ with probability at least $1/2$. Here are the details.

* On the pair where $h$ is first, its demand is constant. On the other pair, say $hi$, if the word at $h$ is submitted before the sign at $i$, this word is fixed on the pair. At most two indices can be asked at $h$, one per possible preceding sign. Align them, with probability at least $1/2$.
* If instead the sign at $i$ precedes the word at $h$ on $hi$, then the demand at $i$ is identical on $hi$ and on $i$ alone. Changing the prescribed flag at $h$ cannot affect an earlier question.

To verify insertion, freeze the scalar table at $h$. In the reduced two-success set, inclusion of $h$ is fixed because its three-success demand is constant, and the reduced tree follows by feeding this fixed outcome into the original tree. In either reduced singleton, inclusion is fixed if the corresponding pair demand at $h$ is constant. The only other case has identical demand at $i$ with or without $h$. Both singletons are therefore valid. This proves both probability bounds in this case.

Otherwise $h$ is last on both pairs containing it. In particular **all three words precede the first sign on three successes**. Indeed, if a word were still pending when $h$ was called, a success set of size two retaining $h$ and omitting a pending copy would give the same first sign caller. All three words are thus fixed on three successes.

Let $i,j$ be the remaining callers, choosing $j$ first on the pair $ij$. Then $j$ is first on both its pairs. Align its demand on three successes. There are at most four distinct indices there, one for each history of the other two signs. This gives probability at least $1/8$, or $1/4$ at three indices. Now $j$ has a constant demand on each success set containing it. The constants may differ across sets. Insertion of $j$ therefore works, giving the event for $H$.

For the second bound, align **either** $i$ or $j$ on three successes. Together with $h$ this gives two constant demands, so all three special distributions work. The two alignment events are independent and include the preceding event in their union. On each of the two branches of the first sign, one remaining caller has one possible question and the other has at most two. The total numbers of distinct indices are bounded by $(2,4)$, $(4,2)$ or $(3,3)$. The smallest lower bound on the union is therefore $1-(1-1/4)^2=7/16$.

No alignment here requires a copy to satisfy two possibly conflicting words on different flag branches.

[Two more deletion events](DELETION.md) raise the half-success mass to at least one quarter even with four possible questions. [Direct flag simulation](FLAG_LAWS.md) then raises the uniform guarantee further.

## Exact mixtures

Use $R$ for the product experiment at $22/49$ on every reduced list, as [verified earlier](COMPRESSED.md#exhaustion-and-integer-replay). Write it as the distribution over subsets with independent activation probability $44/49$. The record probabilities agree by the affine dependence on each success rate. Use $B_0,G_0,G_1,G_2$ from [the integer transports](CORNERS.md#what-the-verifier-checks). The following are unconditional weights.

| Rate | $R$ | $B_0$ | $G_0$ | $G_1$ | $G_2$ | $H$ | Divide by |
|---|---:|---:|---:|---:|---:|---:|---:|
| $16/35$ | 117649 | 76650 | 15386 | 72240 | 18200 | 42875 | 343000 |
| $25/54$ | 117649 | 137360 | 723 | 72000 | 11800 | 113177 | 452709 |

Use private coins to assign the displayed mass for $H$ inside the first event. Assign the special masses in the unused part of the second event. This is possible because $H$ has weight at most the first bound and $H,G_0,G_1,G_2$ together weigh at most $7/16$. Use the two universal distributions on the remainder. This selection is independent of $V$. Hence [the argument for physical records](COMPRESSED.md#removing-the-indices-from-the-finite-check) applies unchanged.

The mass per subset of size $a$ in either mixture is $(2p)^a(1-2p)^{3-a}$ at the displayed rate $p$. Thus the flags, signs and conditional Alice readings have the required joint law, including adaptive paths. Local thinning gives every smaller rate. Run `python3 -IBS any_indices.py` here to check both identities with rational arithmetic. The transport certificates are verified separately by [compressed.py](compressed.py) and [corners.py](corners.py).

For $k\ge2$ and every finite budget $N\ge3$, use the new rate as $P$ in the [positive mixture theorem](THREE_LOWER.md#how-far-can-positive-mixtures-go). The resulting bound still tends to the time-ordered rate $2^{-k}$ for each fixed index count $k$.
