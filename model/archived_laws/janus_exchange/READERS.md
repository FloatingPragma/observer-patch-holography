# Which observer can recover the signal?

[Janus Exchange](README.md) · [Plan](PLAN.md) · [Replay](README.md#replay)

Home 0 prepares either the same direction as everyone else or its opposite. What can another observer learn from a **fresh answer** when the detector changes? Keep the settings, addresses and first signs. Hide the earlier second signs, decisions and their copies. Opening both earlier signs would expose the old decisions immediately. All comparisons below take place on settled journals. They do not require a shared clock outside the records.

## 2a · One tilted question

Start along direction 0, ask direction 1 at the next comparison and keep asking 1. Their dot product is $g=1/\sqrt5$. On either common axis, transposing every mutual pair whose first signs differ gives the correct signed directions. For equal answers this transposition has no visible effect. The first signs are fair even conditional on the decisions at that question. The product of these permutations gives a forecast address $J$ from the earlier first signs and proposals alone.

In an ordinary preparation the new signs after the tilt are independent with mean $g$. They remain so under subsequent permutations. A reversed opening changes the mean to $-g$ only at $J$, conditional on those earlier comparisons. This predicts a negative rate of $(1+g)/2$ there and $(1-g)/2$ elsewhere. The address refers to a change in a distribution. It need not be the only home with a negative answer.

Without those earlier comparisons use $p_j=(K^{11})_{0j}$ from the [release kernel](README.md). The change in mean at $j$ is $-2gp_j$. With the comparisons, use the point mass at $J$. For final signs $z$ divide the reversed probability by the ordinary one, first for each possible address and then mix. This gives the full likelihood ratio

$$
L(z)=\sum_j p_j\frac{1-gz_j}{1+gz_j}
=\frac{3-\sqrt5\sum_jp_jz_j}{2}.
$$

Under the ordinary preparation the terms for different sites have zero covariance. Thus $\mathbb E[(L-1)^2]=4g^2\sum_jp_j^2/(1-g^2)=\sum_jp_j^2$. The value falls from one with the earlier comparisons to $(K^{22})_{00}=0.127223$ without them, by symmetry of $K$. [The replay](oblique.py) verifies the two expressions for the latter exactly.

[First tilted releases](oblique.json), 128 per preparation, starting at seeds 14182300 and 14182500. The forecast precedes unsealing all final decisions.

| Negative response | Ordinary | Reversed |
| --- | ---: | ---: |
| At $J$ | 35 / 128 | 95 / 128 |
| At its first neighbour | 42 / 128 | 27 / 128 |
| At $J$ when $J\ne0$ | 23 / 92 | 72 / 101 |
| At the neighbour when $J\ne0$ | 29 / 92 | 19 / 101 |
| Weighted by $p$ without prior comparisons | 0.2733 | 0.3196 |

The main difference is 0.469 against 0.447 predicted. The neighbour difference is −0.117 against zero. The weighted difference is 0.046 against 0.057. For each unselected difference separately a conservative 95% Hoeffding half-width is $\sqrt{\log(40)/128}=0.170$ under independent releases. The first sample alone leaves the weighted comparison unresolved. The movers are a descriptive subset selected by the forecast alone.

## 2b · From a single book to two separate groups

At home $h$, first pages from all authors have arrived by the final question. At intermediate versions the home sees its own proposals and those of its three neighbours. [The single-home reader](readers.py) uses only these first signs and proposals, with the supplied contact map. Give an edge the following probability of transposition.

* With both ends visible it is one for mutual choices with unequal signs and zero otherwise.
* With one visible end it is $1/6$ if that end chose the other and zero otherwise.
* With neither visible it is $1/18$.

Complete the diagonal by subtraction. Apply these conditional matrices to a unit mass at 0 in journal order. The hidden proposals and first signs are independent across versions, and within one version reciprocal pairs are disjoint. Thus the resulting component at $h$ gives the probability of $J=h$ on that home's evidence. The individual probabilities refer to different books and need not sum to one. [Enumeration](test_exchange.py) checks every one-edge mask and the unobserved matrix.

On Level 1, each author has exactly four direct holders of each report, itself and its three neighbours. The twenty addresses in [PANEL](readers.py) intersect every such set once, the sixty remaining addresses three times. The reader verifies that property before use. Twenty is optimal for recovering **all intermediate proposals and first signs from direct copies**. Each book covers at most four authors at that version, and an uncovered author's sign can change at fixed decision by reversing its pole. Earlier reports cannot predict that choice. At version ten this change can even change the forecast. [Two allowed tapes](test_exchange.py) lose exactly that distinction when book 0 is removed from the twenty.

The sixty can take majority votes independently of the twenty. One arbitrary bad copy out of three cannot change a vote when holder identities and record slots are fixed. In the replay each of the sixty in turn flips its entire column of first signs. All 15,360 trials recover every forecast input. The two groups also agree on the final decisions via the last receipts. This is classical repetition after delivery. A wrong original copied faithfully is outside the correction model.

[New releases](readers.json), 128 per preparation from 14183000 and 14183200. The two groups agree in all 256. At the predicted address the negative counts are 36 ordinary and 88 reversed, a difference of 0.406. At the shifted address they are 28 and 31. The same individual half-width 0.170 applies. For home 0 alone the question is whether $J=0$.

| Home 0 forecast | Ordinary runs | Reversed runs | Actual returns in those reversed runs | Negative answers there in those reversed runs |
| --- | ---: | ---: | ---: | ---: |
| Certain return | 25 | 28 | 28 | 22 |
| Certain absence | 69 | 74 | 0 | 20 |
| Undecided | 34 | 26 | 12 | 14 |

The [scores](readers.json) sum squared errors over homes and average over releases. For location compare each probability with the indicator of $J=h$. On the reversed releases, using only the kernel gives 0.850, separate local forecasts 0.413 and pooling zero by construction. The experiment also tests **decisions**. Predict the negative rate $(1-g)/2+gp_h$ and subtract the squared loss of using the ordinary rate everywhere. On the reversed arm the changes are −0.033, −0.110 and −0.168. Applying the same reversal forecast in the ordinary arm costs +0.019, +0.095 and +0.196. Full location knowledge does not remove detector noise.

## 2a · Why a perfect paired simulation can mislead

Fix arbitrary requests in advance. Condition on the requested axes, proposals and just the first signs. For a mutual pair there is an equivalent update.

1. If the axes are collinear and the first signs differ, exchange the signed direction vectors.
2. Otherwise leave them alone.

For opposite vectors this is the retention rule. Equal vectors are unchanged by exchange. Noncollinear vectors never qualify. This proof includes antipodal requests. The [local table](test_readers.py) independently enumerates every sign pair and request pair.

Follow the resulting permutation of addresses from 0. At each new comparison the mean of a sign conditional on the previous sign is that sign times the dot product of the preceding and new request vectors along its path. This holds even after conditioning on the first sign. Future first signs are independent fair draws conditional on the past, so conditioning on their whole list preserves this description. Given that list and the proposals, independent binary channels run along disjoint paths. Starting from fixed openings, the final distribution factors across endpoints.

Only one factor changes under reversal. Its two possible means are $\pm\prod_r(q_{r-1}\cdot q_r)$ along the path. The total variation distance of the two final laws is therefore exactly $5^{-b/2}$ for $b$ changes of unoriented axis. The final first sign gives no extra information and the second is fixed by it and the decision. [Direct summation](test_readers.py) over poles also gives single-step distances one and $1/\sqrt5$ for the full page. Each binary transition multiplies the difference of the two probabilities by that signed dot product.

With independent uniform directions after launch, the next address is selected before its fresh question. There are two collinear choices and ten others. At count $t$ the mean distance is $((1+\sqrt5)/6)^t$, and the mean squared distance is $3^{-t}$. With equally likely preparations the optimal accuracy is $\tfrac12(1+\mathbb E[5^{-b/2}])$, about **50.056%** at eleven. The bound includes all first signs and settings. It excludes earlier second signs, earlier decisions, feedback based on those decisions, and new preparations. Protecting more copies of these same masked records cannot improve this optimum.

Now hold the private draws identical across two runs. This keeps the **second** signs fixed. A second equivalent permutation exchanges mutual pairs precisely when $y_i q_i=y_j q_j$. For opposite answers this equality holds exactly when the first signs differ. Again equal answers make the extra swaps invisible. With the same pole a reversed input flips the next first sign and decision with certainty. Thus a single difference survives at every step of the paired comparison, even under repeated tilts. [All 32 pairs](discrimination.json) from 14184000 show this. The first-sign and second-sign permutations in the ordinary member end at different addresses in 18 pairs. Neither construction identifies an apparatus-independent particle.

The [particle criterion](../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L152-L157) also requires persistence over arbitrarily late tests. These finite books establish transport on a restricted menu and a loss bound on another. They leave coherent propagation, three-dimensional localization, charge, spin, exchange statistics and rest energy open.

## A constraint on alternative repairs

Can a different permutation of the active signs correct this loss? The following bound allows even reversible logic on *all* $N$ signs. It concerns a fixed observer interface.

* At each step the active memory is one sign per home on a known axis. Between questions a bijection may rearrange all $2^N$ sign patterns. It can depend on the previously exposed proposals, requests and first signs. In particular it may use first signs at the current exchange before choosing the next input.
* Each next request is fresh and uniform. The input axes and the bijection are fixed before it arrives. The next probes are independent across homes. Given the public history the new first signs are independent fair signs even given the new decisions.
* The final reader receives this public history and the complete final answers. It has no additional memory channel from earlier decisions. Exposing those decisions or using them to choose the next public settings can transmit the answer directly.

Measure entropy in nats. Write $D(P)=N\log 2-H(P)$ for the deficit from a uniform sign vector. Work separately for each preparation and conditional on the public history. A bijection preserves this deficit.

For a sign of mean $a$, the deficit is

$$
d(a)=\frac{(1+a)\log(1+a)+(1-a)\log(1-a)}2
=\sum_{k\ge1}\frac{a^{2k}}{2k(2k-1)}.
$$

This follows by integrating the series for the derivative, with endpoints by continuity. Hence $d(ca)\le c^2 d(a)$ whenever $|c|\le1$. For a fixed next request let $c_i$ be the cosine at site $i$. Given the preceding input signs in any fixed site ordering, the next reading at $i$ has conditional mean $c_i$ times its conditional input mean. Conditioning on the preceding *output* signs instead only mixes these distributions, since the probes are independent. Concavity of entropy and the chain rule therefore bound the output deficit by the sum of input conditional deficits weighted by $c_i^2$. No independence between input signs is required.

Each fresh direction gives $\mathbb E[c_i^2]=1/3$. Averaging over the public history and iterating gives

$$
\mathbb E D(P_t)\le 3^{-t}N\log 2.
$$

For two equally likely preparations, the mutual information between the label and the reader's data is bounded above by the mean deficit under those preparations. The public history has the same law for both, and the entropy of their final mixture is at most $N\log 2$. If the posterior label bias at a reading is $a$, this information is $\mathbb E d(a)\ge (\mathbb E|a|)^2/2$. Optimal accuracy is thus at most

$$
\frac12\left(1+\sqrt{2N\log(2)\,3^{-t}}\right).
$$

At 80 homes and eleven fresh questions the cap is 51.26% even allowing a different reversible encoder at every step. A fixed sequence of oblique turns with every $c_i^2=1/5$ gives the same bound with $5^{-t}$. This calculation concerns the specified class of measurements and memories. It leaves room for correlated probe errors, additional active memory or an irreversible recovery operation. Each would need its own evidence.
