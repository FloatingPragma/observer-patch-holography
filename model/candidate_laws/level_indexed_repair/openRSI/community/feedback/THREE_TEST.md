# Three copies reveal a Bell violation in the perfect-word experiment

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact reader](three_test.py)**

Alice and Bob can violate an ordinary Bell inequality using **three** independent copies of [Titov's perfect-word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md) with two indices and half success. One and two copies pass every permitted test. Thus the minimum budget here is exactly three.

The same minimum holds for $p_*<p\le1/2$, where
$$
 3p_*-\tfrac12p_*^2+p_*^3=\tfrac{95}{64},
 \qquad 0.4951852090<p_*<0.4951852091 .
$$
The root is the threshold of **this inequality**. [Zhang and Cui](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md) show every three-copy test is local up through $3/8$. The [second test](SECOND_TEST.md) narrows that interval. Neither proof identifies the exact three-copy threshold. In particular the perfect-word behavior at half success cannot separate operational locality from time-ordered locality. The general question of [Gallego et al.](https://arxiv.org/abs/1308.0477) remains open.

The inputs here are specified laboratory probabilities. Their realization on a microscopic law is a separate premise.

## One copy and the two-copy lower bound

Alice asks for index $i=0,1$ and bit $d=0,1$, returning a sign. Bob submits a two-sign word $y$, obtains a flag with success probability $p$, then asks for index $j$. On success he gets a fair sign $z$. Conditional on his record, Alice gets $z y_j^d$ if $i=j$ and a fair sign otherwise. On failure he gets a dummy reply and she gets a fair sign. Time-ordered locality requires a success to permit **both** later questions on one deterministic Alice table. Its two relative signs must give the whole submitted word, so four words require disjoint successes. The resulting bound $p\le1/4$ is attained by matching the whole word on a uniform table and returning its bit-zero answer at $j$.

Here is the two-copy argument of Zhang and Cui §§2–3. Fix a full preparation transcript including coins before the external settings. All calls on that path are prescribed, so its probability factors by copy. Untouched copies keep their independent laws. If either side is finished on a copy only a one-party continuation remains. If only Bob's first call has been made, after success with known word $y$ use shared independent fair signs $V_i$ for Alice's $V_i y_i^d$ and Bob's $V_j$. Failure is local as well. Fix those resources and policy coins. Complete unused calls by padding.

Share independent fair signs $U_{hi},R_{hi}$, independent of external settings, with Alice answering $U_{hi}R_{hi}^d$ on copy $h$. Given a proposed successful label $(j,\xi)$, meaning a query at $j$ with submitted entry $\xi$, accept if $R_{hj}=\xi$ and a private coin of probability $2p$ succeeds. Use $U_{hj}$ as the reply on acceptance. This gives the required one-copy law at $p\le1/2$.

With two untouched copies, fix Bob's external setting. In the both-successful branch there is a first and a last sign call, determined before either sign is seen. Assume the last copy will succeed and simulate the first by the one-copy rule with its proposed label. Its outcome determines the proposed label for the last copy. Accept there by the same rule. On rejection discard the first simulation and rerun it on the same first table with a fresh coin, using its proposed label when the last copy fails. The acceptance probability on the last copy is exactly $p$ given the other table and proposal. Thus both acceptance and rejection preserve the first table's prior and acceptance keeps the proposed joint law. On rejection no last-copy $U$ has been used, so Alice's answer there is fair even given the rerun. All proposals are read by replaying the policy with the indicated flags. This is an ordinary local simulation of a whole Bob record. Every adaptive Alice path asks for one fixed setting vector along that path. The common Alice prior thus works across all strategies, and averaging over preparation gives the lower bound.

## What to do with three copies

Use copies $A,B,C$ and no preliminary processing. Alice and Bob receive independent external settings. There is no further communication. Each reports the entire indicated output.

Alice has **six settings**. Each specifies three indices and three bits. She returns the three signs in copy order.

| Indices | Bit strings |
|---|---|
| $J=(1,0,0)$ | $000,\ 011,\ 101,\ 110$ |
| $(0,1,1)$ | $000,\ 111$ |

Bob has **256 settings**. Index the twelve signs $g_{hid}$ by copy, index and bit, equivalently by $4h+2i+d$ with copies numbered from zero. Use all sign arrays satisfying
$$
 g_0=g_{10}=+1,\qquad g_4=g_6,\qquad g_2 g_5 g_7=+1.
$$
The full menu of 4096 sign arrays works too. On each copy Bob submits the word $y_{hi}=g_{hi0}g_{hi1}$. He gets all three flags before requesting signs. Write $(a,b,c)$ for his decoded record, with zero for failure and sign on success. On a successful query at $j$ on copy $h$ multiply the physical reply by $g_{hj0}$ **before** using it below. Write $[E]$ for the indicator of a condition.

| Successful copies | Sign calls in order, with indices |
|---|---|
| None | None |
| $A$ alone, $B$ alone, $C$ alone | $A:0$, $B:1$, $C:0$ respectively |
| $A,B$ | $B:0$, then $A:[b>0]$ |
| $A,C$ | $A:1$, then $C:[a<0]$ |
| $B,C$ | $B:1$, then $C:0$ |
| $A,B,C$ | $C:0$, then $B:[c>0]$, then $A:[bc<0]$ |

Use dummy calls on failures. Every decision needs only earlier outcomes. All 27 possible records contribute.

The referee multiplies each Alice sign by $g_{hid}$ at her requested index and bit. Write $x,y,w$ for the three corrected signs. For given Bob setting $g$ the score is the **average** of the expected awards on the first four Alice settings, minus **eight times the sum** over all six settings and all three copies of the probabilities of a forbidden answer. An answer is forbidden when Bob succeeded there, Alice's index equals his actual query index from the record, and her corrected sign differs from his decoded sign. Take the uniform average of the resulting scores over $g$. This specifies a linear functional of ordinary Bell probabilities. Alice need not know $g$.

| Successful copies | Award |
|---|---|
| None | $0$ |
| $A$ | $1+w-y+yw-x-xy$ |
| $B$ | $(1-x)(1+w)$ |
| $C$ | $2(1+x)[c>0]$ |
| $A,B$ | $2$ if $b<0$, otherwise $4(1-w)[a<0]$ |
| $A,C$ | $2+w+2y-yw$ if $a<0$, otherwise $4[c>0]$ |
| $B,C$ | $(3+b)[c>0]$ |
| $A,B,C$ | $4$ if $c>0$, otherwise $2$ if $b<0$, otherwise $8[a<0]$ |

## Product prediction

A corrected matched sign is the decoded Bob sign since $g_{hjd}(g_{hj0}g_{hj1})^d=g_{hj0}$. Hence no forbidden answer occurs. Conditional on a full record, every other answer is independent and fair. Every nonconstant term used in its award contains an unforced fair sign to the first power. Summing the conditional awards over records with zero, one, two and three successes gives $0,6,22,28$. Each individual record with $s$ successes has probability $(p/2)^s(1-p)^{3-s}$. Thus the prediction is
$$
 F(p)=6(p/2)(1-p)^2+22(p/2)^2(1-p)+28(p/2)^3
     =3p-p^2/2+p^3 .
$$
It increases strictly on $[0,1]$.

## Ordinary local bound

Maximize over deterministic responses, since private and shared randomness only mix them. Allow Alice **all** assignments of three signs to each of the six settings, including answers dependent on her other two questions. For a given Alice assignment Bob may choose any of the 27 records for each $g$. The all-failure record always earns zero. A single forbidden answer costs at least eight, and every award is at most eight. So the optimum is the maximum over records with no forbidden answer.

There are $2^{18}$ Alice assignments. Each of the twelve entries $(h,i,d)$ occurs. Six occur once, six twice. Any Alice assignment is the product of an array $f$ of twelve signs applied to the corresponding entries and one of **64 representatives**. These representatives set each singleton and one occurrence of each repeated entry to $+1$. The remaining six signs are arbitrary. In the four rows of indices $J$, for each slot and each bit there are two rows with that bit. The following slot's bit, cyclically, distinguishes them. This is the convention used in the reader.

For a representative times $f$, correcting Alice's answers by $g$ is equivalent to correcting that representative by $fg$. The unrestricted Bob response may optimize independently at every setting. As $g$ ranges over the 256 settings, $fg$ ranges over one coset, specified by the four fixed values of
$$
 (f_0,\ f_{10},\ f_4f_6,\ f_2f_5f_7).
$$
All 16 choices occur. In particular the count includes **all 1024 combinations** of representative and coset. A bound checked only on representatives times the identity coset would be insufficient.

For each representative the following finite count evaluates the maximum.

1. Enumerate the 64 sign flips on the six repeated entries. Compute the four corrected triples and sum the four awards for each record consistent with all four triples at matched successes.
2. For each of the 64 arrays of flips on singleton entries, a success at a complementary index requires both corresponding corrected signs to equal its reply. Keep the largest surviving sum. In the reader a zero in the vector $u$ means those two signs disagree.
3. Total within each coset, divide by $4\cdot256$, and maximize.

Grouping representatives by the copies where at least one repeated entry has unequal answers gives the following exact maxima.

| Unequal copies | Maximum |
|---|---|
| None | $95/64$ |
| $A$ | $5/4$ |
| $B$ | $705/512$ |
| $C$ | $37/32$ |
| $A,B$ | $319/256$ |
| $A,C$ | $29/32$ |
| $B,C$ | $523/512$ |
| $A,B,C$ | $29/32$ |

For the all-equal representative over the full 4096 settings, the individual maxima $0,1,2,3,4,8$ occur $1600,672,1048,48,664,64$ times respectively. They give total award 6080. Because no coset exceeds $95/64$, every coset for this representative attains it. The optimum is attained by allowing Bob to select a maximizing record independently for each setting. The [uniform-prior criterion](PRIOR.md) motivated this construction. The count proves the bound directly, including the context-dependent responses.

Run **python3 -IBS three_test.py**. It uses integer and rational arithmetic. At half success the product gives $3/2$, exceeding $95/64$ by $1/64$. The strict root bracket follows by evaluating the two rational endpoints above. All trials count, including failures. There is no postselection after the external settings.

## A smaller menu and a control

The [second enumeration](three_menus.py) works directly with all 262,144 deterministic Alice strategies. Write each as an 18-bit string of answer signs in the six rows listed above. For each corrected string compute the best sum of awards over the four paid settings using any record without forbidden answers. Each Bob setting flips the 18 positions given by its own twelve signs, with repetitions where an entry occurs twice. These flips form a group. Averaging over the translates of one string gives exactly the same optimum for every string in its orbit. The reader covers every string once and checks the adaptive decisions separately using the physical replies before decoding.

One can use just **128 Bob settings**, losing half of the original gap. Number the twelve negative-sign indicators from zero as above. Instead of the four restrictions on g, require even parity on the positions selected by **each** of the five masks 3521, 694, 1141, 1810 and 834, least significant bit first. The same inequality now has maximum $191/128$ against $192/128$ on the actual distribution at half success. With only the all-positive setting the local maximum is 8. This control exhibits the role of the setting choice.

The masks were selected by searching for families of sign flips which average down the best replies of deterministic Alice strategies. The integer count verifies the resulting bound without relying on the search. Run **python3 -IBS three_menus.py** to reproduce all four menu sizes. [A different policy](SECOND_TEST.md) lowers the upper bound on the critical probability.

## Tolerance and growth under repetition

For this paragraph charge eight once per Alice setting with **any** forbidden answer, regardless of the number of mismatched copies there. This is still a linear score on joint probabilities. A single penalty still removes a deterministic record from contention, and the product has zero penalties. Thus the same bounds apply. The awards range from $-4$ to 8. If the joint output law on every external setting pair is within total variation $\epsilon$ of the ideal law, the score decreases by at most $(12+6\cdot8)\epsilon$. The 256-setting test at half success still violates for $\epsilon<1/3840$.

There is a consequence for the [uniform-prior ratio](PRIOR.md#restrictions-on-a-possible-violation) $r_n$. Use the all-positive submitted words and the identity correction. On a joint Alice answer law take the maximum over record labels of the six-setting score, a maximum of linear functionals. Shift each paid setting's coefficients up by 9 and each unpaid setting's up by 8. This adds 52 to every score and gives nonnegative coefficients. On an answer law conditioned on Bob's record we may use the score for that very record. Hence the average maximum is at least $52+3/2$. On independent fair deterministic Alice tables the average maximum is exactly $52+95/64$ by the all-equal count above. Thus
$$
 r_3\ge3424/3423,\qquad
 r_n\ge(3424/3423)^{\lfloor n/3\rfloor}
$$
by the independent repetition argument. The same lower bound holds for every word length at least two by using only the first two indices. This excludes subexponential growth for that family.
