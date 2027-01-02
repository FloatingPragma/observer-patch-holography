# Every three-copy test is local up to 0.44063405

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact arithmetic](three_lower.py)**

Use [Titov's perfect-word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md) with two indices. Even with all allowed preparation, communication before the external settings, and arbitrary adaptive interleaving, **every test on at most three copies is Bell-local** for
$$
 p\le P,\qquad 48P^3-16P^2-1=0,\qquad
 0.4406340552<P<0.4406340553 .
$$
[Zhang and Cui](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md) proved the lower bound $3/8$ by allowing two exceptional copies in a mixture of product experiments. The improvement comes from choosing the mixture **after inspecting the relative signs on the first copy**. The inspector is Bob's ordinary Bell simulator. The shared Alice table distribution stays the same on all external settings.

The [second three-copy inequality](../feedback/SECOND_TEST.md) gives a violation above $0.4945918942$. Thus the three-copy threshold lies between these bounds. We also improve the unrestricted lower bound for every finite copy budget $N\ge3$ at every fixed alphabet size $k\ge2$. These statements concern the supplied experimental probabilities. They leave [the all-copy problem](https://arxiv.org/abs/1308.0477) and a microscopic realization separate.

A [finite integer proof](COMPRESSED.md) raises the three-copy rates further. The last section below applies to those rates too.

## What must be reproduced

On one copy Alice asks $(i,b)$, for $i\in[k]$ and $b=0,1$. Bob submits a sign word $y$, receives a flag with success probability $p$ and then asks for $j$. A success gives him a fair sign $z$. Conditional on his record Alice gets $z y_j^b$ on a match $i=j$ and a fair sign otherwise. Failure gives Bob a dummy reply and Alice a fair sign.

Use the [preparation reduction and two-copy rule](../feedback/THREE_TEST.md) of Zhang and Cui §§2–3. On fixing a full preparation transcript, its probability factors into prefix conditions on separate copies. Untouched copies keep their independent laws. Where one laboratory has finished, only a one-party continuation remains. After Bob's first call alone, a success on word $y$ needs only shared independent fair $V_i$ giving Alice $V_i y_i^b$ and Bob $V_j$. Failure is local too. Fix these resources and the local policy coins. Complete unused calls by padding. We may now fix a deterministic Bob policy and simulate its entire record in an ordinary Bell model.

Use the common prior of independent fair signs $U_{hi},R_{hi}$ with Alice answering $U_{hi} R_{hi}^b$ on copy $h$. On a fixed Bob path reproduce the product of the flag and sign probabilities and the conditional Alice probabilities at any one setting per copy. This also suffices for adaptive Alice by taking the settings used along each of her paths. Her table is independent of the policy. Finally average over preparation and coins.

Two facts about this simulation are useful.

1. A time-ordered local copy at $q=2^{-k}$ succeeds on word $y$ if $R_{hi}=y_i$ for all $i$, returning $U_{hj}$ at the later query. A zero-rate copy always fails. Such copies can be sampled in advance as response tables. After fixing them, Bob's remaining calls constitute a deterministic policy on the other copies.
2. An exceptional copy can work at rate $1/2$ together with up to one other exceptional copy, even if **the relative signs within that copy are correlated**. It suffices that each $R_{hi}$ be marginally fair, that the $U$ masks remain independent fair and independent of the relative signs, and that the tables be independent across copies. In the two-copy rule, propose success on the last copy in the both-successful sign order and simulate the other. Test the last copy's proposed index by equality of its one relative sign to the submitted entry. Conditional on the other table and proposal this has probability $1/2$. Rejection preserves the other table, on which the smaller policy is rerun with the last copy failed. None of the rejected copy's masks was used. Acceptance fixes just the required relative sign and reads one mask. Thus the single queried Alice answers have the required joint law in both branches. The same reasoning covers one exceptional copy alone.

For fixed simulated response tables in fact 1, the exceptional-copy proof applies conditional on those tables. On any full prescribed path the exceptional factor depends on the fixed tables only through the recorded labels on that path. Averaging the fixed tables then supplies the remaining factors. No assumption of a common actual call order is required.

## A conditional mixture on three copies

Put $s=2q$. Let $r$ be the unique positive root of
$$
 (1+s)r^3-2s r^2-s(1-s)=0,\qquad P=r/2 .
$$
The polynomial is negative at zero and positive at one. Its derivative first has negative and then positive sign for positive arguments, giving $0<r<1$.

Call the first copy on which Bob asks for a flag $A$ and call the other two $B,C$. Bob already knows the submitted word $y$ at $A$. Split his simulations according to the event
$$
 E=\{R_{Ai} y_i\text{ is constant across }i\}.
$$
This event has probability $s$. Conditional on either $E$ or its complement, every individual $R_{Ai}$ is fair by simultaneous sign reversal, and all masks stay independent fair. The tables at $B,C$ are unchanged.

On $E$, copy $A$ can work as a time-ordered local copy at rate $1/2$ on this first word. Succeed exactly when the common sign is positive. All indices then match and the mask at the later query is fresh. Hence all three copies can run at $1/2$ because only $B,C$ remain exceptional. This uses the known initial word, including when the choice of the first copy depends on the external setting.

Outside $E$ one may use $A$ as an exceptional copy, make either $B$ or $C$ a time-ordered local copy at $q$, and run the remaining exceptional copy at $1/2$. One may also run any subset of at most two copies at $1/2$, forcing all others to fail.

Here are all mixture masses. The rows outside $E$ are chosen by fresh private coins, dividing their displayed **unconditional** masses by $1-s$.

| Branch | Rates at $A,B,C$ | Mass |
|---|---|---|
| $E$ | $(1/2,1/2,1/2)$ | $s$ |
| Outside $E$ | $(1/2,1/2,q)$ and $(1/2,q,1/2)$ | $r^2(1-r)/(1-s)$ each |
| Outside $E$ | $(0,1/2,1/2)$ | $r^2(1-r)$ |
| Outside $E$ | A single $1/2$, others zero | $r(1-r)^2$ each |
| Outside $E$ | All zero | $(1-r)^3$ |

To verify the product identity, a rate $q$ is a mixture of rate $1/2$ with probability $s$ and zero otherwise, since the one-copy law is affine in the success rate. The first three rows thus give each two-member active subset mass $r^2(1-r)$, and the full subset mass
$$
 s+2s r^2(1-r)/(1-s)=r^3
$$
by the root equation. The smaller subsets already have their product masses. This proves normalization and the independent product law at $P$ on all three copies. Here the product identity refers to the simulated record probabilities, including each Alice path. The branch conditioned on $E$ depends on the first word, but its mass and the displayed path factors are exactly those used in this calculation.

Smaller $p$ follow by independently discarding successes at Bob before he feeds their replies to the policy. Conditional on the submitted word and success alone, each Alice answer is fair, so the discarded event gives the correct failure law. This completes the three-copy proof.

[Three-copy replay](three_paths.py) checks a concrete adaptive policy at $k=2$. Bob asks A and B for flags. If both succeed he reads A before choosing C's word from that sign. Otherwise he asks C before any sign. Flags change the first sign index and earlier signs select later indices. For each of the four initial words the reader splits the same 4096 Alice tables into two equal groups according to $E$. It simulates all eight conditional rows separately. For every row it counts all 27 complete Bob records jointly with Alice's eight answers at each of her 64 fixed input triples. All **442,368** counts, including zeros, agree with the product law for the indicated rates. One control shows why the first proposed success must be reconsidered after rejection. Keeping it would force a forbidden answer at C. Run **python3 -IBS three_paths.py**. The general policy argument above supplies the proof beyond this example.

## More copies

For $N\ge3$ the sufficient rate is
$$
 p_N=\frac{q}{1-3(1-q/P)/N}.
$$
It improves [Zhang and Cui's bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280) $q/[1-2(1-2q)/N]$ strictly. It suffices to compare the two rates at $N=3$. Substitution of $3s/(1+2s)$ into the cubic for $r$ gives
$$
 -s(1-s)(1+6s+3s^2+8s^3)/(1+2s)^3 < 0.
$$

## How far can positive mixtures go?

Here is a general statement, applicable again if the three-copy rate improves. Write $W_t$ for the one-copy experiment and fix $0<q<P$. Suppose any protocol with at most m copies up to rate P is local. Copies at q must have time-ordered response tables. In the application above $m=3$. Pre-sampling the other response tables reduces the simulation to the m exceptional slots. For the three-copy proof, Bob knows the first exceptional word once those other tables are fixed. Every product with at most m rates above q and no rate above P is thus allowed as a mixture component.

For any number of copies with individual target rates $0\le p_i\le P$, their product belongs to the convex hull of those components **if and only if**
$$
 \sum_{i:p_i>q}\frac{1-q/p_i}{1-q/P}\le m.
$$

**Construction.** Raise rates below q to q for now and discard excess successes at the end. Write $\beta=1-q/P$ and $u_i=(1-q/p_i)/\beta$. By affinity the unnormalized experiment
$$
 G(u)=W_q-u\beta W_0=(1-u\beta)W_{q/(1-u\beta)}
$$
has the desired rate at $u=u_i$. To reduce a product of these factors, pick two strictly fractional entries a,b. Put $A=\min(1,a+b)$, $B=\max(0,a+b-1)$ and $\lambda=(a-B)/(A-B)$. Then
$$
\begin{aligned}
 G(a)\otimes G(b)={}&
 \lambda G(A)\otimes G(B)+(1-\lambda)G(B)\otimes G(A)\\
 &+(ab-AB)\beta^2 W_0\otimes W_0.
\end{aligned}
$$

Expand both sides. The first moments match by definition of the weights and the last term repairs the product coefficient. Its multiplier is nonnegative since $ab-AB$ is either $ab$ or $(1-a)(1-b)$. Each term reduces the number of fractional entries. The zero-rate pair drops out of the budget. None increases the sum. Split a lone remaining fractional entry linearly between zero and one. Rounding it up is safe since m is integral. At the endpoints $G(0)=W_q$ and $G(1)=(q/P)W_P$. Divide by the initial product of the normalizations. The resulting nonnegative weights sum to one by total probability. Equality of the product experiments implies equality along any fixed transcript, since each transcript is a product evaluation followed by summation over unobserved outcomes.

**Necessity for this construction class.** For a nonempty subset J let $p(J)$ be the observed probability that every flag in J succeeds under fixed queries. Set $p(\varnothing)=1$. Every component satisfies
$$
 (|J|-m\beta)p(J)\le q\sum_{i\in J}p(J\setminus\{i\}).
$$
When $p(J)>0$, divide by it. Each ordinary rate contributes at least one on the right and each exceptional rate at least $q/P$. The zero case is immediate. This linear inequality survives mixing. Apply it to the target product with J the indices above q to get the claimed bound. The empty case needs no test. The single-flag marginals also prohibit any target rate above P.

For equal rates and $N\ge m$ this proves optimality of $q/[1-m(1-q/P)/N]$ **within these positive mixtures of product experiments**. The three-copy construction itself uses a word-dependent split and illustrates why this is no converse for general Bell simulations. The rate tends to q as the budget grows. No fixed rate above q is established here for all finite tests.

Run **python3 -IBS three_lower.py** for the polynomial checks, explicit mixture expansions and probability witnesses.
