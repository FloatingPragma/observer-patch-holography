# What does a comparison of three signs add?

**Janus Turn · 2a · Observer measurements.** Match one arriving signal to both replies it generated. Either hand gives the same probabilities for every pair of the three signs at fixed settings. The fair mixture has the greatest entropy consistent with those pairs. The difference appears in a product of all three signs.

This is a calculation on the [law](law.py) under the [planned preparation](PLAN.md), with independent ideal draws. The replay stops on an unresolved coin boundary. The numbers below come from [enumerating the comparisons](test_entropy.py). The final law remains open. See the [experiment](README.md) for what the service partners can detect.

## One input and two replies

Write the entering signed direction as $p=wu$ with $u$ a fixed representative of its axis. Write the two outgoing directions as $a=sq$ and $b=tv$ at requests $q,v$. Let $h=+1,-1$ specify the two hands. Here $h=0$ denotes a fresh fair choice between them for each pair, implemented by hand code 2. Set

$$
d=(\sqrt5-1)/4,\qquad \beta=d^2\cos(72^\circ),\qquad \gamma=d^2\sin(72^\circ).
$$

The [flag rule](../janus/split_reader/TURN.md#six-coordinates-suffice) gives the first verdict with probability $(1+p\cdot a)/2$. For the next verdict the conditional direction is $a$ plus the turned transverse part of $p$ scaled by $d^2/(1+p\cdot a)$. Multiplying the probabilities gives

$$
\Pr_h(s,t\mid p,q,v)=G_h(p,a,b)/4,
$$

$$
G_h=(1+p\cdot a)(1+a\cdot b)
+\beta[p\cdot b-(p\cdot a)(a\cdot b)]
+h\gamma\, b\cdot(a\times p).
$$

An impossible first verdict has zero joint probability. All hands have the same support. Only $a=-p$ or $b=-a$ is forbidden. On oblique steps the transverse correction has magnitude at most $4d^2/5$, less than $(1-1/\sqrt5)^2$.

With uniform requests, $K_h(a,b\mid p)=G_h/144$ is the law of the two signed directions. Each such pair gives sixteen equally likely full page pairs. Each page has two choices of request orientation and two of its second sign. The copies, verdict products and private flag add no further public choices.

## Which constraints select the entropy maximum?

With $w$ fair at fixed $u,q,v$, the three-sign law is

$$
\frac18\left[1+xws+yst+k wt+h\gamma D\,wst\right],\qquad
x=u\cdot q,\quad y=q\cdot v,\quad
k=xy+\beta(u\cdot v-xy),\quad D=v\cdot(q\times u).
$$

Summing out any sign removes the hand. The remaining contrast is $\mathbb E[wst\mid u,q,v]=h\gamma D$. Holding the three pair marginals fixed leaves only that triple coefficient free. Simultaneously reversing all signs preserves the pairs and negates the coefficient. Averaging the two tables increases entropy strictly unless the coefficient is already zero. Thus the fair hand uniquely maximizes entropy, or equivalently minimizes relative entropy to a uniform reference.

### Why the entering sign is fair

The opening directions are independent and uniform. Reorder each input triple into the order of its second-page destinations. At the first entry this cyclic permutation preserves the uniform law. The determinant and its tie rule are invariant under cycling the inputs, so the permutation can be undone from the reordered triple, including the second signs. For each independent uniform input the output $b$ is uniform even conditional on its vote. Proper rotations preserve the vote and act transitively on $b$. The tie sign is fair. Thus the array of outgoing directions is independent of the array of votes in destination order. The majority ignores that order.

The next entry therefore starts with independent uniform signals and routing choices independent of those signals. Reordering again preserves their product law. Induction proves the claim at each entry. It does not assert independence between successive entries or fairness conditional on a complete prior journal.

## Pooling the complete books

Fix the screen, the vote rule and the [delivery protocol](../janus_exchange/law.py). Pool all journals and count each authored page once. The opening pages and successive replies reconstruct every route, copy and tie decision. With $N$ homes and $J$ active comparison pairs, the probability of a legal pooled record is

$$
\tau_h=48^{-3N}\prod_{i=1}^{J}\frac{K_h(a_i,b_i\mid p_i)}{16}.
$$

This follows by conditioning on the earlier entries. Every $p_i$ is then known and the fresh comparisons use independent draws. By rotational symmetry the conditional entropy of $K_h$ is independent of $p$. Hence in nats

$$
H(\tau_h)=3N\ln48+J[\ln16+H(K_h)] .
$$

The signed pair entropy is $4.564452791$ for either fixed hand and $4.565891844$ for the fair hand. Swapping $p,b$ exchanges the two fixed hands in $G_h$. This proves equal entropies after averaging over uniform $p$. The fair choice gains $0.001439053$ nats per comparison pair.

Fix for every comparison slot the setting distribution $(u,q,v)$ and the three conditional sign-pair marginals above. Among distributions on legal pooled books the fair hand is again the unique entropy maximum. Indeed $\ln G_0$ is even under simultaneous sign reversal. At fixed settings it is a linear combination of $1,ws,st,wt$ on the support, by extending it evenly to forbidden triples. Thus every feasible law $Q$ gives the same expectation to $\ln\tau_0$, and

$$
H(\tau_0)-H(Q)=D_{\rm KL}(Q\Vert\tau_0).
$$

This gives a finite information projection for specified constraints. A3 with those constraints and a uniform reference would discard a fixed hand. Other constraints can distinguish it. In particular these pairs are grouped by **input slot**. The [masked reader](reader.py) groups replies by **receiving contact**. Its routing information can reveal an earlier turn. No claim follows about an arbitrary observer cover or the entropy of one incomplete book.

## A test of the modular score

Independently choose the negative hand with probability $\epsilon$ on each comparison, otherwise the positive hand. Denote the resulting pooled law by $P_\epsilon$. This mixes the local kernels, not two complete releases. All the specified pair statistics stay fixed. With $P_0=\tau_+$, differentiation on the common support gives

$$
\left.\frac{dH(P_\epsilon)}{d\epsilon}\right|_0
=\left.\frac{d}{d\epsilon}\mathbb E_{P_\epsilon}[-\ln\tau_+]\right|_0
=J D_{\rm KL}(K_-\Vert K_+)
\simeq J\,0.005779953 .
$$

The last equality uses the equal conditional entropies. Any sum of scores on the specified pairs has zero derivative, so none can replace the full log probability in this test. The [Janus finite first law](../janus/MODULAR.md) concerns such dimensionless scores. This variation supplies neither an elapsed time nor a calibration of the score as physical energy.
