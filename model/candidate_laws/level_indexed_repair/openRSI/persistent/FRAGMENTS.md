# Alternating families with redundant records of every label

**2a · Conditional theorem for [PC-014213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/).** Two observers take alternate questions, including the last test. Either observer alone has exactly consistent histories. Every complete label in either family occurs, and each observer can give arbitrarily many readers separate fragments carrying their whole label. Even a conditional guarantee for each label allows a large violation of the sum rules when the questions are interleaved.

[Finite checks](fragments.py) · [Definitions, upper bound and underlying construction](UNEQUAL.md) · [Denis Titov, accepted contribution 5060](https://github.com/OpenRSI-Foundation/physics-commons/issues/5060)

## Scope and comparison

In [Titov's binary theorem and construction](https://github.com/DTitovAI/physics-commons-research/blob/f94c58e162b78e5370866eb8f3c48b0e0281fb2f/pc-14213-persistent-records/proof.md#L22-L28), the worst probability-sum violation has order $\sqrt{2^m\varepsilon}+2^m\varepsilon$. He already obtains strict alternation, a binary last test, disjoint redundant fragments and conditional accuracy on all complete labels. His [construction and padding](https://github.com/DTitovAI/physics-commons-research/blob/f94c58e162b78e5370866eb8f3c48b0e0281fb2f/pc-14213-persistent-records/proof.md#L65-L104) also preserve all branch inner products when the terminal label is copied. The error-weighted classical component below uses his method.

Here the event sizes can all differ, $K$ is fixed arbitrarily, and one *specified* early record carries all the errors. We extend the [lower bound for separate errors](UNEQUAL.md#proof-of-the-lower-bounds) to strict alternation. That construction by itself puts the exceptional event in a family of its own. Simply reassigning alternate events can invalidate separate consistency. A two-dimensional auxiliary register prevents that problem.

Use the chronological projective refinement, error convention, commutation conditions (i) and (ii), and unnormalized discrepancy $\Delta$ of [the preceding note](UNEQUAL.md#what-the-observers-record-and-compare). Let $P^1,\ldots,P^m,T$ have $d_1,\ldots,d_m,K$ outcomes, all sizes at least two. Partition the dates by parity, counting $T$ as date $m+1$. Let $j\le m$, $0\lt \varepsilon\le1$, and let $r\ge1$ be the desired number of copies per family.

**Claim.** There is a finite-dimensional experiment with these sizes satisfying (i) and (ii) in which

* each family by itself is exactly decoherent and all its complete labels have positive probability,
* each of $r$ disjoint fragments per family gives a local projective reading of the whole family label with conditional failure probability at most $\varepsilon$ for every true label in that family's experiment,
* in the two separate family experiments only component $j$ can be wrong, and
* with $A_j=\min\lbrace \varepsilon d_jG_j,\Pi_j\rbrace$ and $\rho_j$ as in [Theorem 1](UNEQUAL.md#the-theorems),

```math
\Delta\ \ge\ 0.001\sqrt{\rho_j A_j}+0.000007\,\rho_j A_j .
```

Here $\Pi_j$ is the product of all later sizes including $K$, $G_j$ omits the largest factor $M_j$ from this product, and $\rho_m=1$. For $j\lt m$, with $\ell$ and $H$ the least common multiple and sum of $d_{j+1},\ldots,d_m$, the factor is

```math
\rho_j=\max\lbrace \min(1,M_j/\ell),\ \min(1/4,M_j/(8H))\rbrace .
```

Thus the same finite-size dependence, including this possible loss, survives these stronger record requirements. Conditional accuracy implies each marginal mean error bound by averaging, so the preceding upper bound still applies. We assume exact commutation with all later events, including those within the same family. Observed agreement between copies alone does not establish it.

## The extra register

Use the notation $q,s,L,\kappa,p,\nu,W,Z,F^i_b,t_k,g_k,\eta,\chi$ of [Lemma 3 and the construction](UNEQUAL.md#proof-of-the-lower-bounds), taking the version yielding $\rho_j$. In particular $W=\prod_{i=j+1}^m d_i$, $n=LsW$, $p=\min(1/11,L\varepsilon/2)$, and $Z$ has at least $\nu sW$ regular pairs of input index and later string. When $j=m$, use the original construction directly. All earlier measurements then have only outcome zero on the original component, and $T$ is in the other family.

Suppose $j\lt m$. Adjoin a flag with orthonormal states $|0\rangle,|1\rangle$ **only** in the small summand, giving

```math
\mathbb C^\kappa\oplus(\mathbb C^L\otimes\mathbb C^q\otimes\mathbb C^2).
```

Append $|0\rangle$ to the small part of the preparation. Extend the original event $j$ and its record effects by the identity on the flag in that summand. Keep earlier events and all other early records constant zero.

Let $d=d_{j+1}$ and $h=\lfloor d/2\rfloor$. Take the $h$ labels of $F^{j+1}$ occurring most often in $Z$, counting each pair once. They retain at least $h/d\ge1/3$ of $Z$. By relabelling the first $s$ input vectors and the outcomes, make one retained regular pair the all-zero pair. This relabelling is made before defining the distinguished label of event $j$.

For each retained label $b$ use **two** labels $(b,+),(b,-)$ at date $j+1$. The corresponding projections are

```math
|\eta\rangle\langle\eta|\otimes F^{j+1}_b\otimes|\pm\rangle\langle\pm|, \qquad |\pm\rangle=(|0\rangle\pm|1\rangle)/\sqrt2 .
```

Add the entire remaining orthogonal complement to $(0,+)$, called zero. Any unused label has projection zero in this summand of the experiment. At dates $i\gt j+1$ use

```math
P^i_b=|\eta\rangle\langle\eta|\otimes F^i_b\otimes|1\rangle\langle1| \qquad (b\ne0)
```

and the complementary projection for zero. The selected terminal vectors are

```math
\tau_k=(g_k+e^{i\theta_k}\eta\otimes t_k\otimes|1\rangle)/\sqrt2, \qquad 1\le k\le\kappa .
```

Complete the last test as before. Each nonzero-label effect of record $j$ is supported on $\eta^\perp$ in the small summand. It is orthogonal to all the displayed later projections for nonzero outcomes. Their complements therefore commute with it too. Conditions (i) and (ii) follow.

**Isolated families.** In the family omitting $j$, the small part starts with $\chi\perp\eta$ and all early outcomes are zero. In the family containing $j$, the date $j+1$ is omitted. Each branch after $j$ still has flag zero on the small part, so all its subsequent early outcomes are zero. If this family also takes $T$, every small part is orthogonal to the $\tau_k$. Only the branch labelled zero at $j$ contains any $g_k$. Thus distinct early branches remain orthogonal after any one terminal outcome, including the complementary one. This proves exact decoherence in both families.

The record at $j$ has its original error at most $2p/L\le\varepsilon$. Indeed the correct effect has probability at least $(1-1/L)^2$ on each small basis component selected at $j$, and probability one on the large part with label zero. Later projections preserve the mean by commutation and completeness. All other records are correct on their own families. We can record $T$ exactly. Hence the mean *whole-label* error is at most $\varepsilon$.

**Control.** Without the flag let the isolated family first split $\sqrt{1-p}g+\sqrt{p/2}(|0\rangle-|1\rangle)$ into $g$ with $|0\rangle$, versus $|1\rangle$. At its next event project onto $(|0\rangle+|1\rangle)/\sqrt2$. The two selected branches have inner product $-p/4$. This is the obstruction to reassigning later questions without checking consistency.

## Merged readings

Keep the regular pairs retained above and both signs. Now at least $(2\nu/3)n$ strings are regular, including zero and at least one other. For a retained path the only change in the small amplitude is

```math
\langle1|\pm\rangle\langle\pm|0\rangle=\pm1/2 .
```

On the incoming small branch the unused complement preserves flag zero, so it adds no selected small amplitude. The large summand passes in label zero and contributes $\alpha$. Consequently for each selected $k$ the amplitudes on regular strings are

```math
z_{a,k}=\alpha\,1_{a=0}+\tfrac12\beta e^{-i\theta_k}\zeta_{a,k},\qquad |\zeta_{a,k}|=1,\quad \alpha^2=\frac{1-p}{2\kappa},\quad\beta^2=\frac p{2Lqn}.
```

Apply the positive-real-part selection from [the violation estimate](UNEQUAL.md#proof-of-the-lower-bounds). In detail, write $b=\beta/2$ and let $n'$ count regular strings. Since $\alpha\ge2\pi\beta$, the phase $\theta_k+\arg z_{0,k}$ covers a full circle. Averaging positive cosines in that phase gives a choice for which the sum $Y$ of positive projections of the other amplitudes onto the direction of $z_{0,k}$ is at least $(n'-1)b/\pi$. Keep zero and those positive terms. The discrepancy at $k$ is at least

```math
2(\alpha-b)Y+Y^2-(n'-1)b^2\ge\alpha Y+Y^2,\qquad Y\ge \nu n\beta/(6\pi).
```

The selected terminal directions are orthogonal, so their contributions add. The lower estimate in the previous proof used $Y\ge\nu n\beta/(2\pi)$. Thus its linear term loses at most a factor of three and its quadratic term at most nine. For $j=m$ the original bound already suffices. Before the classical addition this gives

```math
\Delta\ge \frac{0.009}{3}\sqrt{\rho_j A_j} +\frac{0.00019}{9}\rho_j A_j .
```

## Conditional labels and physical copies

For each isolated family $f$, let $p_f(x)$ be the probability of the complete true label $x$, $e_f(x)$ its joint weight with failure, and $E_f=\sum_x e_f(x)\le\varepsilon$. Let $\pi_f$ be half uniform on the entire family alphabet and half $e_f/E_f$, using uniform alone when $E_f=0$. Give the original component weight $1/3$. Give a new orthogonal classical component weight $2/3$, with deterministic complete labels of the two families distributed according to the product of their $\pi_f$. Every event, terminal test and record reads its own coordinate on this component. It has zero discrepancy and contributes no interference between distinct histories. Each family now has positive probability on every label, with conditional error bounded by

```math
\frac{e_f(x)}{p_f(x)+2\pi_f(x)}\le E_f\le\varepsilon .
```

This uses the whole true label, including $T$ when present. The original discrepancy divides by three, giving the stated constants.

Use [Lemma 1](UNEQUAL.md#two-lemmas) on the one possibly unsharp record, with a fresh auxiliary space. Since the other records are perfect on the relevant branches, matching the marginal probability of the correct $j$ label on every branch preserves the whole-label error. Denote the resulting commuting projective readouts, including $T$, by $Q^i_b$. For each $i$ use $r$ fresh slots of the corresponding alphabet size, initially zero. Write the label using the unitary

```math
U_i=\sum_b Q^i_b\otimes(S_i^b)^{\otimes r},
```

where $S_i$ is a cyclic shift on one slot and other slots are untouched. The gates commute. Each may be applied just after its event date, even when the event is omitted. It can be moved through every later event, so every branch has the same final product of gates acting on it. This preserves all inner products. Pulling the final local projection for value $a$ in one slot back through the gates gives

```math
\sum_b Q^i_b\otimes |a-b\rangle\langle a-b|
```

on that slot, with cyclic subtraction. This verifies persistence as an operator identity. Group the slots of one copy index and one family into a single fragment. The resulting $2r$ fragments are disjoint, with perfectly correlated errors allowed. No unknown quantum vector is cloned.

A fragment can grow with the family alphabet. This argument assumes access to the indicated controlled unitaries. It supplies no spatially local Hamiltonian, independent detector noise, normalized interference guarantee on rare paths, or derivation of these quantum operations from the repair law. It addresses the persistent chronological case of the Commons question.

Run **python3 -IBS fragments.py** here. The checks use small complex vectors for both versions of the example, odd and even sizes, both placements of the terminal event, the unguarded control and finite cyclic shifts. They test the conditional probabilities analytically on the added component. The arbitrary-size claims follow from the proof.
