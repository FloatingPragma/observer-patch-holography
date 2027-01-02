# Why one third of the reports always fit

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Alice and Charlie each choose one of two settings and record a sign. Bob has no setting and reports one of finitely many labels. Assume the complete table admits shared classical randomness, and the two outer signs are independent at every setting pair when Bob is ignored. If an independent coin keeps at most **one third** of Bob's reports, two independent classical sources reproduce every probability, including the failures. Five labels attain this threshold.

This improves the [quarter bound](FLAGS.md#why-a-quarter-always-suffices). It applies to biased outcomes and to quantum preparations whenever their complete tables admit shared classical randomness. The [independent proof by elimination](UNIVERSAL_PAIR.md) gives the same rate and five-label obstruction. Here we use the active constraints at the optimum and give a [solver for rational input](third.py). A [two-report quantum family](TWO_LIMIT.md) proves that the guarantee is sharp even for two independent quantum sources whose complete table admits shared randomness before erasure.

## What is being tested

Use the [same three books](BILOCAL.md#the-three-records). Assign identifiers before the trial, choose independent settings $x,z$ independent of the sources and keep every attempt. Alice and Charlie record $A,C$. Bob records $b$ or a failure. In the target an independent coin replaces $b$ by the failure label with probability $1-\eta$. The observers can compare every $P(A,b,C\mid x,z)$, with no conditioning on success.

A **shared-local** model allows an arbitrary joint source law. A **bilocal** model requires independence of Alice's and Charlie's source variables. Each outer response uses only its own variable, setting and private randomness. Bob may use both variables and his private randomness to decide reports and failures. The target erasure is independent. The competing relay has no such restriction.

Include the wings' private randomness in the source variables. A shared-local model gives masses $T_b(i,j)$ for Bob's report and the two lists $i=(A_0,A_1)$, $j=(C_0,C_1)$ of potential readings before erasure. Write $T_{ij}=\sum_b T_b(i,j)$. The lists on each side fall into two classes.

* Constant lists give the same sign twice.
* Alternating lists give different signs.

Two lists in opposite classes agree at exactly one setting. Observing their common sign at that setting selects precisely those two lists. The proof uses this fact on both wings at once.

## The product bound on lists

**Claim.** There are priors $p,q$ for the lists, reproducing the individual setting marginals, with

```math
T_{ij}\le3p_i q_j\qquad\text{for every pair of lists}.
```

This suffices. Draw the two lists independently from these priors. At a pair of positive probability Bob reports $b$ with probability $\eta T_b(i,j)/(p_iq_j)$ and fails with the remaining probability. For $\eta\le1/3$ the choices fit. At every pair of settings the unconditional outer law is the product of the individual marginals. The successful reports exhaust $\eta$ times that product, since the target outer readings are independent when summed over Bob's reports. Subtracting gives exactly the required failures.

### The two free parameters

Let $a_0,a_1$ be Alice's negative probabilities. The mass assigned to $(-,-)$ can range from $\max(0,a_0+a_1-1)$ to $\min(a_0,a_1)$. It fixes all other masses. As it increases, both constant masses increase equally, and both alternating masses decrease by the same amount. Call the width of this interval $a$. For each list let $u_i$ be its maximum possible probability, the smaller of the probabilities of its two prescribed readings. Use $b$ for the corresponding width at Charlie and $v_j$ for the maxima there. In this proof $b$ as a width is separate from a report label.

Let $r,s$ give fractional positions along the two intervals. Denote by $r_i$ the value $r$ for a constant list and $1-r$ for an alternating list. Use $s_j$ in the same way. Then

```math
p_i=u_i-a(1-r_i),\qquad q_j=v_j-b(1-s_j),\qquad
p_i\ge r_i u_i,\qquad q_j\ge s_j v_j,
```

since $u_i\ge a$ and $v_j\ge b$. Independence of the visible readings gives two consequences.

1. $T_{ij}\le u_i v_j$. Take the setting at which each list's prescribed sign is least frequent.
2. If $i,k$ are opposite classes and $j,l$ are opposite classes, then

```math
T_{ij}+T_{il}+T_{kj}+T_{kl}=(p_i+p_k)(q_j+q_l).
```

This is the observed probability of the two common signs described above. In particular $p_i+p_k\ge\max(u_i,u_k)$ and $q_j+q_l\ge\max(v_j,v_l)$, since these sums are fixed by single readings.

If either width is zero, the two midpoint priors give $T_{ij}\le2p_iq_j$ by the first consequence, even with zero masses. Assume both widths positive from here on.

### Why a maximum above three can be reduced

Choose $r,s\in[1/3,2/3]$ minimizing the largest ratio $T_{ij}/(p_iq_j)$. This minimum exists by compactness and strict positivity of the denominators. Suppose it exceeds three. Call cells attaining the largest ratio **active**. At each active cell

```math
\frac{p_i}{u_i}\frac{q_j}{v_j}<\frac13 .
```

If no two active cells have opposite classes on both sides, the active cells have a common row class or a common column class. This follows by placing them in the two-by-two array of classes. Say the row class is common. Increase its fractional position $r_i$ slightly. If it is at $2/3$, every active column has $s_j\le q_j/v_j<1/2$. Thus all active columns have the same class and their position can be increased instead. Exchange the wings if the common class is a column. Either move decreases every active ratio. The finitely many smaller ratios remain below the old maximum for a small enough move, a contradiction.

It remains to consider active cells $(i,j)$ and $(k,l)$ of opposite classes on both sides. Write

```math
x=\frac{p_i}{p_i+p_k},\qquad z=\frac{q_l}{q_j+q_l}.
```

By the four-cell identity, the mass of these two active cells alone gives

```math
x(1-z)+(1-x)z<1/3.
```

The expression is a convex combination of $x$ and $1-x$. Interchange the two cells if necessary to get $x<1/3$. Then the expression is increasing in $x$ when $z<1/2$, and $z\ge1/2$ would give at least $1/2$. Thus $z<1/3$ too. In particular $p_k>2p_i$ and $q_j>2q_l$.

Since $p_k/u_k\ge1-x$ and $q_j/v_j\ge1-z$, the active-cell constraints imply

```math
r_i<\frac1{3(1-z)}<\frac12,\qquad s_l<\frac1{3(1-x)}<\frac12.
```

Call these two classes small and the complementary classes large, according to their fractional positions. No cell with two large classes can be active. Indeed

```math
(1-r_i)(1-s_l)>
\left(1-\frac1{3(1-z)}\right)\left(1-\frac1{3(1-x)}\right)
=\frac13+\frac{1-3(x+z-2xz)}{9(1-x)(1-z)}>\frac13 .
```

Every opposite pair of active cells therefore has one small row with a large column and one large row with a small column. For any such pair the preceding argument gives the same orientation, since each wing has only one fractional position below $1/2$.

Increase the small row position by $\lambda h$ and the small column position by $h$ for small $h>0$. On a small-row, large-column active cell $(i,j)$, the derivative of its product $p_iq_j$ at $h=0$ is positive if $\lambda>b p_i/(a q_j)$. On a large-row, small-column active cell $(k,l)$ we need $\lambda<b p_k/(a q_l)$. Every lower bound is strictly below every upper bound by $p_k>2p_i$ and $q_j>2q_l$ for that pair. Choose a common $\lambda$. A cell with two small classes gains automatically. This move stays in the allowed square and decreases all active ratios. The contradiction proves the claim.

## Why the rate cannot be raised in this class

Write $B$ for always negative, $G$ for always positive, and $E_j$ for negative only at setting $j$. Draw one pair of lists from the following shared law. Bob's label names that pair.

| Lists | Probability of each |
|---|---:|
| $(B,B)$ | $1/9$ |
| $(E_0,G),(E_1,G),(G,E_0),(G,E_1)$ | $2/9$ |

At every setting pair both negative probabilities are $1/3$ and the joint negative probability is $1/9$. Thus the observed outer signs are independent. For any retained label, all four potential signs are forced in any classical model, since each wing's answer is certain at each setting and the label is independent of the settings.

In a bilocal fit write the priors in order $(B,E_0,E_1,G)$ as $(r,1-r,1-r,1+r)/3$ and $(s,1-s,1-s,1+s)/3$. The three distinct requirements on their products give

```math
rs\ge\eta,\qquad (1-r)(1+s)\ge2\eta,\qquad (1+r)(1-s)\ge2\eta.
```

Adding the last two gives $1-rs\ge2\eta$, so $\eta\le1/3$. Equality is attained by $r=s=1/\sqrt3$. This is a sharp result for shared-local tables with independent visible outcomes. It supplies no independent quantum preparation of that example.

## Constructing the priors on rational data

Given a rational shared list law, fix Alice's parameter first. Each constraint on Charlie is a lower or upper bound on a single number. The bounds have the form $v/p_i$ plus a constant, with a possible minus sign. Each lower bound must be at most each upper bound. Include the interval ends. Clearing the positive $p_i$ gives polynomials of degree at most two in Alice's parameter. The feasible set in the closed middle third is nonempty by the proof. Its first point is a boundary or a root of a nonzero polynomial in this list. Try these points and take the largest lower bound for Charlie. The zero-width case uses the midpoint construction directly.

Run `python3 -IBS third.py` here. The [exact check](third.py) uses rational arithmetic and square roots to construct the independent priors. It verifies every probability for the five-label example, relabelings, deterministic controls and mixtures, including the independent erasures. The proof covers real probabilities.

These are implications for complete tables of matched trials. They supply no physical calibration of a source or clock and no experimental closure of PC-011629.
