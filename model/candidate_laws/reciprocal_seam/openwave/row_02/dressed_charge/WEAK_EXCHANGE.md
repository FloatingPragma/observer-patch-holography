# Can A recover both orientation signs from B through one charged contact?

**Yes on either even line with a coherent direction control.** Five settings of the same contact suffice. On a successful transfer the whole four-dimensional amplitude is preserved, including correlations with a reference at B. On the lower odd line the same experiment transmits two different strengths. No pure stationary singlet of price 3 makes the uniform twelve-direction transfer scalar on that odd line.

[Instrument and counters](weak_exchange.py) · [Exact and numerical checks](test_weak_exchange.py) · [Weak charge and selectors](WEAK_ORBITAL.md) · [Orientation signs](ORBITAL_BALANCE.md#which-observer-keeps-the-orientation)

## What do A and B exchange?

Use replicas of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, footprint 79044661257994. H 1553752688 keeps its upper from the strict repair, heralding a lower at A 1553752664 with probability ½ over both collars. A routes the lower to port 8. B 1553752667 receives at port $x=10$. These coherent counters are simulated on the booked replica. The archive supplies the booking.

A and B agree on port labels. Write $\bar i$ for the antipode of $i$. Both use the same stored UL singlet with amplitude $(u_j-u_i)/\sqrt{24}$ for U at $i$, L at $j$, with

$$
u=\sqrt{3/5}\left(e_x+e_{\bar x}-\mathbf1/6\right).
$$

This unit vector has adjacency eigenvalue $-1$. The singlet is stationary at price 3 under the ordinary thirty exchanges with unit gain. The choice is independent of the input. B starts with this store. After the launch from A to B, A loads a matching store from a parked reservoir. The exterior compensation, reservoirs, work of preparation, selectors and direction register are supplied. Hold the other contacts, faces and further repairs fixed.

For each presented direction $i$ use the first proper permutation sending it to the mouth in each registered chart. Act on all stocks, exchange across the physical bridge once, then undo the permutations. The permutations can be composed of internal edge transpositions since the chamber is connected. They leave the bridge field alone. Supply coherent control of both permutations with equal branch phases and no record of the chosen direction. Use only B's permutation for the launch. The output selection retains a common uniform direction flag.

The launch sends a lower into a vacancy, writing $+3$ electric thirds on AB. On return A must gain a lower without losing an upper, B must recover the UL store and A must pass the charged selector. Only lower into vacancy can do this. It restores the field to zero in every successful direction. H keeps the same upper throughout. Relative to the store the increment has charge $-e$ and hypercharge $-1/2$. The full ULL word has charge $-2e$. The two lowers have no distinguishing tags.

## How can the direction disappear?

Use unordered pair amplitudes $w_{ij}=w_{ji}$, with zero diagonal, zero row sums and norm counting each pair once. In the 660 ULL words with U at $i$ and L at $j<k$, use the isometry

$$
 w\longmapsto Zw/\sqrt{66},\qquad (Zw)_{i;j,k}=2w_{jk}-w_{ij}-w_{ik}.
$$

Apply the [weak doublet and all-pair selector 22](WEAK_ORBITAL.md#how-to-isolate-the-lines), the four-dimensional proper rotation type and inversion $\delta=\pm1$. Let $C_\delta$ be 30 times this rotation and inversion projector on pairs. Write $D=2K_{\rm pair}-10I$ for the ordinary edge exchange sum $K=\sum_e(I-S_e)/2$ on pairs. The integer tests give $C_\delta^2=30C_\delta$, zero row sums, $Z^\dagger ZC_\delta=66C_\delta$, traces 240 and 0 for $C_\delta$ and $DC_\delta$, and $D^2C_\delta=dC_\delta$, with $d=2$ even and $10$ odd. Thus each projector

$$
 P=\frac{C_\delta+sDC_\delta/\sqrt d}{60},\qquad s=\pm1
$$

has rank four and price $5+s\sqrt d/2$. Select one known line at both ends.

Let $b_i$ insert a lower at direction $i$ of the store, retaining the amplitude cost of vacancy. Put $f_i=PZ^\dagger b_i/\sqrt{66}$ and $X=(f_i)$. For any such store the two minority placements give opposite singlet signs. Their contraction with $Z$ gives $3\sum_{k\ne i}w_{ik}(11\overline u_k+\overline u_i)$ before normalization, so

$$
 X^\dagger w=\sqrt{11/16}\,w\overline u\quad (Pw=w).
$$

The adjoint removes a lower and recovers the original store. For $r$ directions in $R$, uniform input and uniform output each contribute $1/\sqrt r$. The accepted operator from B to A is

$$
 T_R=\frac{1}{r}\sum_{i\in R}f_i f_i^\dagger .
$$

Write $N$ for the five neighbours of $x$ in cyclic order. For the chosen store $f_x=f_{\bar x}=0$ since a fifth turn has no fixed vector on type four. Also $f_{\bar i}=\delta f_i$. For $i\in N$ put $J_i=e_{\{x,i\}}+\delta e_{\{x,\bar i\}}$. The contraction yields $X_N=\sqrt{33/80}\,PJ$. Set $L=10I-2\mathbf1\mathbf1^T$ on these five directions and $B=R_5+R_5^{-1}-R_5^2-R_5^{-2}$ for a single cyclic step $R_5$. Integer multiplication at all twelve poles gives

$$
 J^TC_\delta J=L,\qquad J^TDC_+J=L,\qquad J^TDC_-J=-14 B.
$$

On an even line the five columns therefore form a regular simplex,

$$
 X_N^\dagger X_N=\frac{\lambda_s}{2}(I-\mathbf1\mathbf1^T/5),\qquad
 \lambda_s=\frac{11}{80}(1+s/\sqrt2).
$$

It follows that $T_{12}=\lambda_s I/12$ and $T_N=\lambda_s I/10$. Divide by the square root of the success probability to obtain the identity in both cases. This preserves the [two sign algebras](test_orbital_algebra.py) in the agreed chart. The amplitudes differ between lines.

Five is minimal for this store and this matched sum. The Hilbert-Schmidt Gram matrix of the five outer products has diagonal 16 and off-diagonal 1 up to a common factor. They are independent. Scalar transfer requires equal total weight on each active antipodal pair. Among all 4095 nonempty subsets, the numbers giving nonzero scalar transfer at sizes 5, 6, 7, 10, 11 and 12 are respectively 32, 64, 32, 1, 2 and 1. Dropping one neighbour leaves rank four with a factor five spread in amplitudes. Replacing the store by a normalized difference of two other axes spoils the twelve-way equality too.

## Why the odd line behaves differently

On the nonconstant fifth-turn modes $B$ has eigenvalues $\tau\sqrt5$ with $\tau=\pm1$, each twice. The sign $\tau$ is the product of the slow and fast signs. For the same store $T_{12}$ has eigenvalues $\mu_{s,\tau}/12$ and $T_N$ has $\mu_{s,\tau}/10$, where

$$
 \mu_{s,\tau}=\frac{11}{80}\left(1-s\,\frac{7\tau}{5\sqrt2}\right).
$$

Either product sector carries a two-dimensional amplitude exactly after normalization. A superposition across both sectors is distorted. A fifth turn cycles the neighbours while preserving both sectors. Each active direction therefore contributes the same trace $\mu_{s,\tau}/5$ to a given sector. Those traces are unequal between sectors for every active direction. No subset or nonnegative weighting can give nonzero scalar transfer with this store.

A change of the common pure store alone cannot fix the odd twelve-way sum. At price 3 a stationary UL singlet has the form above with any antipodally even, zero-sum unit $u$, possibly complex. Indeed the [antisymmetric spectrum](WEAK_ORBITAL.md#what-survives-delivery) has no two nonuniform prices summing to 3. Let $Y=X^\dagger$, $R_u w=w\overline u$ and $A_0$ be the port adjacency. The image of $Y$ is odd, where $Q_\pm=(I\pm A_0/\sqrt5)/2$ each have rank three. The tests evaluate the bilinear contractions on a basis of all five store modes. For unit $u$ they give

$$
 \operatorname{tr}(R_u C_- R_u^\dagger)=48,\qquad
 \operatorname{tr}(A_0 R_u D C_- R_u^\dagger)=-336
$$

with the other two contractions zero. Hence

$$
 \operatorname{tr}(Y^\dagger Q_\pm Y)=\frac{11}{40}\left(1\mp s\,\frac{7\sqrt2}{10}\right).
$$

The larger share exceeds three quarters of the total. If $Y^\dagger Y$ were scalar on four dimensions, each positive summand would be bounded by that scalar times a rank-three projector. This rules out scalar transfer for this sweep. Unequal stores and other direction controls lie outside the exclusion.

## What readings distinguish transfer from a labelled mixture?

B prepares four orthonormal zero-sum contrasts $V$ on its five neighbours, entangled equally with four retained reference labels. Launching with uniform output gives $X_N V/\sqrt5$ on an even line. The probability of a vacant port is $1-1/12-|u_i|^2=0.9$ for each neighbour. The total load probability given H is $\lambda_s/10$, including vacancy and all selectors. The code uses neighbours 0, 2, 6, 7, 11 and contrasts proportional to $(1,\ldots,1,-j,0,\ldots)$ with $j$ leading ones for $j=1,\ldots,4$.

A compares its received label in the normalized launch basis with B's reference. An independent bank uses the real Hadamard basis on both. The basis choices follow acceptance. The two agreement projectors commute and their product selects the maximally entangled vector. Thus fidelity is at least the sum of agreement probabilities minus one. A vector of Schmidt rank at most three has squared overlap at most $3/4$ by Cauchy-Schwarz, and the same bound holds for mixtures.

| Even line | Directions | Return given load | Complete per attempt | Arrivals by basis | 99% fidelity floor |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lower | 12 | 0.0000112632 | 0.0000000226800 | 99269, 99710 | 0.9843 |
| Lower | 5 | 0.0000162190 | 0.0000000326592 | 143505, 143896 | 0.9869 |
| Upper | 12 | 0.0003826170 | 0.00000449053 | 19747015, 19747446 | 0.9988 |
| Upper | 5 | 0.0005509685 | 0.00000646636 | 28434910, 28428961 | 0.9990 |

Complete probability includes the half-rate herald, loading and squared return amplitude. Use seed 79044661258007 and $2^{42}$ simulated attempts per bank. Each bank records totals after the herald, vacancy, load and arrival, then all sixteen label counts. For each agreement rate conditional on $n$ arrivals use radius $\sqrt{\log(2048/0.01)/(2n)}+10^{-10}$ for simultaneous 99% sampling coverage over at most 1024 binary tests. Calibration errors are outside this bound.

With four neighbours, Hadamard agreement falls to about 0.842. Copying the five-way direction to an unread marker replaces the sum by separate rank-one alternatives $f_i f_i^\dagger/5$. A changed law dephases all 660 receiving words at A after undoing the permutations and before line selection. This preserves the stock alphabet, routing and port symmetries. Each changed channel breaks entanglement. Both yield agreement below 0.71 in each basis.

The comparison certifies the complete controlled instrument. Its coherent controller couples both stations. A passive single exchange, an electron family tag, fermionic exchange and an absolute energy per load each require separate evidence.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_exchange"
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_exchange.py
```
