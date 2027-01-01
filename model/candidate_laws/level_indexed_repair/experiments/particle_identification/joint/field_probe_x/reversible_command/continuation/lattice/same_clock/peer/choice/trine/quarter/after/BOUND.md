# The price of predicting both late choices

**2a · Finite implication for the [junction](README.md).** Keep the first two signs and predict the product by $d=-ab$. Give Z and M equal weight on separate copies. Let $S$ be the fraction of correct forecasts. In a finite positive matrix model with the assumptions below, any input density $\rho$ must obey

$$
\operatorname{tr}(\Pi_K\rho)\le 4(1-S).
$$

$K$ is the support of the calibrated mixture and $\Pi_K$ its orthogonal projection. For instance a score of 99% permits at most 4% of the density on that support, assuming exact calibration. The exchange scores 100%.

## What is assumed

1. Use positive density matrices and effects, affine mixing and trace probabilities. For the direct preparations require the three equal mixtures of opposite poles Z, M and N to have one density $\Omega$. This is the [earlier equivalence premise](../PROOF.md#the-two-trines) on the stated exterior protocol. The direct controls here use the new late Z and M choices themselves, and the original N setting. They recover the earlier table. No equivalence for the exchanged input is assumed.
2. Use these same measurement operations after changing the input. The first two signs are recorded **before** the controller asks the last question. For every possible input the same effects $R_c$ must describe this earlier record $c=(a,b)$ in either experiment. The last choice has equal weight independent of the input and prefix. Laboratory enumeration implements this average. No independence of $c$ from the input is required.

On $K=\operatorname{supp}\Omega$ let Z,M,N denote the signed observables compressed to this space. Each is sharp since the two opposite preparations give certain results and their supports together span $K$. The positive pole for Z is $\Omega(I+Z)$, and likewise for M,N. The three cross means on positive poles are $-1/2$ and each balanced mean vanishes. Thus $\operatorname{tr}\Omega(Z+M+N)^2=0$. Faithfulness on $K$ gives

$$
Z+M=-N,\qquad (Z+M)^2=I_K .
$$

For a state confined to $K$, even allowing an arbitrary state for each prefix, the best average probability of a sign $d$ fixed before the choice is therefore $1/2+\|Z+M\|/4=3/4$. The next argument covers arbitrary extensions of the space, including coherence across the boundary of $K$.

## Why a perfect score requires leaving the support

Write $F_{q,c,s}$ for the joint effect of prefix $c$ and product $s$ in question $q$. It sums over $s$ to $R_c$. For $k\in K$,

$$
F_{q,c,s}k=R_c P_{q,s}k,\qquad P_{q,s}=(I_K+s q)/2 .
$$

Indeed on the opposite eigenspace of $q$, the probability of $s$ is zero, so positivity kills each contributing effect there. On its own eigenspace only the $s$ effect contributes to $R_c$.

Put $L_c=(F_{Z,c,-d}+F_{M,c,-d})/2$ and $B_c=I_K/2-d(Z+M)/4$. Then $L_c k=R_c B_c k$ and $I_K/4\le B_c\le3I_K/4$. The compression $Q_c=\Pi_K R_c|_K$ commutes with $B_c$ because $Q_c B_c$ is self-adjoint. For any vector $x$, expand the nonnegative quadratic form of $L_c$ on $x-B_c^{-1}k$ to get

$$
\langle x,L_c x\rangle\ge
2\operatorname{Re}\langle x,R_c k\rangle-\langle k,Q_c B_c^{-1}k\rangle
\ge 2\operatorname{Re}\langle x,R_c k\rangle-4\langle k,Q_c k\rangle .
$$

Sum over prefixes and take $k=\Pi_K x/4$. This gives $\sum_c L_c\ge\Pi_K/4$. Taking the trace against $\rho$ proves the claim. At perfect success the input has zero overlap with $K$.

## Two checks on interpretation

**One extra level suffices for these junction records.** On the calibrated qubit draw a fair pair $a,b$ and use the usual signed projectors for the product. On a third orthogonal level still draw a fair pair, then always return $-ab$. These block diagonal effects reproduce the direct and exchanged distributions of the first two signs and the product for Z and M. The third payload is 7 on this extra level. For the direct settings a positive third sign means mask 3 for Z or 5 for M. The junction’s other entries follow from its fixed contact order and unions. The extra level represents a possible apparatus memory. This construction concerns these junction records alone.

**Why the date of choice matters.** If only the frequencies of the first two letters had to agree, use a qubit and a flag. Prepare the direct poles with flag $|0\rangle$. First ask the selected sharp question for sign $s$, measure the flag in the X basis for sign $t$, then report a fair $a$ and $b=-ast$. Direct letters are uniform and independent of $s$. On the maximally mixed qubit with flag $|+\rangle$, the letters are still uniform, $s=-ab$ is certain, and half the density lies on the direct support. This construction chooses the question before making the letters. Its prefix effects depend on the choice. It cannot describe a genuinely earlier record in this protocol.

A changed detector, failure of the common direct mixture premise or a classical model of the private instructions remains possible. The bound compares operational descriptions on a specified domain. It does not assign a new physical particle or an energy to the extra level.
