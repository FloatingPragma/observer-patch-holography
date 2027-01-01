# Can the phase clock take two identical smaller steps?

**2a · A bound in the observer's probabilities.** Suppose a single step acts on the measured coordinates, fixes the Z reading and can be repeated without consulting any further record. Could two of those steps give the [observed quarter turn](../../README.md)? With the [balanced measurements](EFFECTS.md) at the intermediate step, at least one of eight positive fractions must miss by **3/16 or more**. The result uses no time outside the measurements.

## Why an intervening clock reading matters

First ask if one can keep a separate clock reading while measuring a sharp sign. If the **whole joint record** is balanced on the six pools, every joint effect is positive. The effects for each value of the sharp sign sum to a rank-one projection. Each summand must vanish on its kernel, so the extra reading just samples a distribution conditional on that sign. If the extra reading also has the same marginal when jointly measured with another sharp sign along a different axis, its effects are diagonal in both bases. They are scalar matrices. Such a reading cannot by itself distinguish the enrolled preparations. This restricts the proposed use of a clock as a phase detector. It still permits counting events.

## A test on eight fractions

Use coordinates $(Z,X,Y)$ of the [earlier calibration](../../PROOF.md). For a fair sign measured in direction $(z,x,y)$, the complete balanced range obeys

$$
|x|+|y|\le\sqrt3/2.
$$

This follows by inspecting the corners in the [effect calculation](EFFECTS.md#which-directions-the-gate-adds). For a biased binary observable the bound can only shrink. The directions of L,R have $z=-1/2$ and $x=\pm\sqrt3/2$. Those of M,N have the same z and $y=\pm\sqrt3/2$.

Assume a common linear map on observables fixes identity and Z. This is the action on questions induced by an affine evolution on the calibrated states. Both steps must use it, and the intermediate questions must be balanced. Write its transverse block as

$$B=\begin{pmatrix}a&b\\c&d\end{pmatrix}.$$

Applying the bound to L and M gives $|a|+|c|\le1$ and $|b|+|d|\le1$. Since neither identity nor Z acquires a transverse part, the block after two steps is $B^2$. Consequently

$$
|(B^2)_{12}-(B^2)_{21}|=|(a+d)(b-c)|\le1.
$$

The two absolute factors sum to at most two. Let $p(J|I)$ be the positive frequency of J on positive input I after the operation. Form

$$
C_1=[p(M|L)-p(M|R)-p(N|L)+p(N|R)]/2,
$$
$$
C_2=[p(L|N)-p(L|M)-p(R|N)+p(R|M)]/2.
$$

The opposite transverse signs cancel bias and Z, so $C_1+C_2=3[(B^2)_{12}-(B^2)_{21}]/4$. The junction records give $C_1=C_2=3/4$ on all three mounts. The two-step bound is $3/4$ on their **sum**. An error at most e on each probability can move the sum by at most $4e$, proving the claim. The [reader](body.py) checks all eight fractions from the original turns.

This bound is sharp on the measured coordinates. Mix the identity and quarter turn equally at each step, independently. Their two-step average keeps Z and halves the transverse quarter-turn response. It misses each tested fraction by 3/16. This is a comparison of maps on the calibrated table. No physical implementation of two calls on one signal is assumed.

The result excludes a stationary half step on this closed description. It leaves distinct operations, a larger record space, a phase change during the intervention or a different intermediate measurement domain open. In particular a continuous modular evolution requires a justified larger domain if it is to give this quarter turn while keeping the stated hypotheses.
