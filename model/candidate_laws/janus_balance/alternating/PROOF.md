# Why do the two directions need different updates?

**For a two-level response the two directions are forced by four two-sign tests and one axial calibration.** The conclusion assumes exact equality on a spanning set of preparations and final questions. It is an instrument identification within that class. It does not force the apparatus on OPH.

[Experiment](README.md) · [Service](law.py) · [Algebra and channel checks](test_alternating.py) · [Earlier conditional table](../STEERING.md)

Experimental variant of Janus Balance. Janus is the reference candidate and the final law is unknown. This calculation concerns the local instrument behind OPH-03 and OPH-05.

## 2a · What the two signs must preserve

Use the [contrast coordinates](../RETURN.md) $(a,v)$, with $a$ the weight and $v$ the weighted vector of sharp means in the three-dimensional span. A legal response has $a\ge |v|$. The six entries use the inner product of arrays divided by two. Require a linear unnormalized rule so mixtures are respected.

For $i=\pm1$ write

$$
H_i=\begin{pmatrix}1&i M^*\\ i M&T\end{pmatrix},\qquad
T^*=T,\quad TM=M,\quad T^2=(1-d)I+MM^*,\quad d=M^*M .
$$

Here $*$ is the adjoint, $i$ is a real sign and $H_i/2$ gives the proposed probabilities and normalized [conditional replies](../STEERING.md) with the sign convention of the [return experiment](../RETURN.md). Both maps preserve the cone, and $H_{-i}H_i=(1-d)I$. For input $u_0$ the two output rays are $u_5,-u_7$ with masses $(1\pm g)/2$, where $g=1/\sqrt5$.

**The problem with using this inference as a local physical operation.** Along $M$, $T$ has eigenvalue one. On its orthogonal plane it is a scaled reflection. Indeed $T^2$ there is $(1-d)I$, and $Tu_0$ is outside the plane spanned by $M,u_0$. To see this last fact put $P=(1+g)/2$, $Q=(1-g)/2$. The vectors $M=Pu_5+Qu_7$ and $Tu_0=Pu_5-Qu_7$ are independent and $u_0,u_5,u_7$ span the space.

Factor $H_i$ into a positive filter followed by this reflection. The filter keeps its first row and column, replacing $T$ by the positive square root of $T^2$. In qubit coordinates put the axis of $M$ along the diagonal. The filter on matrices is $X\mapsto K_i X K_i^*$ with $K_i$ diagonal and entries $\sqrt{1+i\sqrt d},\sqrt{1-i\sqrt d}$. Direct multiplication gives these intensities and the transverse factor $\sqrt{1-d}$. A proper rotation of the output is a unitary conjugation. A reflection is transposition up to proper rotations. Transposition on one member of a normalized maximally correlated pair gives half the swap, negative on the antisymmetric vector. The filter is invertible with a completely positive inverse, so it cannot make that operation completely positive. This concern arises when using the response as a **local update** in a system admitting such a joint input. Inferring one conditional table from another requires no such physical operation.

## 2a · Determining the repair

Let $A_i/2,B_j/2$ be completely positive branches for the first and second answers on the same qubit response. Require

1. the original sign weights on every input,
2. the two calibrated output rays for $A_i$ on $u_0$,
3. $B_jA_i=H_jH_i$ for all signs, including intensities.

The third condition is a matrix equality, stronger than the finite sample in the experiment. Native inputs and final native questions span its domain and range. The two opposite-sign products make every branch invertible with a positive inverse. Rearrangement gives

$$
A_iH_i^{-1}=B_j^{-1}H_j=C
$$

independently of either sign. Then $C$ preserves the cone in both directions. Its first row is $(1,0)$ by equality of the sign weights. On the unit-weight ball it is therefore an affine bijection. It fixes the unique centre and acts by an orthogonal matrix. It must reverse orientation, otherwise the first branch still has the transposition problem. Its spatial part fixes $u_5$ and $u_7$ separately by the axial calibration. Hence it is exactly the reflection $S$ in their plane, extended by fixing intensity.

The resulting maps

$$
A_i=S H_i,\qquad B_i=H_i S
$$

satisfy all three requirements. $S$ fixes $M$, both spatial factors have positive orientation, and both are a positive filter followed by a proper rotation. The sign branches sum to a trace-preserving map after dividing by two. Their products telescope at every even length from the designated first direction. Starting from the reverse direction conjugates the even product by $S$, which leaves it unchanged because the even products consist of boosts along $M$ and scalar factors. A single identical update in both directions cannot work. For input 1 and a minus sign the two predictions on 10 are $2/5+g$ and $-g$ respectively.

This result does not assume the detector actually has a freely available entangled reference. The [checks](test_alternating.py) construct the two by two matrix representation from the real Gram table. For each sign they find the uncorrected branch has a negative Choi eigenvalue $-\sqrt{1-d}/2$. Both corrected branches have eigenvalues $1,0,0,0$ in the unnormalized Choi convention. A successful detector on this domain leaves the existence of independent composite preparations open.

## 1 · Computing with the comparisons

The [service](law.py) uses the Gram table of native signs. It does not look up $T$, the joint hypothesis, a target face mean or a complex matrix. Subtract the projection on $M$ from $u_0$ and $Pu_5-Qu_7$, giving $E,F$ respectively. On the transverse plane the forward spatial operation must be the oriented similarity taking $E$ to $F$. Its action is

$$
v\mapsto \frac{(E\cdot F)v+F(E\cdot v)-E(F\cdot v)}{E\cdot E}.
$$

Reverse the final two terms' signs on the return. Restore the unchanged component along $M$. This gives $ST$ and $TS$ respectively. Add $iM$ and divide by $1+iM\cdot v$ after reading sign $i$ on a unit-weight input. Mixtures use the corresponding branch weights. The individual probabilities follow from [native private signs](../SIGN_CHANNEL.md) with rational randomization. Arithmetic and a rule for carrying a signed count are part of the design.

Since successive opposite outcomes cancel, the count suffices with the initial signed port and direction. In the native alphabet $S$ exchanges 0 with 1, 2 with 3, 8 with 10 and 9 with 11. It fixes the four other ports. A reflection here is a relation between inference tables. Neither corrected branch implements the bare reflection alone. The count bounds of [the return calculation](../RETURN.md) apply after permuting these questions, with opposite input handled by reversing all signs. No arithmetic precision limit follows from the count of comparisons.

## 2b · Why one static choice per observer fails

Could every home instead pick one fixed frame, so that each contact acts by a proper map? For a raw orientation-reversing update each pair of frame determinants would have to be opposite. Every pentagon must therefore contain a failed contact. On the 20-home chart each contact lies on two pentagons and at least six contacts fail. On 80 homes no two pentagons share an edge and at least twelve contacts fail. The [certificate](handedness.py) reconstructs the cycles and exhibits a choice attaining each bound, six of thirty and twelve of 120. It tests one static choice per home for these particular maps.

The experiment alternates directions on disjoint contacts. Extending it to a path across different neighbours requires identifying which report continues and which orientation leaves each junction. The two-home proof supplies neither that routing nor a joint quantum field. A direction of transfer or a signed count is not a proper clock.
