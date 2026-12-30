# Can the paid turns give the triplet and the pair?

**Yes as a calculation on histories. The final survey alone loses both.** Two disjoint pairs reconstruct all 120 labels of a lifted frame from their own receipts. On functions of those labels, keep the slowest nonconstant modes under the twelve turns in each sign sector. Refer them to the first harmonic of one turn. This gives exactly three even and two odd modes. The same operation on each port then gives all twelve matrices of the [five-level code](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L532), up to a change of basis and axis conventions.

The [books](books.json.gz) come from level-indexed repair v0.1. The final law remains open. The frame convention, the choice to keep both signs, the frequency selection and the pulse readout are supplied. The law has yet to select this response on matter. [Exact calculation](harmonics.py) · [Test of a smaller memory](TICKETS.md)

## 2a · What the two pairs know

Use the [605-command runs](README.md) on the complete Level 1 sphere and Level 202 collars 4 and 5. All changes of survey answer identify the command except 0 to 1. In that case the first pair receives (1,2) between surveys for A and (2,1) for B. The second receives (4,0) and (0,4). Using this calibration each pair recovers the full word before the checker looks at the programme.

Multiply the [two lifts](COVER.md) in execution order, taking the negative of the second to agree with the new memory test. Starting at the identity, the prefixes visit all 120 elements of the group $F$. Both pairs compute the same label at every prefix. These are functions of ordered receipts. The central sign $z=-I$ never changes the ordinary survey answer. We use the twelve conjugates of the order-five lift of A for the [ports](FRAME.md). They contain their inverses, and their squares form the other twelve fifth turns.

## 2b · A rule with no prescribed dimensions

Let $R_p f(g)=f(gp)$ and $L_p f(g)=f(p^{-1}g)$ on complex functions of the frame. Use equal weight on the frames. A real pair of quadratures suffices for a complex reading. Let $T=\sum_p R_p$ over the twelve ports. This is self-adjoint. For unit readings the total squared change $\sum_p\|R_p f-f\|^2$ is $24-2\langle f,Tf\rangle$. Find its minimum separately among nonconstant modes orthogonal to constants with $R_z=+1$ and with $R_z=-1$. Keep the whole minimizing space in each case.

| Reading | Largest eigenvalue of $T$ in that space | Dimension | After the reference |
| --- | ---: | ---: | ---: |
| Even, excluding constants | $4\varphi$ | 9 | 3 |
| Odd | $6(\varphi-1)$ | 4 | 2 |

Here $\varphi=(1+\sqrt5)/2$. The reference keeps $L_A f=\zeta f$ with $\zeta=\exp(2\pi i/5)$. It compares the five possible starting frames on a cycle. Left shifts commute with every right shift. The choice of A among the twelve is immaterial by conjugacy. Minimizing without keeping the signs separately would give only the triplet after this reference.

### Exact check

There is a second description of the same selection. Sum the orthogonal projections onto frequencies $2$ and $-2$ of each $R_p$ to obtain $D$. Write $T_2=\sum_p R_{p^2}$. The finite Fourier sum gives

$$5D=24I-2\varphi T+2(\varphi-1)T_2.$$

The [checker](harmonics.py) multiplies the following polynomial using integer pairs for $a+b\varphi$. It verifies $(5D)K=0$ on the regular action.

$$K=\prod_{r\in\{20,24,30,40,60\}}(I-5D/r).$$

Thus $K$ projects onto the common absence of both second harmonics. It is the identity on the kernel of $D$, which by positivity is the intersection of the individual kernels. For $J$ the mean over the group, the same computation gives

$$T\big((I+R_z)K/2-J\big)=4\varphi\big((I+R_z)K/2-J\big),\qquad
T(I-R_z)K=6(\varphi-1)(I-R_z)K.$$

On $I-K$, the polynomial with roots $0,2,-3,4-4\varphi,-6\varphi$ annihilates $T$. All five numbers lie below the two selected values. These checks use the coefficient of every group element, so they apply to all functions.

For $g=1,z,A,zA$, the traces of $K R_g$ are respectively $14,6,-1+5\varphi,3+\varphi$. Each trace is 120 times the coefficient of $g^{-1}$ in $K$. This gives even and odd dimensions 10 and 4 before removing constants. The two traces at A are $1+3\varphi$ and $2(\varphi-1)$. Left shifts have the same traces here by inversion and conjugacy. Only frequencies $0,1,-1$ survive. The last two have equal multiplicity $m$ since the turn is conjugate to its inverse. In dimension $d$ the trace is $d-2m+(\varphi-1)m$. This gives $m=3$ and $m=2$.

**Control.** Pull back any function of the last survey to the 120 labels. On every starting frame, $K$ gives each of the five answers weight exactly $1/5$. The reference removes that constant. Even a perfect final detector of the five survey answers would lose this entire signal.

## The pulse and the charge test

On the selected space let $\Pi_\pm=(I\pm R_z)/2$ and let $E_p(k)$ project onto the $\zeta^k$ eigenspace of $R_p$. The paper's convention selects **opposite frequencies** on the two blocks,

$$H_p=\Pi_+ E_p(1)-\Pi_- E_p(-1),\qquad E_p(k)=\tfrac15\sum_{j=0}^4\zeta^{-kj}R_p^j.$$

Indeed $E_{\bar p}(k)=E_p(-k)$ at the opposite port. Thus $H_p-H_{\bar p}=E_p(1)-E_p(-1)$ and the forward pulse combined with the opposite backward pulse at $2\pi/5$ gives $R_p$ on both blocks.

The relative minus sign also follows if the answer is scalar on each of the two selected lines, has trace zero and has unit strength on the triplet line. Those conditions are choices of apparatus.

Each block has one copy of each nonzero surviving frequency. Otherwise all conjugates of A would act trivially on that block. They generate $F$, and constants have been removed. The blocks are irreducible since any splitting in dimension two or three would give a one-dimensional summand. In one dimension A equals its inverse by conjugacy and has order dividing five, so that summand would be constant.

The triplet factors through the sixty rotations and has trace $\varphi$ on a port. It is the ordinary rotation representation. To see the identification, a fifth turn has eigenvalues $1,\zeta,\bar\zeta$. Nonidentity turns of orders two and three have traces $-1$ and $0$ since the rotation group is simple, the determinant is one and no nonidentity turn can act by a scalar. The doublet has determinant one by the same generator argument. Conjugation on its three traceless Hermitian matrices gives the twisted rotation, with frequencies $0,2,-2$ on the ports. Thus its axis is the twisted axis of the paper. Choosing the axis conventions of the paper gives $R_p=\exp((2\pi i/5)(L_{n_p}\oplus(-m_p\cdot\sigma)))$. Hence $H_p=P_p\oplus(-Q_p)$. Reversing the frequency exchanges antipodes.

As an independent check, the regular action contains each irreducible with multiplicity its dimension. The kernel consists of the constant, three triplets and two doublets by the dimensions above. Writing $t(g)=\mathrm{Tr}(K R_g)$, the character of one triplet plus one doublet is $(5t(g)-t(zg)-4)/12$. Applying the two Fourier sums to that character gives all 144 traces $\mathrm{Tr}(H_pH_q)$ exactly. They are 2 at equal ports, 0 at opposite ports and $4/5$ elsewhere.

**Orientation control.** The checker also evaluates $\mathrm{Tr}(H_p R_p)=\zeta-\zeta^{-1}$ at every port. On the weak block $R_p$ has generator $-m_p\cdot\sigma$, so the line of $Q_p$ has eigenvalue $\zeta^{-1}$. Using $E_p(1)$ on both blocks instead selects the opposite weak line and gives zero for this trace. That error leaves all 144 pair overlaps unchanged because it reverses every weak axis together. The checker uses integer coefficients of powers of $\zeta$ for both comparisons.

## Why the sign memory alone is too small

A classical frame register can distinguish the central sign on [24 symbols](TICKETS.md). There is a stronger requirement if **ordinary complex functions on register values** must contain the weak doublet, with transformations acting by permutations of those values. Then at least **120** values are needed.

Indeed, the doublet is faithful. Its action on the three traceless matrices is a nontrivial action of the simple rotation group, and $z$ acts as minus the identity on the doublet. Evaluation at any register value where the doublet is visible gives a nonzero covector fixed by the stabilizer of that value. A determinant-one unitary in dimension two fixing a nonzero covector is the identity. The stabilizer is therefore trivial, so the orbit has size 120. The regular action just used attains the bound. This rules out a readout of that kind on the forty cosets as well. It leaves open a detector carrying its own phases.

## What the group fixes

Summing the twelve pulses gives $(4,4,4,-6,-6)$ by irreducibility and trace. In the paper's calibration add a twisted tilt to one twelfth of that sum. The tilt adds $+1/2$ and $-1/2$ on the two weak directions and zero on colour. The charge spectrum is then $(1/3,1/3,1/3,0,-1)$. The choice of axis and charge unit is an input.

With arbitrary continuous pulse lengths the [group calculation](../../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L747) applies. In the map $(C,W,t)\mapsto\operatorname{diag}(t^2C,t^{-3}W)$, identity requires $C=t^{-2}I_3$, $W=t^3 I_2$ and $t^6=1$. These six choices give the quotient on this code. A full turn of charge acts by a colour centre element, so colour singlets have integral charge. Generating the 120 finite turns alone does not establish a continuous pulse response or select a global gauge group on the links between observers.

The missing comparison is a transported excitation whose independent detector readings select the odd channel and the signed pulse without reading the programme. A recorder that forgets the sign and one that keeps it give the same late surveys. Neither programme recognition nor the integer-charge implication identifies an electron, calibrates proper time or measures a rest energy.
