# Which phase description is forced?

**2a and 2b · Scope.** On the [three-receipt experiment](README.md) an additional enrollment rules out a model that fits all five sharp comparisons using only commuting alternatives for the two transverse directions. This inference assumes a positive matrix representation with the same state for indistinguishable mixtures. The observed counts and the following equivalences can be checked without this assumption.

## What can reach the readers?

Allow arbitrary exterior control after preparation, with the same funding rules and no access to the 39 private stations’ books, no extra input about the preparation and no reuse of the hidden ticket. The earlier [first-payment argument](../../README.md#why-even-later-exterior-tests-cannot-retrieve-the-missing-bit) applies separately to each facing pair. Before any pair pays, only its two masks can transmit an unknown sign. The helpers end at mask 7 with unchanged hands and balances across the alternatives. No order-dependent page is made. The first issue of either member to its partner erases that partner’s independent mask from subsequent service.

Every exterior inquiry therefore uses at most one sign per pair, possibly adaptively. For a fixed choice $s$, the product on a ticket with split number $v$ and initial product $z_0$ is $z_0(-1)^{s\cdot v}$, with the dot product of three bits modulo two. All four sign triples of the resulting parity occur equally often. Any two of the three queried signs are independent fair signs. The first two replies can select the last question without learning which preparation was used. Thus every exterior event on these enrollments reduces to choosing a context with preparation-independent probabilities and processing the product. In particular, mixing either pole of any preparation equally gives uniform triples in every context and indistinguishable exterior records. [Exact check](check.py)

## The two trines

Use $Z,L,R,M,N$ also for the signed observables of contexts 0,1,2,4,7. A positive matrix description here means density matrices, affine mixtures, effects between zero and identity with trace probabilities, and the same density $\Omega$ for the equal antipodal mixtures. Work on its support. For a sharp axis $A$ the two certain answers imply
$$
A^2=I,\qquad [\Omega,A]=0,\qquad \rho_{A,\pm}=\Omega(I\pm A).
$$
Indeed the two preparations occupy the two extremal eigenspaces and their average has full support there. Each signed mean on a positive pole is therefore $\operatorname{tr}(\Omega AB)$ for the chosen detector $B$.

The [measured table](README.md) gives −1/2 between distinct members of either triple $(Z,L,R)$ or $(Z,M,N)$, and 1/4 between the two transverse pairs. As in the [first proof](../PROOF.md), the squared norm of each triple’s sum is zero, so
$$
L+R=M+N=-Z,\qquad X=(L-R)/\sqrt3,\quad Y=(M-N)/\sqrt3.
$$
Each of $X,Y$ squares to identity and anticommutes with $Z$. The three directions are orthonormal in the real inner product $\mathrm{Re}\,\operatorname{tr}(\Omega A^\dagger B)$. This alone gives **only** a vanishing mean of $C=(XY+YX)/2$.

For example set $Z=\sigma_z\otimes I$, $X=\sigma_x\otimes I$, $Y=\sigma_x\otimes\operatorname{diag}(1,-1)$ and $\Omega=I/4$. These real matrices reproduce the five sharp rows even though $X$ and $Y$ commute. One half of the mixture reads the same direction twice, the other half reverses it.

## One additional preparation decides

The [source](device.py) enrolls sixteen tickets for T. At splits 1,2,5,6,7 the positive initial product has counts 2,5,0,0,3 and the negative product has counts 0,0,4,1,1. Include the four orientations of each ticket. Reverse the product for the opposite pole. These weights were chosen for this test. T requires no additional physical detector.

The signed T means of $(Z,L,R,M,N)$ are $(1/4,1/4,-1/2,5/8,-7/8)$. For the two preparations write
$$
\rho_{T,\pm}=\Omega^{1/2}(I\pm B)\Omega^{1/2},\qquad -I\le B\le I .
$$
Such a contraction exists because the average is $\Omega$. Since each of the three directions commutes with $\Omega$ and has zero mean, the components of $B$ along $(Z,X,Y)$ are exactly
$$
(1/4,\sqrt3/4,\sqrt3/2).
$$
Their squared lengths sum to one. The full squared norm cannot exceed one. Equality forces $B=D=Z/4+\sqrt3 X/4+\sqrt3 Y/2$ and $\operatorname{tr}[\Omega(I-B^2)]=0$. Faithfulness gives $B^2=I$. But $D^2=I+3C/4$, so **$XY+YX=0$ on the entire support**.

There is a numerical check on the rival. The measured score $\langle Z+L-R+2M-2N\rangle_T/4$ is 1. If $X,Y$ commute then $C$ has eigenvalues ±1 with equal weight. The score is at most $\operatorname{tr}(\Omega |D|)=(\sqrt7+1)/4$, about 0.9114, since $B$ is a contraction and $D$ commutes with $\Omega$. No joint measurement of incompatible settings is used.

## Existence and limits

Three Pauli matrices realize the table. Use the indicated projection of each preparation on the three directions, the negative vector for its antipode, and effects with signed observables $0,Z/2,Z/2$ for contexts 3,5,6. The [checker](check.py) verifies all eight means and unit lengths including T and its turn. The exterior reduction above supplies the other effects by classical processing. This realizes exactly the specified mixtures. The real algebra has a central complex structure $XYZ$ squaring to $-I$. A doubled real description remains possible. The data alone leave a choice of complex orientation.

On the measured coordinates the operation is $(z,x,y)\mapsto(z,-y,x)$. Conjugation by $(I-XY)/\sqrt2$ implements it on the indicated algebra. The proof concerns these coordinates. No action on unmeasured degrees of freedom or on a state after detection has been inferred.

**Control on extending the result.** Isolate just the tickets of L with split 7, and enroll their antipodes separately. Their balanced pool still gives uniform triples. But the isolated signed means $(-1,1,1)$ on $(Z,L,R)$ violate $Z+L+R=0$. The model cannot cover even this postselection with the same equivalence premise. A classical apparatus that keeps the private preparations distinct explains every ticket. A physical derivation of which ensembles observers can prepare remains essential.
