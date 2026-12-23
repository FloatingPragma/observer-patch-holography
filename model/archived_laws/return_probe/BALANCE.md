# Which sets of comparisons can the instrument make?

The three sharp answers in the [first detector](PLAN.md) leave a larger question. Can one physical comparison give two disjoint answers for any two effects whose sum is allowed? This is the [refinement premise](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L117-L152) of the finite event theorem.

**2a · Observer measurements.** With the following additional real filters, the ideal instrument can. The finite settings generate a dense family when exact algebraic controls are allowed. The claim concerns the last public result on the chosen pentagon at fixed preparation. The controller discards attempts, branch choices, input labels and the old provisional fifth word. The scorer can verify the preparation from the four earlier deliveries. This proof excludes additional public channels. It does not show how the law builds the filters or realizes sharp updates. The final law remains open.

## A rule in real three-dimensional probe coordinates

The coordinates describe the proposal hardware, with no spatial interpretation. In each branch choose three orthonormal directions $x,y,z$, a bias $0\le d\le1$ and a transverse gain $c\ge0$ with $c^2+d^2=1$. Put

$$
 b=dz,\qquad M=c(xx^\top-yy^\top)+zz^\top.
$$

A setting is a finite lottery with positive weights $w_i$ summing to one. Impose two balance conditions on the hardware before choosing the preparation.

$$
 \sum_i w_i b_i=0,\qquad \sum_i w_i M_i=I/3 .
$$

Draw a branch. With probability $d$ require agreement of the first filter $u$ with $z$ by the two-ball rule. Otherwise require a fresh fair bit to be positive. On failure retry the entire lottery. On passage choose a fresh two-ball winner $r$ along $v$. Require its sign at $v$ to equal the sign of

$$
 u\cdot(Mr)+b\cdot r .
$$

This is an affine threshold at the first filter driven by a stretched and reflected probe. It requires a projection comparison with an offset. An ordinary binary sign reader alone does not supply that comparison. On disagreement retry. On success write the branch's declared answer. Several branches may give the same answer.

## Why the normalization follows from the circuit

The first test passes with probability $(1+b\cdot u)/2$. The second compares $v$ with the direction $Mu+b$. Its norm is $1+b\cdot u$ by expanding in the branch frame. If this vanishes, the first test never passes. Thus the joint probability of success given the branch is

$$
 H_i(u,v)=\frac{1+b_i\cdot(u+v)+u^\top M_i v}{4}.
$$

The [projected crossing identity](../return_vote/A3.md) supplies both equalities. Balance gives the success probability $(3+u\cdot v)/12$, independent of the setting and at least $1/6$. Retrying holds the filters fixed. It gives answer probabilities by summing $w_i H_i$ over the appropriate branches and dividing by this common success probability. No table of the 144 preparations occurs in the hardware.

## Which questions does this give?

Only now use the [symmetric representation](../return_vote/QUANTUM.md). Take the frame to be right handed by changing the sign of $x$ if needed. In its spin basis with north pole $z$, let

$$
 |f_i\rangle=\sqrt{(1+d)/2}\,|00\rangle+\sqrt{(1-d)/2}\,|11\rangle.
$$

Expanding the outer product in Pauli matrices gives the two local vectors $b_i$ and the correlation matrix $M_i$. The product preparation has overlap probability $H_i$ with this ray. Balance is exactly $\sum_i w_i |f_i\rangle\langle f_i|=\Pi_{\rm sym}/3$, by the Pauli expansion of the swap. Each answer therefore has effect $3\sum_{i\text{ in answer}}w_i |f_i\rangle\langle f_i|$ on the symmetric subspace. Its probability is the trace against the normalized symmetric projection of the product. This proves implementation independence on the preparations and their mixtures.

Conversely, every unit symmetric two-spin vector has a complex symmetric coefficient matrix. To see the required factorization, let $A h=F\bar h$ for this matrix $F$. Then $A^2=FF^\dagger$ is positive. Each positive eigenspace with eigenvalue $\lambda^2$ is invariant under $A$, and $A/\lambda$ there is an antiunitary involution. Indeed its norm identity follows by conjugating $A^2 h=\lambda^2 h$ and using $F^T=F$. Take a real orthonormal basis of its fixed space. The real and imaginary parts with respect to the involution span the complex space, and inner products of fixed vectors are real. Adjoin a basis of the kernel on which $A$ vanishes. The resulting unitary $U$ gives $F=U\,\mathrm{diag}(\lambda_1,\lambda_2)U^T$. Order the singular values decreasingly. Their squared sum is one. Up to an irrelevant phase the common spin basis change induces an ordinary proper rotation of the probe frame. Choose $d=\lambda_1^2-\lambda_2^2$ and $c=2\lambda_1\lambda_2$.

For any allowed effects $E,F$ with $E+F\le I$, decompose $E,F,I-E-F$ separately into positive multiples of rays. Assign each ray its frame as above and weight one third of its eigenvalue. The weights sum to one and satisfy both balances by construction. The three answers give disjoint events for $E$ and $F$ in one experiment. There are at most nine branches. This establishes the ideal real-setting version of the refinement premise. The matrices specify the question in this converse. They do not specify an input-dependent answer rule.

## Finite descriptions

Real settings cannot all have finite names. Approximate the three square roots of the effects by matrices $T_j$ with rational real and imaginary parts, with stacked operator error at most $\delta<1$. Stack them as $T$. Since the exact stack is an isometry, every singular value of $T$ lies in $[1-\delta,1+\delta]$. Its polar isometry $V=T(T^\dagger T)^{-1/2}$ satisfies $\|V-T\|\le\delta$. Hence each effect $V_j^\dagger V_j$ has error at most $4\delta$ in operator norm by the product difference bound. These effects sum exactly to the identity. All their entries, eigenbases, frames and weights can be chosen algebraic, using the same real fixed-space construction. Thus finite algebraic settings suffice for density with a uniform probability error. Density alone does not prove the exact real-setting hypothesis in Lean.

## A test beyond the first polarizer

Before executing, take the three frames $(x,y,z),(y,x,-z),(x,z,-y)$ with equal branch probabilities. Give the first two $d=3/5,c=4/5$ and the third $d=0,c=1$. The sum of the three matrices is $I$. Fix $z$ at port 0 and $x$ along the transverse part of port 1, with $y=z\times x$. As a control exchange $x$ and $y$ and reverse one transverse sign. Use all 12 corners on 512 new 20-home bookings from 23126001 through 23126512. Require identical four-word preparation under the ordinary detector and both settings. Compare the two conditional forecasts on the new words in each arm. Require a likelihood factor of 1,000 in each direction and reject any impossible answer, changed preparation or disagreement across authors, recipients or reversed processing order. The two special inputs alone have the same probabilities across the settings. Keep all outcomes. These runs test a particular intermediate bias. They cannot establish availability of continuous controls.
