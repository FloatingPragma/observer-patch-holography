# Can correction keep a response on every branch?

The [phase test](LOOPS.md) on Janus Retain loses most trials. This is a calculation of what an extension would require. The [four-author comparison](../janus/BLOCK.md) tests the sign distributions in Janus, the reference candidate. Neither law has executed the coherent operation below. The final law remains open.

## 1 · What information may a public reply contain?

Suppose a preparation stores an unknown two-level response in a subspace with projector $P$. If a full reply $y$ has one linear outcome operator $K_y$, exact restoration of the entire subspace on that branch requires

$$
P K_y^\dagger K_y P=c_y P.
$$

Indeed preserving each vector up to scale forces a common scale by linearity on sums of independent vectors. This argument also applies to each refined outcome of a correcting operation and summing their squared scales gives the displayed condition. Conversely, for one known operator, $K_y P/\sqrt{c_y}$ is an isometry when $c_y>0$. Its inverse on the image recovers the response. A hidden refinement with several operators needs further checks. The sign distribution alone cannot certify the isometry.

### A minimum in a specified class

Let every slot have sharp preparations and individual weak effects $(I\pm g\,n\cdot\sigma_i)/2$ on the six native axes, with $g=1/\sqrt5$. Assume a common tensor description and require protection on every recorded branch for every choice of axis. Even allowing correlations in the answers, grouping over other slots forces $P\sigma_i^\alpha P$ to be scalar on the subspace for all three components, since the native axes span. This is the one-site erasure condition. The [three-spin noiseless subsystem](https://arxiv.org/abs/quant-ph/0210057) for collective noise has different premises. Distinguishing the slots can break its protection.

For completeness, at three slots entangle a two-dimensional code with a reference $R$ in equal weights. The scalar conditions make $R$ independent of each slot. With entropy in bits, purity and subadditivity give $1+S(A)=S(BC)\le S(B)+S(C)$ and the two cyclic inequalities. All three individual entropies must equal one and all pairs must be maximally mixed. The reduced three-slot density matrix $\rho$ then has only the identity and weight-three terms in its Pauli expansion. Complex conjugation followed by conjugation by $\sigma_y^{\otimes3}$ negates every weight-three term. This gives $I/4-\rho$, which cannot be positive since $\rho$ has two eigenvalues $1/2$. Shorter codes could be padded to three, so four slots are necessary. See [Grassl, Beth and Pellizzari](https://arxiv.org/abs/quant-ph/9610042) on one known erasure. This bound is for qubit subspace encodings with those exposed local effects.

## 2a · Which four answers are compatible?

Use the [four-qubit code](https://errorcorrectionzoo.org/c/stab_4_2_2) with even parity $Z_1 Z_2 Z_3 Z_4=+1$ and simultaneous sign flip $S=X_1 X_2 X_3 X_4=+1$. Here $X_i,Z_i$ are Pauli matrices. A basis consists of the four normalized sums of complementary even sign strings. If a response must work in every common axis, the two independent products of singlet pairs $(12)(34)$ and $(13)(24)$ span a two-dimensional subspace of this code in every common basis. Each singlet has opposite signs on either common axis. The products have positive fourfold parity for both axes. Arbitrary separate axis changes are outside this construction.

Take a fixed common basis. Require each full sign effect to be diagonal in it. Write $p(y\mid x)$ for the conditional distribution of the four reported signs at the basis string $x$. To be private on the full four-dimensional code, the average of $p(y\mid x)$ and $p(y\mid -x)$ must be a common $b_y$ for all even $x$. Conversely this suffices for scalar compression by diagonality. Taking the mean over the eight even inputs and grouping complements gives, for common contrast $c\ge0$,

$$
c=\tfrac14\,\mathbb E(x\cdot y)
\le \sum_y b_y\,\tfrac14\mathbb E_{x\ {\rm even}}|x\cdot y|\le\tfrac12 .
$$

The inner term is $1/4$ on even reports and $1/2$ on odd reports. Hence a sharp individual readout fails. The actual weak contrast fits. If the detector respects all even sign relabellings and slot permutations and uses at most eight output strings for even inputs, its support must be the odd orbit. The even orbit cannot attain $g>1/4$. The only remaining choice is the probability of one mismatch versus three. A marginal mean $g x_i$ fixes it. The resulting rule, extended by sign flips to every input, is

$$
p(y\mid x)=\tfrac18(1+g\,x\cdot y)\,\mathbf1_{\prod_i x_i y_i=-1}.
$$

It attains any contrast through $1/2$ by replacing $g$ with that contrast. Without the support and symmetry restrictions the uniqueness claim is open. The [classical tape experiment](../janus/BLOCK.md) supplies this mask before the comparisons. The [exact tests](test_protection.py) check every input and output.

## 2a · Two memories with identical early statistics

On the even input sector, for an odd report $y$ put $D_y=\tfrac12\sum_i y_i Z_i$. Its eigenvalues are $\pm1$, and $S D_y=-D_y S$. The required effect is $(I+2gD_y)/8$. Set $a,b>0$ with $a^2=(1+g)/2$, $b^2=(1-g)/2$. The numerical identity $ab=g$ follows from $5g^2=1$. Consider

$$
K_y=(aI+bD_y)/\sqrt8,\qquad U_y=aI-bD_y S .
$$

Then $K_y^\dagger K_y$ is the required effect, the eight effects sum to identity on this sector, and $U_y$ is unitary there. Since $S P=P$ one gets $U_y K_y P=P/\sqrt8$. Every outcome preserves the entire code after this correction. The indicator on the other parity sector can be implemented with even reports and the analogous square roots there. The square-root instrument and correction are proposed additional operations. No sign measurement by itself establishes them.

Here is a discriminating experiment. Let $A,B$ be the two complement sums of the patterns $++--$ and $+-+-$. Prepare $(A\pm B)/\sqrt2$. After the correction compare the second and third signs in the transverse basis by measuring $X_2 X_3$. It interchanges $A,B$, so its mean must be $\pm1$. A fair hidden application of $Z_1Z_2$ after recovery changes no early frequency and makes both means zero. The [test](test_protection.py) checks this difference. The native apparatus supplies no coherent pair preparation or transverse parity reader. Its later decision test does not perform this interference experiment.

### Why changing the noise alone cannot work

Even if the tensor interpretation is granted, asking for all the original individual **updates** is stronger than asking for all the individual effects. Suppose summing over the other answers and discarding other output slots gives, for every input, the original one-operator update $L_{i,y_i}$ on slot $i$ applied to its reduced input. This holds for the proposed individual positive square-root updates. The reduced map has Kraus span $L_{i,y_i}\otimes\langle b|$ as $b$ ranges over a basis of the other input slots.

Take any refined joint Kraus matrix $M$ with answer $y$. Contract its other output slots with any basis bra. The result is a Kraus matrix of the reduced map and lies in that span. Indeed the matrix of the channel in vectorized Kraus form is a sum of positive outer products, so each summand lies in its support. Reassembling the rows forces $M=L_{i,y_i}\otimes B$ for some matrix $B$. Applying this for every slot forces $M$ proportional to the product of the four $L_{i,y_i}$. The joint effects are therefore multiples of products of the individual binary effects. Those sixteen products are linearly independent for $g>0$. Normalization forces every multiplier to be one. The independent effects reveal the partition and violate scalar compression.

This rules out keeping four complete local instruments while correcting by changing just their random correlations. A viable extension needs a joint memory operation before it discards a distinction. Its first experimental test is the transverse parity after **every** declared answer. The ordinary sign table and even perfect privacy leave the two memories tied.
