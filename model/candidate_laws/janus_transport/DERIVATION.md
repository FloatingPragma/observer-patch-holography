# What can survive a sharp comparison?

[Janus Transport](README.md) keeps a second table of responses at a home. Janus is the reference candidate. This is a calculation of the representations of the new rule. The final law remains open.

## 1 · Assumptions of the classification

A **sector** is the set of preparations certain to give the same signed direction on an immediate repeat. Start with a finite complex trace description. Require all of the following.

1. For each native unit vector $p$ there is an orthogonal projector $P_p$ and $P_{-p}=I-P_p$. The probabilities of a request $q$ from *every* density in the $p$ sector are $(1+w\,p\cdot q)/2$ for decision $w=\pm1$. The first sign splits each probability equally.
2. Each sector admits a full two-level response to a separate late question. This includes preparations with different responses in one certainty sector. For classification in the least dimension allow all densities in that sector.
3. An ordinary sharp operation preserves every density in its own certainty sector, with no additional disturbance on resolving the first sign. Its operation is completely positive, acts on the same space and has effect $P_e/2$ for signed output $e=wq$ and each first sign.

These are stronger than the [one-question comparison](../janus_balance/DERIVATION.md). They are hypotheses for a finite representation. They do not follow from the opening experiment. In particular a home that can prepare two opposite labels need not be able to prepare the entire sector. Initial writing of the label and the destructive late probe are separate operations.

## 2a · Minimum and two possibilities

Both complementary sectors need dimension at least two. Dimension four suffices. First, equality for all densities gives

$$
P_p P_q P_p=\frac{1+p\cdot q}{2}P_p.
$$

Put $A_p=2P_p-I$. Taking both diagonal blocks in the splitting at $p$ gives $A_p A_q+A_q A_p=2(p\cdot q)I$. Off-diagonal blocks of the anticommutator vanish. Thus $(\sum a_p A_p)^2=|\sum a_p p|^2 I$ for real coefficients. Every linear relation among the vectors holds among the operators by self-adjointness. Three orthogonal directions in the span give three anticommuting involutions.

In dimension four, diagonalize the first as $\operatorname{diag}(I_2,-I_2)$. The second is off diagonal with a unitary upper block. Change the lower basis to make that block the identity. The third upper block is unitary and skew Hermitian. Diagonalize it by the same basis change in both halves. Its eigenvalues are two choices of $\pm i$. Up to a common reversal of orientation they agree or differ. The two cases have different multiplicities of the two eigenvalues of the product of the three involutions.

For an individual recorded outcome, each operator $K$ in a Kraus sum kills the orthogonal complement of $P_e$, by positivity and the effect. Applying the sum to every pure state in $P_e$ requires each $K$ to map every vector of that sector into its own span. Applying it to sums fixes a common scalar. Therefore the operation is $\rho\mapsto P_e\rho P_e/2$. Merely requiring a repeatable **sign** would permit extra operations within the sector.

Use $\sigma_p=p\cdot\sigma$ with the Pauli matrices. In the equal case take $A_p=\sigma_p\otimes I_2$. Projection changes the first factor and leaves the second response fixed. In the mixed case take

$$
A_p=\begin{pmatrix}0&\sigma_p\\\sigma_p&0\end{pmatrix},\qquad
V_p=\frac{1}{\sqrt2}\binom{I_2}{\sigma_p},\qquad P_p=V_p V_p^\dagger .
$$

Indeed $V_p^\dagger V_p=I_2$. With $c=p\cdot e$, the overlap is

$$
V_e^\dagger V_p=\tfrac12(I_2+\sigma_e\sigma_p)
=\tfrac12\big[(1+c)I_2-i(p\times e)\cdot\sigma\big].
$$

Its squared norm on every unit vector is $(1+c)/2$. For $c>-1$, division by the square root gives the spinor for the shortest rotation from $p$ to $e$. On a vector of responses $r$ the rotation acts as

$$
R_{p,e}r=r+2(p\cdot r)e-
\frac{(p+e)\cdot r}{1+c}(p+e).
$$

This also follows by reflecting first in the plane normal to $p$, then in the plane normal to $p+e$. The excluded antipode has zero probability. [The executable rule](law.py) uses these scalar comparisons on six contrasts. Its inner product is half their ordinary dot product by $U^\top U=2I$ for the [six directions](../janus_balance/DERIVATION.md).

A common identification of the late probe in each sector is part of both comparisons. Changing those identifications can change an open path. On a closed path, a fixed change of basis at its base conjugates the product, preserving the rotation angle. A stored classical history can compute the same comparisons. Agreement alone cannot establish that the memory uses a physical qubit.

## 2b · All decisions can be used

Write $F$ for the registration of the current nominal direction $p$ at the home. Ask for $Fq$. For nonparallel $p,q$, let $H$ be the half turn about the normal to their plane. On a negative decision, $F$ changes to $FH$. The rotation to $-q$ about that normal has signed angle $\arccos(p\cdot q)-\pi$. Thus

$$
R_{p,-q}=H R_{p,q},\qquad R_{Fp,Fe}=F R_{p,e} F^{-1}.
$$

Inductively an initial response $F_0r$ becomes $F R_{\rm path}r$ for **every** decision string. Only subsequent requests and the scoring frame use the registration. The code never applies a compensating turn to the stored response. All 15 half turns permute the native ports. [Tests](test_transport.py) compare the action computed by projecting onto the plane with an independent match of the two oriented neighbour rings.

For fixed memory at the same final question, remove the initial registration. The mean is then $\sum_D \Pr(D)\,u_1\cdot D u_7$. Start at $D=I$. At each edge keep $D$ with probability $(1+p\cdot q)/2$ and replace it by $DH$ otherwise. [The certificate](certificate.py) sums those weights exactly. With a fixed final question in the opening frame, the mean instead stays $u_1\cdot u_7$.

### Why there are exactly ten returns

At each native port the five near neighbours project onto five equally spaced tangent rays. Their antipodes interleave to give a regular decagon. For a nontrivial shortest edge, its rotation takes the tangent toward the destination to the negative of the tangent back to the origin. Both belong to the respective decagons. A proper rotation sending one such ray to another and the first normal to the second sends the entire first decagon to the second. Repeats act as the identity. Every closed path therefore gives an integral number of tenth turns.

A single oriented face realizes a generator. For vertices $i,j,k$, three applications of the displayed formula give transverse cosine $(5\,u_j\cdot R_{\rm face}u_j-1)/4=(1+\sqrt5)/4$. The certificate verifies this on all 60 choices of oriented face and base using the positive ring order. Reversal inverts the turn. For the chosen face the projected rays toward 1 and 7 differ by two tenth turns. Reading the mark initially along 1 at detector 7 after $k$ circuits gives

$$
\frac15+\frac45\cos((2\mp k)\pi/5).
$$

The sign of the turn relative to the detector follows from the one-circuit response. Ten distinct orientations are separable by the six contrasts, even when one detector gives the same answer distribution for two of them. A separate counter could remember whole cycles. The retained response by itself aliases them. This bound concerns ordinary shortest turns on the native port set, with the readout frame returned to its starting sector.
