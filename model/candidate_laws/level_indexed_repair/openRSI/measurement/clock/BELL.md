# A public Bell measurement from two private books?

**2a and 2b · The frequencies can be reproduced.** Use the same buyers, independent preparations and local receipt ordinals as in the [one-bit experiment](JOINT.md). Here the detector may read both sets of private first receipts before reporting one of four labels. The best isotropic Bell contrast is **3/8**. In a two-qubit reconstruction that contrast requires an entangled effect and fixes the **relative** complex orientation. A classical operation on the private books realizes it exactly. It would be a mistake to infer entanglement in the repair process from these frequencies alone.

## What to ask

For $u=(Z,L-R,M-N)$ rotate the [calibrated coordinates](RANGE.md) to $s=(u_1,(u_2+u_3)/\sqrt6,(u_2-u_3)/\sqrt6)=(z,a,b)$. Use $t$ for the other buyer. For each diagonal rotation $R$ with signs $+++,+--,-+-,--+$ ask for probability

$$
 p_R(s,t)=\tfrac14(1-Vs^\top Rt).
$$

Require this on **every** independent pair of mixtures, with no knowledge of the enrollment label. Write $w_v$ for the mass difference between positive and negative initial products at split $v$. In order $2,5,6,1,7$,

$$
 8w=(z+\sqrt6a,z-\sqrt6a,z+\sqrt6b,z-\sqrt6b,4z).
$$

**Upper bound.** The [affine hull proof](RANGE.md#why-even-a-long-sequence-has-this-limit) applies separately to each input. The six unsigned averages span the split hyperplane and their signed differences span three directions. A bounded program on independent draws from each unknown mixture has polynomial frequencies, so equality with the target extends to the product of the two affine hulls. In particular the distribution with half positive at split 2, half negative at split 5 and uniform orientations is a legal instruction pool in this hull. Its vector is $(0,4/\sqrt6,0)$, **outside** the qubit preparation set. Nonnegativity on two such inputs for the first label forces $V\le3/8$. The argument also works if both draw counts are reported and every count-and-label probability is separately affine. Apply positivity at each finite count. The corresponding bilinear coefficients are absolutely summable by interpolation on a finite spanning set of enrolled inputs. Dropping unbounded counts removes this argument.

## A detector attaining the bound on one write per buyer

Use the matrix in the stated split order

$$
 G=\begin{pmatrix}
 1&-1&1&1&0\\-1&1&1&1&0\\1&1&1&-1&0\\1&1&-1&1&0\\0&0&0&0&1
 \end{pmatrix}.
$$

On the second instruction implement $R=\operatorname{diag}(r_z,r_a,r_b)$ by multiplying its product by $r_z$, swapping splits 2 and 5 when $r_a\ne r_z$ and swapping 6 and 1 when $r_b\ne r_z$. Call the resulting permutation $\pi_R$. Direct substitution gives $w(s)^\top G w(t)=3s^\top t/8$ and the signed permutation takes $w(t)$ to $w(Rt)$.

For private inputs $(v,\sigma),(v',\sigma')$ with initial sign products $\sigma,\sigma'$, allocate

$$
 1-\sigma\sigma'r_z G_{v,\pi_R(v')}
$$

of four slots to label $R$. The four nonnegative counts sum to four on **each pair of instructions**. Take the slot indexed by the first two orientation bits of the first instruction. At each fixed split and product these bits occur equally often. The four labels therefore have exactly the requested frequencies. Reusing a ticket can fail sharply. For the binary test below identical tickets give no hits at all, against $5/16$ on independent copies of the same positive pole.

## A sharp distinction in the inferred quantum instrument

In fixed two-qubit coordinates the product inputs span the Hermitian matrices, so they determine the effect

$$
 E_R=\tfrac14\left(I-V\sum_i r_i\sigma_i\otimes\sigma_i\right),
$$

where $\sigma_i$ now denotes a Pauli matrix. In a common orientation the eigenvalues are $17/32$ once and $5/32$ three times at $V=3/8$. The four effects sum to identity. Reflecting just one local frame amounts up to a unitary to partial transpose, giving a negative eigenvalue $-1/32$. Thus neither a separable effect nor a pair of oppositely oriented qubit descriptions suffices. Simultaneous conjugation remains free. This inference assumes a single qubit per input, with no hidden orientation sectors.

**An observable witness.** For the identity label, average over axes Z, L, R, M, N with weights $(1,2,2,2,2)/9$. Their second moment is $I_3/3$. At each axis average over both signs of the first pole, taking the second pole at equal or opposite sign. Write the resulting two label frequencies as $S,O$. Here they are $5/32,11/32$. By expanding the two ensembles in Pauli matrices, $2O-S$ is the expectation on the singlet and $2S-O$ the expectation on a maximally entangled vector after partial transpose. The latter must be nonnegative for any sum of positive product effects. In particular the separable contrast is at most $1/3$.

**Attainment at $1/3$.** With the same axis weights A reports its actual signed answer $c$ on axis $n$. On B use a *local* private comparison giving the four labels with probabilities $(1-c\, n^\top Rt)/4$. To implement it on a single ticket, take the four transformed products at setting $n$ from the signed permutations above. Give each label one slot minus $c$ times that product and choose by B's orientation. These four counts again sum to four. Conditional on $c,n$ each local label is a valid qubit effect. Averaging the correlations over axes gives $V=1/3$. This protocol allows B a balanced private instrument. The claim of attainability does not require that a single straight public inquiry at B implement it.

**A binary control.** Take just the identity label's slot count, now out of two, using one fair orientation bit. The probability is twice $p_I$. All single-input mixture tests still pass. But the two witness values are now $17/16$ and $-1/16$. Neither complex orientation permits a positive two-qubit effect bounded by identity. This shows why the detector domain has to be tested alongside the state calibration. A conclusion about a four-label instrument does not automatically apply to another binary instrument that reads the same books.

The same witness bounds uniform errors per label from below by $1/96$ for separable four-label measurements, and by $1/48$ for the binary control against either two-qubit orientation. A probability error $\eta$ moves either witness by at most $3\eta$. Reducing the contrast to $1/3$ attains both bounds in their respective classes (for the binary control use the valid doubled identity effect at that contrast in the common orientation).

[Replay](joint.py) with `python3 -IBS joint.py`. The calculation uses actual local receipts and counts products of independent censuses. The private communication and the decision rules are supplied. A different test is needed to establish physical independence, isolation and entangled relay measurements on the reference law.
