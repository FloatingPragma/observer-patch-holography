# Can removing the two endpoint prices reveal one propagation law for the spin?

**The measured response still needs eight independent matrices on the spin launch.** Even after allowing arbitrary prices within each selected endpoint, the data exclude one scalar propagation function times a fixed transfer matrix. They also exclude two orbital channels with a common spin spectator and fixed input and output mixing. The result concerns the joined apparatus. Work at the physical contacts, electric forces and spin-dependent motion inside the route can all contribute.

[Integer certificate and clock banks](weak_resolvent.py) · [Independent inversions, charge and controls](test_weak_resolvent.py) · [Spin delivery](WEAK_POLARIZATION.md) · [Local work and current](WEAK_RESPONSE.md)

## Two ends and one phase standard

Use new replicas on `20261203-electric-seams-v1/level202-r7904`, booking 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 and T 1553752644 keep the [three contacts each](WEAK_POLARIZATION.md#which-observer-keeps-which-record), all 792,540 words, 74 exchanges and the sharp electric preparation. Call the open generator $H$ after subtracting the initial field constant. Park magnetic advance and repairs. Use unit exchange gain on the matched neutral clocks.

At R take the four-dimensional lower angular line with uniform D at T. At T take the same line with uniform D at R, including the complete signed displacement of the field. All other moving slots are then vacant. Both placements have closed price $E_0=5-\sqrt{10}/2$ in this convention. In each chart use the real orthonormal columns $v,J_xv,J_yv,J_xJ_yv$ from the [charge probes](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t). Supply phase-matched preparation of the two ends, using [complete routed exchange](WEAK_TRANSFER.md#what-r-and-t-operate) with other terms parked to make the opposite placement. The sharp fluxes and the absence of an intermediate path record matter. Count after these preparations. The controls and timing precision are supplied.

For columns $a,b$ chosen from these eight, prepare a control with equal amplitudes for holding $a$ closed and releasing $b$. Choose a wait $t$ independently with density $\gamma e^{-\gamma t}$, $\gamma=1/8$ in inverse exchange exposures. Give the release arm phase $(E-E_0)t$ against the hold. After the wait the relative overlap entering the pointer is
$$
 e^{iEt}\langle a|e^{-itH}|b\rangle .
$$
Read X and Y signs of the pointer on separate copies. All misses count. Their means give the real and imaginary parts of the matrix
$$
 B(E)=i\gamma G(z),\qquad G(z)=P(z-H)^{-1}P,\qquad z=E+i\gamma,
$$
by integrating the exponential wait. Here $P=P_R+P_T$ projects onto the two endpoint lines. Inverses on this space use all eight columns. The scan uses $E=2.4,2.6,\ldots,5.4$ in the same energy units. The real symmetric generator makes $B$ complex symmetric, so the upper triangle suffices. The simulation samples the integrated binary laws directly. The wait distribution has finite mean eight with no hard cutoff.

## Which part of the price cancels?

Let $D=I-P$, including every other configuration at the two ends. Take the inverse of the measured eight by eight matrix, then read the four by four block
$$
 K(z)=-i\gamma[B(E)^{-1}]_{TR}
      =P_T H D(z-DHD)^{-1}D H P_R .
$$

Indeed $G^{-1}=zP-PHP-PHD(z-DHD)^{-1}DHP$ by eliminating the $D$ component. A single exchange cannot take the entire launch to the target, so $P_T H P_R=0$. Adding any two terms supported separately within $P_R$ and $P_T$ changes only the diagonal blocks of the inverse. The same cancellation holds for additive local terms in those blocks that depend on $z$ wherever the inverses exist.

This subtraction removes arbitrary mixing and price shifts **confined to the selected endpoint spaces**. It leaves the coupling to other words intact. An actual port can change $DHP$ and $DHD$. In particular the [switch variance](WEAK_SWITCH.md), split triples, double recoil and changed electric bills in transit can affect this measurement. Holding only the two accepted placements at equal prices does not remove these effects.

Let $A$ be the four by two coefficient matrix of the [reference and spin launch](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t), with $A^\dagger A=I/2$. Multiply $K$ on the right by $A$, keeping both reference columns coherent. The response on this launch is reconstructed by linearity from the calibrated matrix readings. Stack the eight complex entries of $K(z)A$ into a row for each frequency. The rank across rows counts how many fixed matrices are needed with arbitrary scalar frequency coefficients. This rank differs from the number of components arriving at one wait.

A single scalar propagation function with fixed couplers would give rank at most one. More generally, suppose the spin is a spectator between fixed input and output maps, with arbitrary two by two orbital response $F(z)$. Even allowing nonunitary maps $L,R'$ and a fixed spin rotation absorbed into them,
$$
 K(z)A=L[I_2\otimes F(z)]R'A
$$
has span at most four, one matrix per entry of $F$. This test leaves room for more internal channels, energy-dependent couplers and spin forces with a common mass.

## Resolving the eighth direction

The table gives estimates from simulated pointer counts. The raw column is the combined Frobenius norm of the sixteen $B_{TR}$ blocks. The last singular value and its simultaneous error allowance refer to the stack after inversion and applying $A$. All three numbers use a multiplier of $10^{-9}$.

| Setting | Raw norm | Eighth singular value | Error allowance | Directions resolved |
|---|---:|---:|---:|---:|
| Original | 819.06 | 69.22 | 19.10 | 8 |
| Opposite endpoint shifts | 804.25 | 69.28 | 23.58 | 8 |
| Location copied | .17 | .053 | 19.10 | 0 |
| Electric pricing parked | 3512.66 | .069 | 19.01 | 3 |

* Add $\gamma J$ on the released arm alone, with $J=P_R-P_T$. The simulation predicts the altered pointer laws by $B'=(B^{-1}+iJ)^{-1}$ and draws fresh samples. This is a supplied perturbation confined to the accepted lines. The raw norms differ by more than their combined error of $7.20\cdot10^{-9}$. The corrected stack norms are $1.43424$ and $1.43420$ in millionths with errors below .020 and .024 respectively. The exact invariance follows from the block inverse. The altered bank tests the decoder using that same identity.
* Copying the initial placement into an unread register destroys the cross quadratures. Only the two diagonal blocks survive. This tests a missing phase reference.
* Park the electric price while preserving the writes. A local reflection fixing R port 0 interchanges ports 8 and 2 and their two leaves. The [reflection argument](WEAK_POLARIZATION.md#what-rules-out-a-single-classical-report) confines the response to the two even columns on each side. In addition the proper R to T map $(8,3,0,11,5,9,10,6,2,4,7,1)$ in image order, inverse on return, reverses the exchange graph when the relay order is reversed and the leaves paired. In these matched charts the cross block is symmetric by end exchange and transpose reciprocity. Symmetric two by two complex matrices span only three dimensions. The third measured singular value is $1.9268\cdot10^{-6}$ with error below $1.91\cdot10^{-8}$. This control reaches its ceiling.

The eighth active singular value is small. A combined matrix error large enough to cover it would leave the lower rank hypotheses tied at that precision. The scan was chosen after numerical exploration.

## Exact test of the full response

In the [integer angular chart](WEAK_POLARIZATION.md#do-all-four-directions-arrive), use the four columns for $(0,1,j)$ with $2\le j\le5$. Include the uniform D with coefficient one on each of its twelve placements. Call the resulting two endpoint charts $X,Y$. For $h=168H$, form
$$
 C_k=Y^\top h(Dh)^{k-1} X .
$$
These are the Laurent coefficients of the cross response for $h$ at infinity, up to fixed invertible chart factors. The direct term $C_1$ is zero. Each further power inserts the orthogonal projection $D$. To remove one end subtract $X(X^\top X)^{-1}X^\top$ applied to the current column, and likewise for $Y$.

In the reduction $\sqrt{10}\mapsto162$ modulo 1009, both Gram determinants are 405. The denominators are therefore invertible. Flatten $C_{45},\ldots,C_{60}$ in row order into a square table. Its determinant is **690 modulo 1009**. It follows that the original sixteen coefficients are independent. If the response on the scanning line belonged to a smaller fixed matrix space, a nonzero linear functional would annihilate that rational function there, hence also all its Laurent coefficients. Thus the response spans the entire four by four matrix space. Since $A$ has two independent columns, the map $M\mapsto MA$ is onto the four by two space. The full span on the spin launch is exactly eight. This argument concerns the family over frequencies. The separate counts test the specified sixteen settings.

There are at least **44 distinct interior prices** in the cross response. Indeed in this reduction the moments through $C_{44}$ vanish and the first diagonal entry of $C_{45}$ is 701. The scalar Hankel matrix of $(C_{2+i+j})_{11}$ with $0\le i,j\le43$ is invertible by reversing the columns. Every distinct eigenvalue of $DhD$ on the complement contributes at most one outer product to this table by spectral resolution. These prices concern intermediate propagation with both endpoint lines removed. They need not be resolved peaks of the full open generator.

## Why a static phase does not measure momentum here

Let $Q$ be the [sum of the four downstream excess negatives](WEAK_RESPONSE.md#two-readings-at-the-same-four-cuts). It is zero at launch and four on receipt. Giving each forward transfer a phase $\phi$ per negative and reversing the phase on reverse transfers conjugates $H$ by $e^{i\phi Q}$. This follows on each word from the tree cuts. All poles are unchanged and $K$ simply acquires $e^{4i\phi}$. A curvature of those poles with static phase is identically zero for any inertia. An impulse between waits is a different experiment. This scan measures no independently calibrated mechanical momentum and assigns no free inverse mass.

## Accuracy and replay

Each scan uses $N=2^{74}$ prepared starts per sign measurement, in blocks of $2^{60}$. Keep the positive counts for real and imaginary quadratures in upper-triangle order. The negatives are $N$ minus the stored counts. For each of the 3456 proportions in a scan take
$\epsilon=\sqrt{\log(8192/.01)/(2N)}+10^{-14}$.
The union bound gives simultaneous sampling coverage above 99% per scan conditional on the calculated probabilities. The binary signs give at most $2\epsilon$ per component and $16\sqrt2\,\epsilon$ in operator norm for each eight by eight matrix.

Add the simulation allowance to give an operator error $d$. For the smallest measured singular value $s$ require $s>d$, otherwise report unresolved. The inverse identity then bounds the error of $K$ by $\gamma d/[s(s-d)]$. Since $\|A\|_F=1$, this bounds the Euclidean error in one row. The root sum of squares over the sixteen rows bounds the error of every singular value and the Frobenius norm. Count only singular values above that radius.

For the calculation set $h'=(H-12I)/15$, whose spectrum lies in $[-1,1]$ by the [release bounds](WEAK_POLARIZATION.md#reproduction-and-precision). With $w=(z-12)/15$ choose $d_0=\sqrt{w^2-1}$ so $|q|=|w-d_0|<1$. Sum the endpoint blocks of
$$
 B=\frac{i\gamma}{15d_0}\left[I+2\sum_{k\ge1} q^k T_k(h')\right] .
$$
The double-angle identities give orders $2k$ and $2k+1$ by inner products of consecutive Chebyshev columns. After order 3270 the tail is bounded by $2\gamma |q|^{3271}/(15|d_0|(1-|q|))<1.32\cdot10^{-13}$. Add a floating point allowance of $10^{-11}$. For the detuned control multiply the allowance by $2(1+\|\widehat B'\|)$ using the maximum computed shifted norm. This follows by differencing the two transformations $B'=(B^{-1}+iJ)^{-1}$, using $\|J\|=1$ and the exact $\|B'\|\le1$. Include a further $10^{-14}$ for arithmetic. These are ideal calibrated simulations. Timing or phase drift and deviations from the sharp preparation require separate error budgets.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_resolvent` for the certificate. Add `--measure` or `--park` for the slower simulated banks with seeds 79044661258124 and 79044661258125. [Independent tests](test_weak_resolvent.py) compare the inversion to a direct solve on the complement, check a single spin-independent channel, reject a blind reader and verify every charge cut.
