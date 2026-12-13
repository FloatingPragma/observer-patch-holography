# Which charged line first retains both input directions?

**The original two-slot delivery first succeeds at 4.97578376 neutral exchange units. One phase on the blank lowers the threshold to 4.46974668.** This is the lowest four-dimensional line that can retain both inputs with any common blank and the same two holes. A current probe that treats both negative stocks alike gives CHSH scores above two at both thresholds. Neither comparison selects a double placement at arrival.

[Calculation and counts](weak_inventory.py) · [Independent checks](test_weak_inventory.py) · [Two input slots](WEAK_RAIL.md) · [Frequency scan with a uniform double](WEAK_COLOUR.md)

## Which preparation changes?

Keep [R = 1553752691, H = 1553752688, A = 1553752664 and the nineteen signed exchanges](WEAK_RAIL.md#two-paths-with-equal-exterior-records) on replicas of booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R sends one negative lower L and a vacancy to ports 0 and 9 at A, in coherent superposition of the two orders. The exterior changes agree link by link. The replay checks the field work of zero and 1/9 on the two preparations. These terms are outside the internal price.

At A keep the neutral blank, the alternating colour triple with one double D uniform on the other nine positions. Its price is $5-\sqrt5$. Require both ports vacant at insertion, keeping failures. **Remove the terminal uniformity requirement.** Include all $\binom{12}{3}9\cdot8=15840$ choices of the sorted colour triple, L and D, with the sign of reordering the three colours under each swap. A receives total charge $-e$, colour singlet and lower weak component. Every placement carries those same readings. Keep the four-dimensional proper rotation type. The internal price is $K=\sum_{\rm edges}(I-S)/2$ on the [matched neutral clock](WEAK_COLOUR.md#what-enters-the-clock-comparison).

## Two lower prices and one pair of copies

Call $C$ the sum of $I-S$ over all 66 pairs, $R_0$ antipodal inversion and $T$ the interchange of the L and D positions. These commute with the price. The probability columns include the initial vacancy cost for the normalized sum and difference of the two inputs. The signs in this table classify the calculation. The detector below keeps both $T$ signs together.

| Price | $C$ | $R_0$ | $T$ | Sum | Difference |
|---:|---:|---:|---:|---:|---:|
| $(11-\sqrt5)/2$ | 24 | − | + | .011020401 | 0 |
| 4.469746676 | 40 | + | + | .000262915 | 0 |
| 4.975783756 | 33 | + | + | .002947186 | .006083854 |
| 4.975783756 | 33 | + | − | .007426909 | .004731886 |

The zeros are exact. Other rates are enclosed to $3\times10^{-8}$ and prices to $10^{-9}$. For this preparation the first two prices jointly also miss the difference. At the third price the two squared singular values of the full arrival map are .01037409 and .01081574. The increase above the blank is 2.21185173 exchange units.

**Why a lower reading can be blind.** Write $J$ for the isometry placing D uniformly over the eight options at fixed colours and L. The images of $J$ and $TJ$ reduce every internal exchange. On vectors constant in L at each triple they coincide. On vectors with zero sum in L,
$$
 J^\dagger TJ=-I/8
$$
since the sum over placements distinct from L excludes just its own term. This gives two independent copies for each such line of the uniform-D problem. On the common uniform part only the colour triple matters. Its prices are sums over three distinct one-port modes [by exterior products](WEAK_COLOUR.md#what-enters-the-clock-comparison).

The [uniform-D certificate](WEAK_COLOUR.md#identify-both-lowest-lines) supplies the first and third prices in the table. The first is simple even here in the tetrahedral reduction, hence belongs to both images and is constant in L. The third is outside the three-mode sums, so it has both copies. The count below leaves no room for any more on either price. The second lies outside both images.

Fix a colour triple avoiding both ports. On input 0 the D column is uniform on the eight available positions **minus** the term with D at 9. On input 9 it lacks the term with D at 0. On the complement of both images only those two subtractions survive, and $T$ relates them. Thus any sharp $T$ sign there keeps at most one rail direction. At the second price it keeps only the sum.

At the third price write $M$ for the map to the first copy $J$ in the [uniform experiment](WEAK_RAIL.md#which-signal-survives). In the orthogonal copy $(8TJ+J)/\sqrt{63}$ the map is
$$
 -M(I+8X)/(7\sqrt{63})
$$
where $X$ interchanges the rails. Indeed contraction with $TJ$ at either input sums the seven available lower positions. The zero sum in L leaves minus the two excluded terms, giving $-M(I+X)/7$. This also verifies the increase of both squared singular values independently.

## The lowest possible signal with a common blank

On separate copies, immediately after the vacancy check and before either delivery, apply a minus phase if A finds a negative charge at 2 or 6. Compute the condition coherently and erase it. The blank contains just one negative stock, D. There is no slot record, no change of acceptance and no dependence on R's choice. The pair was chosen after exploring the calculated transfers. The operation can do work. Keep the final price and the cost of the preparation distinct.

On the second line the squared singular values become **.000420211 and .003165100**. The vacant ports have the same probabilities as before. The subtraction argument above fails because the surviving D amplitudes have both signs. The rotation exchanging ports 0 and 9 also exchanges 2 and 6, so the sum and difference continue to diagonalize the Gram matrix.

For any common preparation supported on the two holes, replacing vacancy by L on either rail and leaving all other labels unchanged gives identical projections onto the first line. At each fixed triple and D, the amplitude of the receiving vector is independent of L. This proves equality even with arbitrary reference systems in the blank. The first line cannot pass the two-input test. This establishes sharpness for the fixed insertion and rotation type. A controller allowed to write the input elsewhere could evade the argument.

## Count the whole spectrum near the threshold

Use the [tetrahedral reduction](WEAK_ORBITAL.md#can-a-lower-line-pass-the-two-type-tests). It retains one vector per angular four and all fully invariant vectors. Add the sum of the sixty proper turns to $2K$ to shift just the fully invariant price by 60. The signed tetrahedral orbits have size twelve. $T$ pairs the 1,320 orbit columns without fixed points. Take their sums and differences. The resulting two integer matrices $h$ have dimension 660 each. The calculation checks their lifts in the full signed space.

For each threshold $a/b$ count negative directions of $Q^\top(bh-aI)Q$. Choose $Q$ by rounding an orthogonal eigenbasis times $2^{19}$. The rest of the count uses integers. Every resulting matrix is strictly diagonally dominant. Varying its off-diagonal entries uniformly down to zero cannot cross singularity. Hence $Q$ is invertible and the diagonal signs give the exact inertia by congruence. The absolute row and column sums of $Q$ are at most $30\cdot2^{19}$. The absolute row sums of $h$ are at most 104. Thus $(30\cdot2^{19})^2(100\cdot104+997)<2^{63}$ also bounds all partial sums.

| $2K$ below | 8.7 | 8.8 | 9 | 9.97 |
|---|---:|---:|---:|---:|
| Positive $T$ | 0 | 1 | 2 | 3 |
| Negative $T$ | 0 | 0 | 0 | 1 |

Round each candidate vector at scale $2^{44}$ and its twice-price at scale $10^{11}$. Check the relative residual below $10^{-10}$ by squared integer norms. Each enclosing interval contains one eigenvalue of its block. The separation from every other eigenvalue exceeds .018, so the normalized vector misses the corresponding line by sine below $10^{-10}/.018$. The same residual check for $R_0$ and $C$ establishes the tabulated integers since both commute with $h$ and the [all-pair spectrum is integral](WEAK_MINIMUM.md#remove-the-inventory-restriction). In permutation notation the $C=24,33,40$ sectors here are $(10,1,1),(9,2,1),(8,3,1)$ respectively. The other shape at 40, $(7,5)$, cannot contain an alternating triple by restriction to three positions.

To recover each four-column projector, sum the sixty rotated rank-one projectors and divide by fifteen by irreducibility. The operator error is below $4\cdot10^{-10}/.018$. To check the input use adjacency $A_0$, antipode $B$, and the constant vector wedged with columns 0 and 9 of $(I-B)(\sqrt5 I+A_0)$. These columns are proportional to the slow projections. The squared wedge norm is 3840. Multiply each allowed insertion by $1/(3\sqrt{3840})$. The code contracts integer coefficients of $1,\sqrt5$ before rounding the radical down at fifteen decimal places. Its error contributes below $10^{-13}$ by Cauchy–Schwarz. A proper turn exchanging 0 and 9 swaps the two columns up to the common wedge sign. Thus the real Gram matrix has equal diagonals and the two tested inputs diagonalize it.

## Read the charge without distinguishing the double

Retain the complete eight-dimensional output. For calculation use the orthonormal lifts $\sqrt{4/7}(J+TJ)$ and $\sqrt{4/9}(J-TJ)$ of the uniform line. Use the [charge phase and exchange in both orders](WEAK_MOMENT.md#what-a-measures), marking charge $-3$ thirds on either D or L. Include $i$ in the good arm to get a Hermitian compression $A$. Its slow and fast magnitudes differ on the two copies. They are .006803 and .002472 on the first, .001364 and .007292 on the second. Normalizing with just one common magnitude would give the wrong detector.

For a coherent probe $U$, use the involution with off-diagonal blocks $U,U^\dagger$, prepared on the equal sign of its control. Its compression to the clean detector and the common line is the Hermitian part $A$. Multiply by the reflection positive on this preparation. For an eigenvector with compression $v$, the two operations preserve the plane spanned by the input and its involution image. The product rotates with cosine $v$. Its $n$th power therefore compresses to $T_n(A)$, with $T_n(\cos x)=\cos(nx)$.

Take 1,153 powers for either slow probe at the [two rail axes](WEAK_RAIL.md#which-signal-survives) and 24,775 for the fast one. These counts were chosen on the calculated responses to make the magnitudes large in both copies. Apply slow then fast with separate clean auxiliary registers and a coherent middle line flag. Keep the refusal components orthogonal to the clean return. Compare this operation with identity, reversing the sign of the pointer. Its signed mean reads the Hermitian part of $-T_{24775}(A_f)T_{1153}(A_s)$. On the second line with the phase use its complete four-dimensional output and $T_{117}(A_f)T_{29}(A_s)$. No probe result is discarded. The coherent reflections and ideal line tests are substantial apparatus assumptions.

On the same successful population R reads the [three reference directions](WEAK_RAIL.md#joint-work-and-sign-records). A chooses either slow axis independently. Use the first two R settings for CHSH. The third bounds the response to arbitrary inputs. The marked control keeps a copy of R's original rail. The rate control halves the internal exchange gain only during the probe pulses, preserving the geometry and timing. The swap coefficient changes from one to $(1+i)/2$, hence the Hermitian compression halves.

| Simulation | Arrivals | CHSH interval |
|---|---:|---:|
| Third price, both copies | 182,024,505 | 2.76758–2.77391 |
| Rail copied | 182,036,464 | 1.35291–1.35924 |
| Half probe gain | 182,009,021 | −1.38621 to −1.37989 |
| Second price, blank phase | 30,801,280 | 2.31303–2.32840 |
| Blank phase, rail copied | 30,793,427 | .90050–.91586 |
| Blank phase, half probe gain | 30,809,162 | 1.13693–1.15229 |

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_inventory`. Seed 79044661258233 gives $2^{34}$ attempts per bank. Keep the blocked and refused counts, then all setting and sign pairs. The [reference bound and sampling radii](WEAK_RAIL.md#recover-every-input) give worst-input probabilities of at least .01035036 for the original blank and .00041422 for the phase comparison, including the cost of equalization. Fewer than 64 binary or sign means give simultaneous 99% counting coverage on the simulated laws. This comparison checks the internal energy by its eigenspace. It does not repeat the frequency scan. A freely propagating charged species and its mass require additional measurements.
