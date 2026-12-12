# What does the scale read with the movement contacts active?

**The lowest one-charge excess moves from the interval 1.3109–1.3705 at half gain to .4189–.4739 at unit gain and becomes negative at double gain.** These are stationary energy differences above the measured odd background, including the donor and electric work. Four one-charge readings with the link exposures matched predict all three visible two-charge readings at each gain. The lowest pair takes two distinct lines. The dependence on gain and background rules out reading this threshold as an apparatus-independent rest energy.

[Simulation](weak_active.py) · [Independent reflection, spectral and rational checks](test_weak_active.py) · [Four-chamber reference](WEAK_REFERENCE.md) · [Motion experiment](WEAK_WEDGE.md)

## Measuring an energy while the tag can change chambers

Use the same A, B, H, Z, two donors and two supports at booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [opening table and local service](WEAK_REFERENCE.md#four-blanks-of-equal-price) specify the preparations on replicas. Count trials from the four ordered blanks, with the two donors, through all flags. Use one service at B or two at B and H with the 72° setting. For the zero reading stop after measuring the background. Use the same gain and electric duties in the corresponding blank. Keep the faces and all further repairs parked.

The observers measure the sum
$$
 G=K_{\rm internal}+\sum_e d_e E_e^2/36
     +g\sum_{i=B,H,Z}(I-S_{Ai})/2.
$$
It contains all thirty internal exchanges at each chamber and each donor. The external colour supports are held fixed. Use the seven reciprocal links in the opening. The duty $d_e$ is one except on H–A in a matched calibration where it is three. Each $S$ is the [signed whole-chamber exchange](WEAK_WEDGE.md#moving-the-measured-output), including the electric writes. The gain $g$ compares the weight of each such term with one local odd exchange. This is a measurement of a sum of noncommuting terms. The earlier finite ordered cycle has its own evolution.

### A second meter

Use a coherent address prepared with probabilities equal to the term weights divided by 216. For an internal edge use weight one and the edge swap. For each whole exchange use weight $g$ and that exchange. For each electric term use weight $9d_e/4$ and a reflection with upper left entry $1-2(E_e/9)^2$ on the initial auxiliary bit. A matrix with other diagonal entry its negative and both off-diagonals equal to the nonnegative square root of one minus its square implements this bit test. Every reachable field has magnitude at most nine thirds. The total weight is at most $180+6+9\cdot9/4$. Complete the address with identity.

The controlled reflection $S$ compressed to the prepared address and bit, projector $P$, gives $I-2G/216$. For a unit eigenvector $x$ in that range with compressed eigenvalue $c$, the orthogonal component of $Sx$ has length $\sqrt{1-c^2}$. Since $S^2=I$, on the plane of these vectors $(2P-I)S$ has eigenangles $\pm\arccos c$. At the endpoints one vector suffices. Thus folding the two signs gives the energy fraction $\sin^2(\pi j/N)$ at frequency index $j$ in a bank of size $N$. The independent test evolves the enlarged vector and transforms the full amplitude history on a shorter register. The simulation computes the distribution on the compressed spectrum.

Use $N=2^{19}$ and the [four convolved amplitude windows](WEAK_SURVEY.md#exposure-and-reference). An independent bank with only one odd neutral dimer measures the unit at index 11364. The reader receives only histograms. For $n$ successes set $\epsilon=\sqrt{\log(8192N/.01)/(2n)}+10^{-8}$. Take bins above $2\epsilon$ in frequency, largest first, skipping any within forty bins of an accepted centre. In the thirteen-bin window subtract $\epsilon$ and twice the leakage bound $13(2/14)^8$ to allow both signs. A positive remainder forces spectral weight within twenty bins of the centre. All retained windows stay away from both folding boundaries. Take extrema of the sine square over each enlarged window. Subtract the blank interval and divide by the positive neutral interval, including negative differences.

## Absolute and relative readings

The first two columns of prices below have ordinary field duty. The matched single and pair forecast use additional one-charge and blank records. Each interval is in neutral exchange units rounded outwards.

| Background | Gain | Lowest single | Lowest pair | Lowest matched single | Pair from two matched lines |
|---|---:|---:|---:|---:|---:|
| Odd | ½ | 1.3109 to 1.3705 | 2.7760 to 2.8471 | 1.2447 to 1.3045 | 2.7509 to 2.8726 |
| Odd | 1 | .4189 to .4739 | 1.6358 to 1.7004 | .3537 to .4091 | 1.6094 to 1.7271 |
| Odd | 2 | −1.5502 to −1.4844 | −.8145 to −.7533 | −1.6040 to −1.5371 | −.8486 to −.7187 |
| Even | 1 | 2.0785 to 2.1415 | | | |

Twice the lowest matched single falls below the observed pair interval at all three gains. At unit gain the other two forecasts are 3.0094 to 3.1381 and 4.1614 to 4.2991. Independent pair banks give 3.0364 to 3.1119 and 4.1873 to 4.2718. All remaining intervals at half and double gain are tested in the replay. The gains were chosen to test the change of sign. The data are exploratory.

## Why these are the thresholds of this sector

Each remaining blank has internal price $r=(5-\sqrt5)/2$, each occupied chamber $k=5-\sqrt{10}/2$, each donor zero throughout. Let $\delta=k-r$. The ordinary electric price of the blank is $23/4$. With the calibration duty it is $25/4$. Subtract the corresponding blank at each reading. From the [binary field identity](WeakWedge.lean), on a single insertion the change is $1/2$ plus the occupied diagonal entry of
$$
 D=\operatorname{diag}(0,-3/4,d,3/4),\qquad
 d=-1/4\quad\text{ordinary},\qquad d=-3/4\quad\text{matched}.
$$
On two insertions it is one plus the two occupied entries of the matched $D$. This includes both changes of donor field.

Write $L$ for the ordinary four-site star Laplacian. For the [odd background](WEAK_WEDGE.md#why-the-charge-records-follow-the-exterior-power) each whole transposition acts as minus the exterior action of the site transposition. Its odd projector on the blank costs one. After subtraction the one-charge matrix is
$$
 M=(\delta+1/2)I+D-gL/2.
$$
For the even background with one tag the last sign reverses. For two identical tags on the odd background the generator is the restriction of $M\otimes I+I\otimes M$ to antisymmetric pairs with matched $D$. Indeed each individual edge projector on sites has rank one, hence acts on at most one exterior factor. The code used for the histograms constructs the full surviving word orders with ordinary swaps instead.

For $g>0$ the one-charge matrix has a central diagonal $a$, leaf diagonals $b_i$ and off-diagonal entries of magnitude $g/2$ between centre and leaves. Away from the leaves the secular function
$$
 a-x-\frac{g^2}{4}\sum_i\frac1{b_i-x}
$$
decreases strictly between poles with one zero in each interval including the two unbounded ones. When all leaves differ, no eigenvalue can equal a leaf, since the central component would vanish and the hub equation would force the remaining component to vanish. The B input sees every eigenvector. On matched duty B and H share the smaller leaf entry. Their odd combination gives precisely that eigenvalue, second in increasing order. The other three have nonzero B component by the same equations. This proves that the four disjoint one-charge windows exhaust the spectrum on the prepared columns.

The input pair $B\wedge H$ is the product of that odd combination and its symmetric counterpart, up to sign. It occupies the second level and exactly one of levels 1, 3 and 4. Its three nonzero weights are twice the corresponding B weights. Thus the lowest visible pair is also the minimum on the entire identical-tag exterior sector, and the next two visible energies are fixed before opening the pair bank.

### Where does the excess change sign?

For any fixed normalized column the ordinary odd excess decreases with $g$ unless the column is constant. A constant is never an eigenvector since the diagonal field varies. Using the minimizing column at the smaller gain proves strict decrease for the minimum. The sum of the two smallest matched eigenvalues also decreases strictly by the minimum over orthonormal pairs, since the kernel of $L$ is one-dimensional.

At zero test the sign of the central Schur complement with all leaf diagonals positive. For the pair add the known second eigenvalue to every entry of the diagonal first. The [rational check](test_weak_active.py) brackets both radicals to $10^{-12}$ and proves the following changes from positive to negative.

| Reading | Bracket for the unique zero in gain |
|---|---:|
| Single, ordinary duty | 1.23047864 to 1.23047865 |
| Single, matched duty | 1.19876778 to 1.19876779 |
| Pair, ordinary duty | 1.68298077 to 1.68298078 |

The odd blank itself pays $3g$ for the three whole exchanges. Its stored cost can exceed the cost of the new stationary preparation. The negative **difference** is consistent with a positive sum observable. These readings quantify a change in the apparatus and reference. They leave the mass of a free electron undetermined.

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_active`. Seed 79044661258061 uses $2^{59}$ simulated attempts per bank. Each bank reports failures, accepted trials and each selected window. The union bound over the bins and windows of all eighteen banks gives at least 99% simultaneous count coverage on the ideal detector. The numerical grouping tolerance is $10^{-11}$ in energy and the omitted probability at most $10^{-17}$ per bank. The simulation assumes exact angle control and calibration transfer.
