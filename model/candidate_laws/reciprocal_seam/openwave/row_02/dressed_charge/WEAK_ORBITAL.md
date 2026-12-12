# Can a charged transfer carry the weak doublet and the two orientation signs?

**Yes, relative to a stored weak singlet.** The lowest joint line costs 0.41874 to 0.41899 neutral exchange units above leaving the lower at its source, after subtracting the electric work of delivery. This is the lowest line **within the weak doublet and the four-dimensional rotation type** of the [two-stock experiment](ORBITAL_BALANCE.md). Other weak doublets lie below it. A weak quartet has exactly the same price and orientation readings.

[Calculation and counters](weak_orbital.py) · [Integer and propagation checks](test_weak_orbital.py) · [Rotation proof](test_orbital_algebra.py) · [Stored charge and the mass reference](STOCK_BALANCE.md)

## Which charge does B measure?

Use all [five bookings](STOCK_BALANCE.md#what-changes-between-the-two-alternatives) on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On footprint 79044661257994, H 1553752688 keeps its upper from the strict repair, heralding a lower at A 1553752664 with probability ½ over both collars. B 1553752667 receives it at port $x=10$. Use the [neutral exposure calibration](RELEASE.md#source-and-clock), park A internally, and hold the faces, other contacts and subsequent repairs fixed. The receiver opens its thirty internal exchanges with common gain $g$. The field price on the initially blank bridge is $F=3^2/36=1/4$. The inverse exchange restores the link.

On these replicas B supplies a pair in the weak singlet, a compensating exterior and coherent selectors. For a normalized vector $u$ in the [four-dimensional reference](ORBITAL_BALANCE.md#what-the-charged-delivery-preserves) $W_x$, the amplitude of U at $i$ and L at $j$ is $(u_j-u_i)/\sqrt{24}$. The amplitudes $u$ agree on antipodes, vanish on the gateway axis and sum to zero. On antisymmetric pairs ordinary exchange acts as the sum of the two one-port Laplacians divided by two. This follows for each transposition since $I-S$ has rank one on the ports, so its tensor square kills antisymmetric inputs. The stored pair combines the uniform mode and $u$, at total price 3 for unit gain.

Before delivery B reads two loads and charge $-e$. After delivery B reads three loads and $-2e$. The increment has charge $-e$ and hypercharge $-1/2$ in the declared weak frame. The complete three-stock word has hypercharge $-3/2$. Only the transfer relative to this particular singlet has the electron's weak charges.

## How to isolate the lines

Write a word as $(i;j,k)$ with U at $i$ and L at $j<k$. There are 660 words. Weak lowering sums the three amplitudes at each unordered triple. Its kernel is the doublet part at this weight. Indeed raising a vector in the kernel interchanges which stock is the minority with the same amplitudes up to an overall minus, and a second raising gives zero. The complementary equal-amplitude triple belongs to the quartet. The receiver can compare the three cyclic placements on each occupied triple, retaining the zero-sum flag without recording the positions. A single sharp assignment passes with probability $2/3$.

Use ordinary exchange $K=\sum_{\rm edges}(I-S_e)/2$. Keep the weak doublet, the four-dimensional proper rotation type, odd antipodal parity and outcome 22 of $L_{\rm all}=\sum_{i<j}(I-S_{ij})$ over **all** 66 pairs. These commuting selections require a coherent instrument. The last counts twice the sum of odd projectors, by a spectral measurement of the sum. A sequence of sharp pair readings would disturb it. Only the thirty edges enter the dwell. Selection makes no use of either dwell energy.

For unordered pair amplitudes $w$ with zero row sums introduce the columns
$$
 (Zw)_{i;j,k}=2w_{jk}-w_{ij}-w_{ik}.
$$
The [integer check](test_weak_orbital.py) uses the unordered pair rotation projector $P$ onto odd parity and type four. It verifies $\operatorname{tr}P=8$, zero row sums, $Z^\dagger ZP=66P$, weak lowering zero and $L_{\rm all} ZP=22 ZP$. Since $Z$ intertwines every permutation, the two-body matrix $D=2K_{\rm pair}-10I$ gives the whole dwell on these columns. The identities
$$
D^2P=10P,\qquad
\operatorname{tr}(PU_g)=2\chi(g),\qquad \operatorname{tr}(DPU_g)=0
$$
use $\chi=4,0,1,-1$ at rotation orders 1,2,3,5. Thus $P_s=(P+sDP/\sqrt{10})/2$, $s=\pm1$, gives one copy each at $5+s\sqrt{10}/2$. On the quartet, assigning $w_{ij}+w_{ik}+w_{jk}$ to every minority position intertwines the same rotations and energies, with squared norm 24 for each unit input. The weak flag distinguishes the two.

### Can a lower line pass the two type tests?

Restrict to the weak kernel. Take words invariant under the twelve rotations preserving a set of three commuting half turns, then remove the vectors invariant under all sixty rotations. The action on the five cosets is the sum of the constant and the four-dimensional representation. Equivalently, averaging its character over this subgroup gives $(4+8)/12=1$ for type four, and zero for the other nontrivial types. The restriction therefore retains one vector per copy of type four. It commutes with the kinetic test and inversion.

The [exact reduction](test_weak_orbital.py) uses the 55 subgroup orbits. Each parity gives fourteen dimensions with $L_{\rm all}$ multiplicities 2, 2 and 10 at 22, 24 and 33. This proves the eight columns selected above exhaust the odd 22 sector. For even parity $\det(tI+2K-7I)$ has strictly positive coefficients. For odd parity the same holds after removing $(t+3)^2-10$. Thus the lowest joint line is isolated and every other joint price exceeds $7/2$ before subtracting the reference at unit gain. Outside type four the amplitudes $2v_i-v_j-v_k$ for a slow port coordinate $v$ give a weak doublet at $(5-\sqrt5)/2$.

## What survives delivery?

Keep only a vacant gateway on the **sending** branch, with probability $11/12$. The held branch retains the entire stationary singlet. With $J_xu$ the unordered pair vector on $\{x,j\}$ with amplitude $u_j$, let $B_xu$ denote the 660 received amplitudes including the vacancy cost. On each triple the two possible minority placements enter with opposite signs. Summing over the other singlet position gives
$$
 P Z^\dagger B_x u=\frac{33}{\sqrt{24}} P J_xu .
$$
Preparing an always vacant gateway instead would suppress this result. For a stationary singlet with the gateway row zero the row sums also vanish. Indeed the part with nonzero row sums must contain a uniform factor. Its possible energies are $(5\pm\sqrt5)/2,3$, disjoint from all sums of two nonuniform energies. Thus at such a price the whole singlet would have amplitudes proportional to $v_j-v_i$. A zero gateway row would force all of them to vanish. Contracting $Z$ with a singlet having zero gateway row and zero row sums gives zero on $P$.

For a 72° step $R$ about $x$, put $B=R+R^{-1}-R^2-R^{-2}$. The two [orientation signs](ORBITAL_BALANCE.md#which-observer-keeps-the-orientation) have product $G=B/\sqrt5$ on the four nonzero Fourier bins. Each occurs once on $W_x$. The integer checks at all twelve gateways give $J_x^\dagger P J_x=I/6$ and $J_x^\dagger DP J_x=-B/6$ compressed to this reference. The acceptance effect on the input is therefore
$$
 B_x^\dagger \frac{ZP_sZ^\dagger}{66} B_x =
 \frac{11}{192}\left(I-\frac{sG}{\sqrt2}\right).
$$
All four directions survive. The delivery intertwines the fifth turn about $x$. On a uniform mixture, either sign alone is unbiased, while the mean product is $-s/\sqrt2$. For the lower line, 85.355% of the sign pairs agree. The higher line gives 14.645%. These are correlations of the chamber and loading procedure. The slow and fast sign algebras and their separate half-angle responses hold on each complete line. The two full-turn signs multiply to plus.

To preserve arbitrary input superpositions on a single line, attenuate the stronger product outcome $G=-s$ by $\sqrt2-1$ in amplitude, keeping only a common success flag. The effect becomes $11(1-1/\sqrt2)I/192$. This is an isometry after normalization, including for entangled inputs. The sum of both unattenuated line effects is $11 I/96$. A coherent selection of the two together therefore needs no orientation filter.

## Reading the price

Use the normalized first axis difference on $W_x$. Attenuate the held amplitude by $\sqrt{11/96}$. Keep one common flag for the vacancy, sector and attenuation tests, revealing neither the branch nor the line. Compare holding with delivery at B's exposures $0,1/4,1/2,1,2,3$. Invert the bridge on the delivered branch. Retain every outcome including failure to return. The complex fringe divided by $\sqrt{11/96}$ is a mixture of the two phases
$$
 e^{it[F+g(2+s\sqrt{10}/2)]}.
$$
The [two-line clock](orbital_balance.py) recovers the centre and separation from the first five settings. The reduction to pair columns supplies its $0\le K\le10$ bound. At $g=1$ the corrected intervals across the five bookings are 0.41874 to 0.41899 and 3.58100 to 3.58126. At $g=1/2$ with the same meter they are 0.20908 to 0.20977 and 1.79023 to 1.79091. The predicted normalized fringe at the third exposure differs from the simulated reading by less than 0.00003.

Use seed 79044661258006. The sign bank starts with $2^{38}$ simulated attempts per booking and retains all refusal totals. The separate pointer banks use $2^{38}$ accepted copies per phase. For simultaneous 99% sampling coverage use $\sqrt{\log(8192/0.01)/(2N)}+10^{-9}$ for each binary rate, with $N$ the number of trials reaching its setting. Condition on each line count for the sign comparison. The clock uses opposite phase differences and divides by the stated contrast. These bounds cover sampling at the specified settings. They do not measure preparation error.

The receiver can separate a weak quartet with identical angular and price readings. The result gives no exchange minus, lepton family assignment or common energy per load. It uses a stored charged reference and a supplied coherent instrument. An isolated electron on a physical vacuum would require a separate identification.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_orbital"
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_orbital.py
```
