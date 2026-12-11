# Can the negative tag carry its own field energy?

Observer 10 can prepare an exact **1/12** of static field energy with a lower weak single and three colour singles, then test for that same four-stock pattern centred on observer 13 after releasing all four. An intact arrival has strictly positive probability under the five-contact Hamiltonian below. The pattern is neutral. Holding the three colours far away instead costs at least **0.57244** on the Level 4 comparison. These are computed replica predictions in the c4 action and comparison clock units. An electron rest energy remains open.

## Which records enter

Use [the enrolled journals](../../../runs/manifest.json) of **20261203-electric-seams-v1**, seed 2026120113. The four-level manifest SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`, the original Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. [The replay](screening.py) checks archive, row and electric hashes, reciprocal enrollment, the double and vacancy at the strict 10–11 comparison and the vacancy at 13. It reuses that contact geometry. The charge-balancing stocks, fields and releases are new preparations.

The [Level 202 control](../measurement_audit/README.md#field-energy-controls-on-the-actual-camera-graphs) finds squared electric norm 3 at two sets of nearest contacts. The following comparison gives an exterior-independent proof, a lower bound when the compensators move away and a test of motion with the compensators free.

## A cut measured by the observers

Let $D$ sum the signed electric readings at each observer, in charge-thirds. Consider a balanced source $q$ with no additional background. Its longitudinal cost is
$$
U_G(q)=\min_{DE=q}\|E\|^2/36 .
$$
The divisor is $2\kappa$ for $\kappa=18$. Write the minimizing gradient as $E_G$ and the remaining divergence-free field as $E_T$. The [c4 quadratic](../../../SPEC.md#electric-seams) times 36 is
$$
\|E_G\|^2+\|E_T-hCB/2\|^2 + B^T(A-h^2 C^TC/4)B,
$$
where $C$ is the face boundary, $A$ the face areas and $h=1/3$. The [stiffness bound](ECHO.md) $C^TC\le9A$ gives positivity. A pre-existing background would contribute a cross term to any difference of costs.

Place $-3$ at $s$ and $+1$ at each of three distinct addresses. Suppose the first return is $R$ enrolled hops away. All cuts leaving the balls of radii $0,\dots,R-1$ have signed sum $-3$. No edge crosses two of them. With $c_n$ crossing edges at radius $n$, Cauchy–Schwarz gives
$$
U_G\ \ge\ \frac14\sum_{n=0}^{R-1}1/c_n .
$$

For $s=10$ choose the three farthest reachable addresses, breaking ties by lowest address. Bounds use the full enrolled graph.

| Level | Returns | $R$ | Cut lower bound | $U_G$ interval |
|---|---|---:|---:|---:|
| 1 | 26, 45, 42 | 10 | 0.338088 | 0.5202240848 to 0.5202240850 |
| 2 | 215, 221, 222 | 22 | 0.449771 | 0.7356927944 to 0.7356927945 |
| 3 | 883, 839, 844 | 44 | 0.505538 | 0.7663263564 to 0.7663263565 |
| 4 | 3378, 3332, 3333 | 91 | 0.572443 | 0.9265811496 to 0.9265811497 |

For unit resistance $\mathcal R$ between pairs of terminals, polarization gives $36U_G=3\sum_i\mathcal R(s,t_i)-\sum_{i<j}\mathcal R(t_i,t_j)$. Use [six integer flow certificates](../../row_22/relaxed_potential.py) on the $2^{-23}$ grid, reversing the bounds on the subtracted terms. An independent grounded solve uses the entire source at once.

For comparison, in a flat [honeycomb](BAND.md) disk the shell sizes are $s_0=1$, $s_n=3n$ for $n>0$. Indeed the A sites within $2r$ steps have $\max(|m|,|n|,|m+n|)\le r$ since the two-step moves are the six hexagonal directions. They number $1+3r(r+1)$. The B sites within $2r+1$ steps are this hexagon and its two unit translates taken together, $m,n,m+n\in[-r,r+1]$, numbering $3(r+1)^2$. Subtract successive counts on each sublattice. Bipartiteness gives $c_{n-1}+c_n=3s_n$ with $c_{-1}=0$, hence $c_{2r}=9r+3$, $c_{2r+1}=9r+6$. The cut bound grows as $(\log R)/18+O(1)$ as long as those complete disks persist. This counts hardware cuts. It supplies neither a physical length nor an extrapolation from four different enrollments.

## A support-independent port reading

At a trivalent observer with charge $-3$ the projection of the three outward ports on their common direction is $(-1,-1,-1)$. This follows from the measured sum. It holds for both $X=E$ and $X=E-hCB/2$ since $DC=0$. The radial part has squared norm 3 and the remaining ports are orthogonal to it. Its contribution **1/12** is independent of the compensator addresses and of circulation. A determinant double before the strict repair has this same radial contribution. After repair it occurs at whichever trivalent observer receives the lower single. The radial reading cannot distinguish the two stocks or identify a birth energy.

### Several negative observers

Take $n\ge1$ stocks of charge $-3$ on a set $N$, $3n$ distinct stocks of charge $+1$ and otherwise neutral ports on a simple graph of degree at most three. Assume the measured sums $DX=q$ are feasible. Let $v=D^T\mathbf 1_N$ and $c=\|v\|^2$, the size of the cut around all negatives. Adjacent negative observers share an edge. Their individual port projections overlap and must not be added as independent energies. Instead $0<c\le3n$, $\langle X,v\rangle=-3n$ and
$$
\|X\|^2=\frac{9n^2}{c}+\|X+(3n/c)v\|^2
=3n+(3n-c)+\|X+v\|^2 .
$$
The first equality is orthogonal projection. The second completes the square. For $c<3n$ the excess over $3n$ is at least one.

If $c=3n$ all negative observers are trivalent and pairwise nonadjacent. The residual $Y=X+v$ has integral, balanced divergence $r=q+Dv$. This vanishes exactly when the negative observers and their neighbours form disjoint stars, each neighbour carrying one positive stock. Then $X=-v$ realizes the minimum. Otherwise $\|r\|^2$ is a positive even integer. For $\|r\|^2\ge4$, summing the squared vertex divergences gives $\|r\|^2\le6\|Y\|^2$ by the degree bound. For $\|r\|^2=2$ there is a single unit source and sink. Then $\|D^Tr\|^2\le3+3+2=8$, while $\langle D^Tr,Y\rangle=2$. Thus $\|Y\|^2\ge1/2$.

Consequently $U_G\ge n/12$ and any placement other than disjoint stars costs at least **$\Delta=1/72$** above this floor. This is a placement gap. Extra radiation over a permitted placement has its own spectrum. The normally ordered principal generator also has the floor by positivity of all $\nu_j N_j$. The [tests](test_screening.py) compare both strict outputs with a circulation present, all 3,160 pairs of negative addresses on Level 1 with a fixed return selection and one displaced compensator for each compact pair.

## Close screening and its reader

On a trivalent centre $s$ put one colour at each neighbour. The star $E_*=-D^T\mathbf 1_s$ realizes the source and saturates the first cut at $U_*=3/36$.

On a Level 1 replica supply colours 1, 2, 3 at 13, 8, 36. Start with $E_*$ at 10 plus one on 8 toward 11 and $B=h A^{-1} C^T E$. After the [strict write](../../../electric.py) run one c4 turn, exchange 8 and 11 and run one further turn. The no-current branch leaves the lower at 10, neutral upper at 8 and colour 2 at 11 with $E=E_*$ and $B=0$. These are coherent means with vacuum fluctuations. The initial magnetic mean undoes the first free turn on that branch. Keep both collar outcomes of this herald, together of probability $1/2$. The other half has the lower at 8 and fails.

On separate heralded copies exchange 10 with each neighbour early or one record late. The [loop phase](../../row_31/loop_phase/loop_phase.py) for increment $d=4$ on that contact is
$$
\phi=-\arg\langle{\rm late}|{\rm early}\rangle
=h(d E_s+d^2/2)/\kappa=2/27 .
$$
Read both hands with probabilities $(1+V\cos\phi)/2$ and $(1+V\sin\phi)/2$. The computed visibilities at 13, 11, 36 are 0.98364, 0.98562, 0.97679. The angle recovers $E_s=-1$ on all three. For these static gradients $|E_s|\le3$ because a potential cut across any nonzero edge has one sign of flow and total at most 3. This avoids phase wrapping. The inversion uses ideal probabilities and the specified vacuum and field calibration.

## Can this pattern move without a prescribed sequence?

On fresh copies keep the upper parked. In order $(A,B,X,Y,U,V)$ use contacts $AB,AX,AY,BU,BV$. At Level 1 the addresses are $(10,13,11,36,15,33)$. Start with $(L,1,2,3,0,0)$ where $0$ denotes a vacancy. After $n$ records on 10's continuing clock, compared with 13 under c3, the six observers check for $(i,L,0,0,j,k)$ for any permutation of the three colours. Retain every other word as a failure. Leave radiation unread. No intermediate measurement or rigid [cloud translation](CLOUD.md) is supplied.

Use the [continuous release](RELEASE.md) on these five contacts simultaneously,
$$
H=\sum_a\nu_a N_a+U_G(\sigma)+\frac J2\sum_e(I-S_e),\qquad \tau=nh .
$$
Each involution $S_e$ performs the labelled swap with its matching electric translation. The positive frequencies $\nu_a=\theta_a/h$ use the supplied principal interpolation. All photon occupations enter. Only the two centres can host a star in these 360 words. Positivity and the initial mean $U_*+5J/2$ bound the probability outside either star at any time by $\min(1,180J)$. At $J=1/4096$ at least 0.95605 remains in the two patterns. At unit gain this bound says nothing.

**Intact transfer.** Subtract $U_*+5J/2$ and expand in the bounded swaps around $H_0=\sum\nu_a N_a+U_G-U_*$. Count every ordered exchange word including vacancy repeats. For one final labelling let $N_k'$ be the number reaching it at order $k$. Four labellings first occur at $r=7$ with 9 words each and two at $r=9$ with 48 each. With free intervals set to zero all shortest words have the same phase $i^r$. Equal-time electric translations commute and their sum is the difference of the two gradients, leaving the radiative vacuum. With $z=J\tau/2$ the leading modulus and a norm bound on longer terms are
$$
a=N_r' z^r/r!,\qquad
b=\sum_{k=r+1}^{18}N_k'z^k/k!+
\frac{(5z)^{19}}{19!(1-5z/20)} .
$$
The remainder counts all five choices per step and requires $5z<20$.

For an instantaneous prefix $\psi$, accumulate the integer field $E$ on the five edges. The coherent mode means $q_a$ are independent Poisson means. By [electric calibration](ECHO.md),
$$
x=(\|E\|^2-3)/36=U_G-U_*+\sum\Omega_a q_a,\quad
\|H_0\psi\|^2=(U_G-U_*+\sum\nu_a q_a)^2+\sum\nu_a^2 q_a
\le (5x/4)^2+4x
$$
since $\Omega_a=\sin\theta_a/h$, $\nu_a/\Omega_a<5/4$ and $\nu_a\le\pi$. Replace free intervals one at a time starting at the input. Each difference costs at most its duration times this norm. Every interval averages $\tau/(r+1)$ on the ordered simplex. Average the upper norm rounded up to thousandths over the $r+1$ prefixes including the input and over shortest words, obtaining $M$. The leading error is at most $a\tau M$. Vacuum projection for the lower bound and unitarity for the upper give a probability between $\max(0,a(1-\tau M)-b)^2$ and $(a+b)^2$. Sum over the six orthogonal labels.

| Gain | One record | Two records |
|---|---:|---:|
| 1 | $5.77\,10^{-17}$ to $2.38\,10^{-16}$ | $3.08\,10^{-14}$ to $6.01\,10^{-12}$ |
| 1/2 | $4.98\,10^{-21}$ to $1.20\,10^{-20}$ | $2.59\,10^{-17}$ to $2.38\,10^{-16}$ |
| 1/4096 | $2.81\,10^{-67}$ to $4.36\,10^{-67}$ | $2.63\,10^{-63}$ to $7.13\,10^{-63}$ |

The intervals condition on the herald. Multiply by $1/2$ per attempted preparation. Halving the exchange gain preserves the tags, contacts and reference clock and gives disjoint forecasts. At the third record the unit-gain lower bound falls to zero. The [18-record comparison](ARRIVAL.md) instead supplies coherent colour preparations and a terminal vacuum check. It resolves the gain with a finite trial budget.

As a control, require both centres to exchange each record and select $(1,L,0,0,2,3)$. Four shortest booked schedules take six records. Their net writes give the same gradient difference, yet intervening c4 turns add 0.69631 to 0.84884 of quadratic energy. Summing local work against $E-hCB/2$ agrees with the full quadratic. Even an intact arrival need not carry the static energy alone. The fixed-inventory readings preserve a common energy shift, leaving the individual lower's rest energy undetermined.

## Replay

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.screening
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_screening.py
```
