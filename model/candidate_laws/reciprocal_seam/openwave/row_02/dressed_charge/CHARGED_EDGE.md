# Can integer field changes give a very small positive charging energy?

**Yes, on a prepared guide with simultaneous exchange and electric exposure.** A sharp negative charge at 2661 has a localized ground line above an empty path with the same charge in storage. Relative to that reference the line is positive for every tested length. Its phase falls by a factor approaching 81 for each additional four contacts. No small coupling is inserted.

**The sixteen lengths miss the electron benchmark.** The closest case gives $3.92684848\times10^{-23}$ radians per comparison. The [clock test](FRAME_REFERENCE.md#a-physical-clock-test) would require $4.18546\times10^{-23}$. The benchmark was known during the investigation. The 45-site case is a retrospective comparison, with no law selecting its length. The positivity depends on the specified supports, transfer timing and store.

[Preparation and exact bounds](charged_edge.py) · [Receiver](edge_clock.py) · [Independent checks](test_charged_edge.py) · [Switching inside one charge sector](CLOCK_BARRIER.md)

## What changes in the detector?

The [earlier confined line](FRAME_ESCAPE.md) had a zero at the next site. That made its energy equal to the full diagonal cost at the entrance. Here the charge also reaches the neighbour. The two amplitudes nearly cancel the diagonal cost in the endpoint equation. The residual is controlled at the far end of the guide. There is no frequency selection at launch.

Use the [registered 66-site address sequence](ALTERNATING_SOURCE.md) on replicas of `20261203-electric-seams-v1`, Level 4, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep every prefix of $4m+1$ sites with $1\le m\le16$, numbered from zero. Keep its side branches, both 2662 and 3737 at the second site, and the storage arm 2661–2682–2685. Shut all other incident contacts for matter and field. The archive verifies the enrollment and strict service at 2661–2663. It does not contain these guide preparations or their long count records.

Set all retained electric links to zero. Write $L,U$ for the lower and upper singles and $C_i$ for colour $i$. Use the actual signed strict write, read the lower's position, keep either collar and exchange if needed to leave $L$ at 2661. For an explicit replay use the following stocks and [endpoint transpositions](native_arm.py) on the tree. Other side stocks start as uppers.

* Start with a vacancy, double and upper at path positions 0, 1, 2 and vacancies thereafter. Exchange the uppers left at 1 and 2 after alignment with vacancies on the first two side seats of the last site.
* Move $L$ from 2685 to the vacancy at 2682. This gives $(0,-3)$ in outward thirds from the entrance along the storage arm.
* Exchange the two colours $C_1,C_2$ on the first two side seats at 2 with the two uppers on the side at 1. Exchange another $L$ on the side at $4m-1$ with the first of those vacated colour seats, now occupied by an upper.
* For $k=3,7,\ldots,4m-5$ exchange one colour from the side at $k+2$ with an upper at $k$ and two from $k+3$ with uppers at $k+1$. Use $C_1,C_2,C_3$ in that order. Only side stocks move between the endpoints of each completed transposition.

Every launch has the same post-alignment charge, material words and signed fields after these operations. The 45-site construction has 136 links and uses 524 swaps after alignment. In its charged alternative the observed squared total is 331. For the reference, transpose the charged entrance with 2685. The two storage links now read $(3,0)$ and the entire mobile path is vacant. The squared total remains 331. This equality holds at each size with that size's own total. During release all side stocks and the stores are parked.

## The measured operator

On observer 2661's continuing record program a matched comparison gives exposure $h=1/3$. Use the simultaneous [exchange release](RELEASE.md) at unit gain and the c4 electric quadratic. Sharp readings on a tree fix every cut. With the lower at the entrance, successive forward cuts in thirds are $(-3,2,-3)$ followed by $m-1$ repetitions of $(-2,0,-1,-3)$ and finally zero. Advancing one site adds three on the crossed cut. On calibration copies sum the squared readings and subtract the parked total.

Let $H$ measure energy above the parked configuration. In $D=12H$ the electric diagonal is one third of that difference. It starts with $(0,-3,4,1)$, continues with $m-1$ copies of $(0,3,4,1)$ and ends in 4. Exchange adds six times the path Laplacian. Every mobile site including both ends remains on release. The other comparison branch experiences the same generator on its empty path. A common shift per occupied stock cancels. Adding a postulated energy per **active** charge would change the comparison.

## Why the first line is strictly positive and small

Write $n=4m$. Set $t=(6,3,4,4)$ followed by $m-1$ copies of $(3,3,4,4)$. Direct multiplication gives the energy of any amplitude vector $u$,
$$
u^\dagger D u=\sum_{i=0}^{n-1}t_i\left|u_i-\frac6{t_i}u_{i+1}\right|^2+|u_n|^2 .
$$
Equality to zero would require every entry to vanish. For the trial $x_0=1$, $x_{i+1}=t_i x_i/6$, only the last term remains and $x_n=2/9^m$. Thus the minimum phase per comparison satisfies
$$
0<g_0\le \frac{4}{36\cdot81^m\|x\|^2}.
$$
The recurrence of the nonzero neighbouring entries fixes each eigenvector from its entrance, so every line is simple. The trial is a localized approximation to the ground line. To bound the error let $B$ contain the first $n$ weighted differences above. In $B^\dagger y$ drop coordinate zero. The shifted part has norm at least $\sqrt6\|y\|$ and the remaining part has norm at most $2\|y\|$ since all $t_i$ after the first are at most four. The nonzero eigenvalues of $B^\dagger B$ are at least $(\sqrt6-2)^2>1/5$. Adding the positive endpoint term cannot decrease any ordered eigenvalue. Consequently the normalized trial has weight at most $5|x_n|^2/\|x\|^2$ outside the ground line. For example, at 45 sites its entrance probability is about 0.4118404 and its total weight beyond the first two sites is about 0.17632. The probability of a sharp launch entering the ground line equals the ground line's probability at that entrance.

For tight bounds, evaluate $S=\operatorname{tr}(D^{-1})$. The triangular factor gives diagonal entries of the inverse by $b_n=1$, $b_i=1/t_i+36 b_{i+1}/t_i^2$ backwards. Then $S=\sum b_i$ and
$$
\frac1{36S}\le g_0 \le\frac1{36(S-5n)} .
$$
All denominators are positive on the tested sizes. The code checks the full matrix against the factorization. It uses exact fractions for both bounds. As a second method, sign changes of the leading minors of $D-\lambda I$ count eigenvalues below a test point. For every size the tests bracket the first root and find just one root below 1. The proof uses the entire spectrum, including all lower competitors.

## Reading the line from a single address

Start parked. In one control alternative load 2661 from 2685 early and in the other load it late, using the same three swaps. Each alternative holds for the other one's swaps. Only the entrance component can interfere with the late launch. The entrance and blank have equal electric cost. Thus the cue and transfer phases cancel. At each delay the complex control score is the return amplitude of the sharp entrance. Keep both ports of both quadrature experiments. No address or guide energy is measured in between.

Add two independent waits uniform from 0 to 4095 comparisons to each scanned delay $n'$. All trials count. Each spectral component of phase $g$ and entrance weight $p$ contributes
$$
p\left(\frac{\sin(4096g/2)}{4096\sin(g/2)}\right)^2
e^{-i(n'+4095)g}.
$$
The row sums give $g<1$ and the second-root test gives $g\ge1/36$ for every unwanted component. Their total complex contribution is therefore below $(73/4096)^2$. Subtract the measured angle at zero scanned delay. The extra waits change the intercept and visibility, leaving the slope of the first component unchanged.

Simulate the complete spectrum with 80 decimal digits and seed $26612685+m$. Use $2^{22}$ independent binary scores per quadrature at delays zero and powers of two up to $2^{110}$. Stop at the first absolute angular change of at least 1.1 radians. The inversion receives just the positive counts and trial budget. It rejects insufficient visibility, inconsistent intervals and exhaustion of the horizon. For all sixteen sizes and both quadratures the maximum possible score count is $s=16\cdot2\cdot112$. Simultaneous 99% Hoeffding radius for a mean of signs is $\epsilon=\sqrt{2\log(2s/0.01)/2^{22}}$. Include unused settings in this allowance so the stop is covered. For the minimum observed visibility $r$ the difference angle error is bounded by
$$
\delta=2\arcsin\left(\frac{\sqrt2\,\epsilon+(73/4096)^2}{r}\right).
$$
A first-step frequency below one radian and $2(1.1)+3\delta<\pi$ suffice to avoid aliasing through the stopping delay. Intersect all intervals divided by their delays. The count calculation is a numerical forecast. The independent integer test checks that each returned interval actually contains the first line.

| Sites | Phase from the spectrum | Seeded receiver interval | Final scanned delay |
|---:|---:|---:|---:|
| 5 | $4.89308\cdot10^{-4}$ | $(4.835,4.964)\cdot10^{-4}$ | $2^{12}$ |
| 41 | $3.18075\cdot10^{-21}$ | $(3.149,3.214)\cdot10^{-21}$ | $2^{69}$ |
| 45 | $3.92685\cdot10^{-23}$ | $(3.865,3.967)\cdot10^{-23}$ | $2^{75}$ |
| 49 | $4.84796\cdot10^{-25}$ | $(4.753,4.911)\cdot10^{-25}$ | $2^{81}$ |
| 65 | $1.12621\cdot10^{-32}$ | $(1.113,1.138)\cdot10^{-32}$ | $2^{107}$ |

The calculations propagate observed cuts through a declared release. No collider journal with $2^{75}$ coherent comparison records has been acquired. Finite shot coverage assumes that the same pulse and exposure can be repeated throughout the declared record horizon.

## How to break the reading

* Exchange the colour at 2662 with the upper at 2669. The first cut rises by one third. This raises all mobile diagonals except the first by two in $D$. Every tested first phase now exceeds 0.029.
* Double the exchange gain, preserving the alphabet, contacts and symmetries. Every first phase now exceeds 0.013. Near unit gain the 45-site reading is exceptionally sensitive. Reducing the gain by $2^{-68}$ makes it negative. Increasing it by the same amount puts it above $10^{-22}$. The integer tests clear the common denominator before comparing roots.
* [Separating the exchange and field operations](EDGE_SPLIT.md) changes the spectrum even at unit gain. The ordinary Collider kernel records individual interactions. The simultaneous Hamiltonian used here is an apparatus choice.

The [Planck-clock comparison](FRAME_REFERENCE.md#a-physical-clock-test) puts the nearest phase about 6.18% low. No choice in this entire grid agrees. The experiment measures one negative insertion above a specific equal-field-energy store on a supplied tree. A charge alone cannot decide the lepton family, and the apparatus does not establish a free-particle dispersion or a vacuum common to the different stores.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -O -W error -m "$pkg.charged_edge"
python -B -O -W error -m "$pkg.edge_clock"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_charged_edge.py
~~~
