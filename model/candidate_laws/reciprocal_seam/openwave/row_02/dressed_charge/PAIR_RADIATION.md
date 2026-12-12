# How much phase does the separation pulse carry?

On all three [charged routes](pair_source.py), omitting the light would bias the first phase by **1.68 to 3.14 radians**. Its signed contribution at the first delay is fixed by the same two local seam readings that give the work of each write. Later delays test whether that interpretation survives coherent propagation. The [calculation](pair_radiation.py) retains all 1,677 radiative modes and every oscillator occupation.

## Preparation and comparison

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. It supplies the strict services and enrollment. The [early and late comparisons](pair_scale.py) use replicas with the declared [c2 through c5 settings](../../../SPEC.md#declared-construction), $h=1/3$, $\kappa=18$ and zero extra linear phase. All 6,789 enrolled links on the 5,113-owner component remain open to the field.

For each service the charged branch gives the incoming vacancy owner a lower and the double owner an upper. Their charge changes in thirds are $-3,+3$. Both collar outcomes give the same field displacement. Start the field in c5 about zero **change** from the prepared stocks. The controller books the strict write and then the swaps in the registered order, one free step per round. Stop at the junctions. Either choice of leaf at each end adds only a bridge write and a common free rotation. Its static phase belongs in the leaf reading.

Compare two copies of the loading programme in an interferometer. In one arm the two junctions count $n$ more committed field comparisons after loading. In the other the same delay precedes loading. The comparison requires matched coherent controls and a common branch herald at output. A retained record of which arm serviced the pair first would destroy the interference. All common loading phases and the free vacuum phase cancel. The readers estimate real and imaginary parts on separate copies by signed counts. A clock delay here is local to these matched records. The simulation archive contains no such interference counts.

| Vacancy to double | Negative to positive junction | Static $G$ | Write work $W$ | Mean quanta | Zero quanta probability |
|---|---|---:|---:|---:|---:|
| 869 to 890 | 726 to 2080 | 1.561991 | 6.602571 | 4.722686 | 0.00889126 |
| 310 to 311 | 1598 to 726 | 1.627462 | 8.511017 | 7.092925 | 0.00083096 |
| 4263 to 4262 | 2080 to 1598 | 1.669166 | 11.075054 | 7.954426 | 0.00035110 |

## A first phase from work

Write $D$ for outward divergence, $C$ for oriented face boundary and $A$ for diagonal face area. The c3 step sends $B\mapsto B-hA^{-1}C^\mathsf T E$ then $E\mapsto E+hCB$ using the new $B$. It preserves $DE$ and the mean displacement quadratic

$$
Q=\frac{E^\mathsf T E+B^\mathsf T A B-hE^\mathsf T CB}{2\kappa}.
$$

A write of $d$ on seam $s$ adds $d(d+2E_s-h(CB)_s)/(2\kappa)$ to $Q$. Each route uses each seam only once. Thus $E_s-h(CB)_s$ equals its mean one round earlier, zero by preparation for the first write. The two owners can compare the oppositely signed readings on independent replicas. Their sum of write costs $W$ equals the final $Q$. The longitudinal part $G=\|D^\mathsf T\phi\|^2/(2\kappa)$ solves $DD^\mathsf T\phi=DE$, with one potential grounded. Only the junctions have nonzero divergence. The 1,678 faces have one constant relation, so their boundaries span all $6789-5113+1$ cycles.

Let $M=CA^{-1/2}$ and $M^\mathsf TM u_j=\lambda_j u_j$ with orthonormal $u_j$ and $\lambda_j>0$. Put $X_j=(M u_j)^\mathsf T E/\sqrt{\lambda_j}$ and $Y_j=u_j^\mathsf T\sqrt A B$. The c4 commutator is $[X_j,Y_j]=i\kappa\sqrt{\lambda_j}$. Completing the square as in the [small field test](PATH_CLOCK.md#full-field-calculation) gives a coherent amplitude for each displaced c5 oscillator,

$$
a=h\sqrt\lambda,\quad \theta=2\arcsin(a/2),\quad
\Omega=\frac{\sin\theta}{h},\qquad
\alpha=\frac{X-aY/2+iY\cos(\theta/2)}{\sqrt{2\kappa\Omega}}.
$$

One free step sends $\alpha$ to $e^{-i\theta}\alpha$. Hence $W-G=\sum_j\Omega_j|\alpha_j|^2$. The mean phase generator instead weights each occupation by $\theta_j/h$. Summing the independent Poisson occupation laws gives the field overlap $e^{-inhG}z(n)$ with

$$
z(n)=\exp\!\left[\sum_j|\alpha_j|^2(e^{-in\theta_j}-1)\right].
$$

At $n=1$ the full field phase is exactly $-hW$ modulo $2\pi$. Multiply the raw comparison by $e^{ihW}$ before taking its argument. The third route wraps across the principal cut. The formula at later delays retains the sine of each multiple angle.

| Service | $\lvert z(1)\rvert$ | $\arg z(1)$ | $\lvert z(2)\rvert$ | $\lvert z(3)\rvert$ | $\lvert z(6)\rvert$ | $\lvert z(1024)\rvert$ |
|---|---:|---:|---:|---:|---:|---:|
| 869 | 0.56555 | −1.68019 | 0.14534 | 0.03772 | 0.03623 | 0.013477 |
| 310 | 0.45127 | −2.29452 | 0.06954 | 0.01172 | 0.01833 | 0.004357 |
| 4263 | 0.31354 | −3.13530 | 0.02089 | 0.00166 | 0.00441 | 0.000843 |

The neutral branch exchanges the two weak labels, keeps both starting charges and gives $G=W=0$, $z(n)=1$. A charged preparation with no radiation anywhere on the component would also predict unit visibility while retaining the charged gradient. Selecting zero free quanta in a common output bank costs the probability $\exp(-\sum_j|\alpha_j|^2)$ in the first table, before other heralds. This selection requires an additional reader. No such selection enters the one-step work identity. The radiative phase depends on the route and cannot by itself identify a rest energy at either end.

## Independent sparse check

The [test](test_pair_radiation.py) assembles the dual Laplacian $L=M^\mathsf TM$ from opposite sides, drives $v=M^\mathsf T E$ and $b=\sqrt A B$ directly, and subtracts the cycle projection from the unpropagated path current to obtain $G$. Set $r=(v,b)$ and $\ell=(L^+v,b-hv)/(2\kappa)$, with the inverse taken modulo the null direction. Then $\ell^\mathsf T f(L)r=\sum_j\Omega_j|\alpha_j|^2 f(\lambda_j)$ with $f$ acting on each block. Compute $R_0=[L(I-L/36)]^{-1/2}r$ on the positive subspace and $R_1=(I-L/18)R_0-ihr$. The recurrence $R_{n+1}=2(I-L/18)R_n-R_{n-1}$ gives $z(n)=\exp[\ell^\mathsf T(R_n-R_0)]$ without diagonalization.

For the inverse root, the test bounds $1/64<\lambda\le12$ on that subspace. The upper bound follows from the absolute row sums of $A^{-1} C^\mathsf T C$. For the lower bound, scale $C^\mathsf TC-A/64$ to integers. At each pivot $p$, floor each entry of the update $xx^\mathsf T/p$ before subtraction, and subtract the neighbor count from each affected diagonal. The entrywise remainders have norm at most that count, so this gives a lower bound on the Schur complement. Congruence and induction bound the number of nonpositive directions above by the negative pivot count, one. The constant direction already accounts for it.

For $w=\lambda(1-\lambda/36)$, average $s/(w\cos^2 t+s^2\sin^2 t)$ over 48 midpoints on $[0,\pi/2]$, $s=0.6$. The exact integral average is $1/\sqrt w$. Its relative cosine coefficients are $2[(s-\sqrt w)/(s+\sqrt w)]^k$ at frequency $2k$. Only multiples of 96 in $k$ survive, bounding the relative quadrature error by $2(0.656)^{96}/(1-0.656^{96})<6\times10^{-18}$. This concerns quadrature alone. Including floating-point solves, the tests require agreement within $2\times10^{-11}$ on both energies, mean quanta and all five complex returns.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.pair_radiation"
python -B -m unittest "$pkg.test_pair_radiation"
~~~
