# Two neutral stars with the field running

**The first change of motion reverses sign.** Two identical compact stars are released together, the field advances and both are released again. At the first wavefront the receiver moves outward relative to its isolated run at 89 pitches and inward at 109. For this comparison the leading term oscillates and its envelope falls as $R^{-5/3}$. A second test runs weak exchanges every field step. It identifies a small but strictly positive departure coefficient that prevents ordinary differentiable continuation of the resting stars into a mobile stationary band.

[Movement](flight.py) · [Readings](flight.json) · [Repeated openings](aliases.py) · [Coefficients](aliases.json) · [Checks](test_field.py) · [Scalar algebra](Flight.lean)

## Which carrier survives the change of clock?

Use the same vacancy background, lower of charge $-3$, three positive colours in the symmetric sum, trivalent plane and exchange plus mismatch as in the [two-carrier experiment](../NOTE.md). Each station chooses the centre of its own four-stock star. The two centres have the same sublattice and differ by $R$ Bravais pitches along the first axis. Any other stations in the neighbourhood contribute their terminal stock readings. No report selects a photon sector.

The [registered field step](../../../../../../../../SPEC.md#declared-construction) now runs. One paired record advances c2 with $h=1/3$, c4 action unit 18, no extra sector phase and the c5 transverse vacuum before preparation. The electric price and magnetic shear belong to that step. At each material opening apply the all-contact hand
$$
 H_m=\sum_{ij}[(1-S_{ij})/2+8(n_i-n_j)^2].
$$
Do not additionally charge the parked-field $E^2/18$ during an opening. This choice tests separated material exposures and c3 field counts. Identifying one with proper time is open.

The [sharp-string band](../../NOTE.md) used orthogonal electric strings. That argument does not apply to the transverse oscillator vacuum. Start from the lowest static charge price for the same matter inventory. At one lower, the three outward readings sum to $-3$. The sum of their squares is at least three with equality exactly at $(-1,-1,-1)$. Equality in the total price forces all other links zero and places the colours on the three neighbours. This electric mean is already a compact gradient. For two nonadjacent lowers these bounds add. Adjacent lowers need $-6$ across four outer edges and cost at least nine. Thus two distant stars are simultaneous exact minima, with no static cross price. The c5 fluctuations are common to these words.

Each star now has six colour-to-vacancy exits with write $q=-1$ along the outgoing edge, and three lower-to-colour swaps with write $q=4$ from centre to leaf. The longitudinal unit projector on a honeycomb edge has diagonal $2/3$. Its transverse complement has trace one per three edges by the one active face mode per cell and rotation symmetry. The change in squared longitudinal norm is $q^2(2/3)$ plus the cross with the old gradient, zero for exits and $-8$ for internal swaps. Divide by 108 for the c4 phase gaps $\delta_1=1/162$ and $\delta_4=2/81$ per field record. The other star adds nothing to these gaps.

## Unconditional motion after an electric signal

Take material exposures $a,b$ with $n$ field records between them. Pool the four occupied positions near B and project their centroid along the baseline, positive away from A. For definiteness use positions within four hops of B relative to its centre, counted with weight $1/4$ and zero outside. Keep every terminal outcome. Subtract a run with A absent. Let $V_n$ be the coefficient of $a^3 b$ in that difference. This is a change of initial velocity at the second opening. It is the first possible effect of A on B for these separated preparations.

Use the [electric pilot](../../../../../composite/field_release/README.md#the-retarded-comparison) $Y_{uv}(n)$ equal to the sum of the receiving seam readings at lags $0,\ldots,n-1$ after a unit initial electric impulse, divided by 108. Orient both edges along their swaps. For one contact define $d_n=\int e^{-in\theta}\,d\nu(\theta)$ with the displacement measure below. Set
$$
 C_n=\exp(d_n-d_0-in/162),\qquad
 x_{uv}=2q_uq_vY_{uv}(n).
$$
Then for the six vacancy exits $v$ at B with signed hop projections $b_v$, and **all nine** moves $u$ at A,
$$
 V_n=\frac1{32}\sum_v b_v\sum_u
 \operatorname{Re}\{C_n(e^{-ix_{uv}}-1)\}.
$$

Indeed, after the first opening the A alternatives have probability $a^2/4$ apiece to this order. Tracing over A leaves the compensating negative weight on the unchanged alternative. Every two-swap return has zero net write. All other A histories through this order end with distinct labels from the opening and cannot interfere with it. The linear response in $b$ depends only on B edges. There, an early and a late vacancy swap interfere with amplitudes $ia/2,ib/2$. Their overlap is $C_n e^{-ix_{uv}}$ by the longitudinal plus transverse pilot identity. Their position difference is $b_v/4$. Internal B swaps preserve the centroid. A response at B needs at least one earlier B hop, hence the stated order. The mismatch price is diagonal and drops out of this coefficient. The sum of A writes is a gradient confined to the star and its exits. Therefore $\sum_u x_{uv}=0$ at every remote B at every lag. The replay subtracts this zero before evaluating the trigonometric terms.

[Independent check](test_field.py) advances the electric and magnetic arrays directly and compares all 54 transfers and the two complex arms. Before any pilot arrives the change vanishes exactly. At 32 pitches it is $+1.488\,10^{-8}$ at 79 records and $-1.046\,10^{-8}$ at 85 records. The two exposures use no source sign switch, unlike the [earlier interference preparation](../../../../../composite/field_release/README.md). These are simulated means and zero-exposure coefficients, with no bound on physical sampling errors.

**An unknown long wait erases this term.** Write $L_{uv}$ for the off-site longitudinal projector between the two unit edges. On the plane $Y_{uv}(n)=n L_{uv}/108+o(1)$ at fixed separation by the Riemann–Lebesgue lemma. The transverse angle density is integrable, by Cauchy–Schwarz on the two single-edge spectral measures. Also $d_n=o(1)$. Each subtracted cosine therefore has frequency $1/162$ or $1/162+2q_u q_v L_{uv}/108$, up to a vanishing error. For all sufficiently distant pairs $|L_{uv}|<1/12$ by the dipole estimate below. Even with the four-unit swap all these frequencies then lie strictly inside $(0,2\pi)$. Thus $N^{-1}\sum_{n=1}^N V_n\to0$ at each such fixed separation. This is a uniform mixture over waits on independent copies. Sustained exchange during the wait would be a different experiment.

## The first front

Use $n$ within a bounded number of records of $R/c$, $c=1/\sqrt6$. In the [regular plane kernel](../../../../ASYMPTOTIC.md#2-uniform-bound-on-the-regular-lattice), take the imaginary part including the longitudinal term. Let $l$ be the product of the two **dual** bond projections on the baseline $N$. Write $RN+\Delta$ for the midpoint separation and $D=\Delta\cdot N$. With $K= (\sqrt3/2)/(4\pi\,18\,(3/2)^{3/2})$, $\beta=7/288$ put
$$
 I(s)=\int_0^\infty z^{-1/2}\sin(sz-\beta z^3+\pi/4)\,dz,
 \qquad I(0)=\frac{\Gamma(1/6)}{6\beta^{1/6}},\quad
 I'(0)=\frac{\Gamma(1/2)}{3\sqrt\beta}.
$$
Scaling by $\beta z^3$ gives the two gamma integrals. For each oriented pair the needed estimates are
$$
 Y(\Delta)=\frac{K l I(0)}{\sqrt{2\pi}R^{2/3}}+o(R^{-2/3}),\qquad
 Y(\Delta)-Y(-\Delta)=
 -\frac{2D K l I'(0)}{\sqrt{2\pi}R}+o(R^{-1}).
$$

Here are details for the oscillatory limit. The axial midpoint convention uses $4\sin(k\cdot u/2)\sin(k\cdot v/2)/(36\lambda\Omega)$ with unit dual directions and the Fourier normalization in the linked kernel. Outside a small neighbourhood of zero there is no stationary point for these lags. Indeed
$|\nabla\theta|^2/c^2\le(1-\lambda/12)/(1-\lambda/36)$
by the tight frame of the three axes and $\sum\sin^4(k\cdot u/2)\ge (\lambda/4)^2/3$. On the torus integrate by parts there. The longitudinal part is $O(R^{-1})$ and its offset difference $O(R^{-2})$ by the same kernel estimate.

Near zero use polar radius $r$. The radial measure removes the amplitude singularity. For the difference include the extra factor $2i\sin(k\cdot\Delta)$, of order $r$. On $r<1/R$ the two contributions are $O(R^{-1})$ and $O(R^{-2})$. Else apply angular stationary phase with parameter $Rr$. The two critical directions are near $\pm N$, smoothly perturbed by $O(r^4)$ since $\theta=cr(1-\beta r^2+O(r^4))$. The angular error integrates to $O(R^{-1})$ and $O(R^{-3/2})$ respectively by integrating $(Rr)^{-3/2}$ with the same extra powers of $r$. The forward direction contributes at most those orders by radial integration by parts, since its phase derivative has size comparable to $R$.

The backward contribution has factor $\sqrt{2\pi/(Rr)}e^{i\pi/4}$ and phase $(cn-R)r-\beta cn r^3+O(Rr^5)$. Its directional factor tends to $l$ and the offset difference supplies $-2iDr$ to first order. Put $r=z/R^{1/3}$. The scaled phase derivative has magnitude bounded below by a constant times $z^2$ for $z$ large on the small patch, with second derivative $O(z)$. Integration by parts thus bounds the tails above $Z$ by $O(Z^{j-5/2})$ for $j=0,1$ after scaling out the leading powers. This proves the two limits. Offsets in the difference are paired by actual reflected edges, so the Fourier products are periodic outside the patch.

Reflect the entire local inventories across the vertical through their centres. This changes $b_v$ to $-b_v$. The reflected pilot has the same axes as the original after reversing its separation vector and reflecting coordinates, with offset $-\Delta$. The field kernel is even in the separation for fixed axes. The constant quadratic part therefore cancels before taking any remainder estimate. For the first offset moment
$$
 \sum_{u,v} b_v q_u^2 l^2 D=27/4.
$$
The source squared weight is $(16+2)(1+1/4+1/4)=27$. At B four exits have $|b_v|=1/2$ and dual projection squared $1/4$. The two groups of each sign have mean axial midpoint offset $\pm1/2$ relative to the centre, giving the factor $1/4$. The cubic remainder is $O(R^{-2})$. As $d_n\to0$, the result is
$$
 \boxed{V_n=\frac{27 e^{-d_0}K^2 I(0) I'(0)}{64\pi}\,
 R^{-5/3}\cos(n/162)+o(R^{-5/3}).}
$$
The coefficient is approximately $3.79085\,10^{-6}$. Both signs occur arbitrarily far away since $\sqrt6/162$ is incommensurate with $2\pi$ and rounding the lag changes the phase by at most $1/324$.

| Pitches | Paired records | $V_n$ | Ratio to leading term |
|---:|---:|---:|---:|
| 20 | 49 | $+2.9802\,10^{-8}$ | 1.214 |
| 89 | 218 | $+5.1124\,10^{-10}$ | 1.072 |
| 109 | 267 | $-1.2536\,10^{-10}$ | 1.064 |
| 198 | 485 | $-5.8121\,10^{-10}$ | 1.043 |
| 247 | 605 | $-3.3342\,10^{-10}$ | 1.031 |

The table favours distances with small lag rounding. At 39 and 59 pitches the leading formula misses by 33% and 27%. Retaining the lag offset $s=(cn-R)/R^{1/3}$ in $I(s)I'(s)$ reduces these errors below 12%. This comparison concerns the first signal. It gives no steady acceleration.

## Can one continue a resting band with a weak opening at every record?

Write the one-step unitary as $U(g)=D_f\exp(-igH_m)$ with $D_f$ the c4 field step, and start at a compact minimum with the vacuum. A single departure in any of $N$ equal openings ends on the same marked material word, with field records added coherently. The coefficient of $g^2$ in its probability is
$$
 B_q(N)=\tfrac14\int\left|\sum_{j=0}^{N-1}e^{-ij(\delta_{|q|}+x)}\right|^2
 d\mu_q(x),\qquad
 \mu_q=e^{-q^2 d_0}\sum_{l\ge0}\frac{q^{2l}}{l!}\nu^{*l}.
$$
This follows from expanding the exact displacement overlap $\exp(q^2(d_j-d_0))$. Each one-body exit identifies its canonical parent uniquely. With two sufficiently separated centres the other inventory stays intact at this order. Thus the coefficient for either carrier is unchanged by the distant one and produces no signed centroid change. The three internal and six outward images are all retained. The remote comparison in the first experiment goes beyond this order.

For clarity, $\lambda=6-2\cos u-2\cos v-2\cos(u-v)$, $\Omega=\sqrt{\lambda(1-\lambda/36)}$, $\theta=2\arcsin(\sqrt\lambda/6)$. The [one-edge displacement measure](../../../../cold/source/history/after/NOTE.md#does-the-gain-settle-at-large-range) is the uniform torus measure weighted by $1/(108\Omega)$ after axis averaging. Since $d\lambda/d\theta=6\Omega$, its density is $f_\lambda/18$. To compute $f_\lambda$ condition on $z=\cos^2(u/2)$. Then $\lambda=8-4z-4\sqrt z\cos(v-u/2)$. With $b=(\sqrt{9-\lambda}-1)^2/4$ and $c_*,d_*$ the ordered pair of $1,(\sqrt{9-\lambda}+1)^2/4$,
$$
 f_\lambda=\frac1{4\pi^2}\int_b^{c_*}\frac{dz}{\sqrt{z(z-b)(c_*-z)(d_*-z)}} .
$$
The [replay](aliases.py) evaluates the complete elliptic integral after splitting at $\lambda=8$. The density is positive throughout the open band and has only a logarithmic singularity.

**A strictly positive coefficient at one full turn.** The zero through five quantum sectors stay separated from a full turn. Six quanta can contribute because the **positive material detuning** reduces the required photon sum below $2\pi$. The squared geometric sum divided by $N$ is the Fejér kernel. Hence
$$
 \lim_{N\to\infty} B_q(N)/N=
 \frac\pi2 e^{-q^2 d_0}\sum_{l\ge6}\frac{q^{2l}}{l!}
 \sum_{m\ge1}\nu^{*l}(2\pi m-\delta_{|q|})>0,
$$
where the powers on the right denote densities. The periodized density is square integrable, so its second convolution is bounded and continuous. Subsequent convolutions increase the uniform bound by at most the mass $d_0$ per factor. This justifies the limit term by term. For a lower bound keep just six. On $\theta\in[\pi/3-\delta_{|q|},\pi/3]$ one has $d_*=1$ and $z(1-z)\le1$. Thus $\nu(\theta)\ge1/(72\pi)$ by the arcsine integral. The volume of the remaining simplex of deficits from the top is $\delta_{|q|}^5/5!$. Using the linked bound $d_0\le\pi\sqrt2/(216\sqrt3)$ gives the lower bounds below.

| Departure | Proved lower bound per opening | Numerical estimate | Two field steps per opening |
|---|---:|---:|---:|
| Colour to vacancy | $1.20\,10^{-30}$ | $2.81\,10^{-21}$ | $1.50\,10^{-11}$ |
| Lower and colour | $1.72\,10^{-20}$ | $7.55\,10^{-13}$ | $9.52\,10^{-7}$ |

The estimates sum Fourier coefficients for up to fifteen quanta and 2047 lags. At cadence two use every second lag and start at three quanta because the angles double. The largest term at the original cadence comes from seven quanta. Halving the quadrature and lag counts changes the totals by less than 0.05% at both cadences. These are numerical sensitivity checks. Parking the transverse motion at fixed detuning gives a bounded geometric sum and zero limiting rate. On finite charts the discrete angle arithmetic can differ. The regular plane limit here comes first.

**Stationary continuation fails at first derivative.** Suppose a normalized differentiable eigenvector of $U(g)$ continued a canonical minimum at zero. Projecting the differentiated equation on a specified exit would require the one-swap output divided by $1-e^{-i(\delta_{|q|}+x)}$ to have finite norm. The continuous strictly positive six-quantum density near the turn makes its norm squared infinite. The same argument applies to a differentiable invariant embedding of the separated minimum space by differentiating its intertwining equation and taking a canonical input. Mixing translated single-star openings cannot cancel this term since the outward word has a unique parent. Its lower fixes the centre, two original leaves are still present, and the missing leaf and one new colour fix the exchange. The obstruction also holds in a fixed one-body momentum fibre, where the material address can absorb any photon momentum at zero exchange. The assertion concerns differentiable continuation through these vacuum minima. It gives no finite-rate lifetime and does not exclude a different preparation, a nonanalytic branch or joint motion on a different hand. An average at fixed total exposure $gN$ still loses the order-$g^2 N$ coefficient as $N$ grows.

Thus a propagating field does produce a distant movement response. Its sign at the first arrival and the obstruction to a stationary perturbation both matter. A sustained attraction for freely moving masses on this law with calibrated strength remains open.

### Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair.field
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/dispersion/recoil/pair/field
for j in aliases flight; do python3 -B -W error -m "$m.$j" --verify; done
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Flight.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
