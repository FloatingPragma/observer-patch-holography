# Can the circulating charge be weighed by its response to a phase?

Observer **1557806148** releases one negative lower on a closed six-receiver circuit. Its inverse equilibrium response is **1.197107 to 1.197114** in neutral-clock and contact units. The phase source and all three radiative modes remain connected. Halving the charged exchange gain raises the result to **3.51644 to 3.51648**. This measures a response of the circuit. Three further comparisons exclude interpreting the applied phase as proportional to mechanical momentum on one relativistic mass shell.

## What the observer supplies

Use the balanced launch in the [six-receiver test](PATH_CLOCK.md) on a replica of the Collider booking in `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit the prefix 155780. In order the addresses are 6168, 6192, 6148, 6856, 6904, 6884. Close the final contact back to 6168. Keep the upper at 6150 and the three colours at 6169, 6886 and 6887. The owners read opposite electric transfers on a sharp swap. A winding returns every label but writes three times the oriented central face boundary up to orientation. The [calculation](circuit.py) verifies the signed change on all 36 links, including both nonradiating circulation directions.

Use the [simultaneous release](RELEASE.md) with the principal free rotation frequencies $\nu_j=\theta_j/h$, $h=1/3$. Start the parked lower with the nonradiating part of its balanced field and the radiative vacuum. Replacing the balanced radiative mean by that vacuum is part of the preparation. Let $V_i$ be the nonradiating squared norm divided by 36, $F=\sum_j\nu_j N_j$, and $U$ the forward cyclic shift accompanied by the arc's full Weyl displacement. In the [path coordinates](PATH_CLOCK.md#full-field-calculation) the displacement is the signed electric increment projected on the three axes and divided componentwise by $\sqrt{36\Omega_j}$. A winding displaces the vacuum by norm 0.81762695. Identifying the final field with the initial field would remove a measurable record.

The extra phase $q$ per forward swap is a controller setting. Its sign reverses on reverse swaps. A control on the complete six-hop route with the phase on or off gives a relative phase $6q$ since both histories leave the same field. One pitch means one successive contact. No distance on the ambient sphere is inferred. The calibrated combined generator is

$$
H(q)=F+V+J-\tfrac J2(e^{iq}U+e^{-iq}U^\dagger).
$$

$J$ is the gain in neutral dimer units. The bookings, the coherent phase and the operation that holds or releases the lower are supplied. The archived journal has no clock acquisition for this experiment. A different lift of the isolated field step can change the curve, as in the [two-seat control](DIMER.md).

## Two measurements of the line

Write $E(q)$ for the lowest line. Stationarity gives $E'(q)=\langle H'(q)\rangle$. On one of two alternating matchings measure the oriented swap with relative phase $q-\pi/2$ in its two parity outputs. More explicitly the measured involution has forward element $-i e^{iq}D(z_i)$ and the adjoint reverse element on each matched pair. Average the two panel means and multiply by $J$. Their sum before averaging contains every edge once, so this is the current $E'(q)$. Equal flows across every cut follow from stationarity of each site probability. The response to a small change of bias after equilibration differs from the response read immediately on the original line.

| Charged gain | Immediate slope | Equilibrium slope $E''(0)$ | Current at $q=0.2$ |
| ---: | ---: | ---: | ---: |
| 1 | 0.968174 | 0.835345 | 0.157782 |
| 1/2 | 0.459091 | 0.284377 | 0.049436 |

Entries are central calculations. The response bounds are below. At unit gain removing the radiative displacements alone gives slope 0.86249. Flattening $V$ alone gives 0.97445. Removing both gives exactly 1 by the six-site Fourier sum. Thus the spread reflects both the supports and the field response. The many-body term common to all positions cancels.

A second reader times the release against the parked input of energy $V_{\rm home}$, using equal overall durations. For each of four biases $0,0.1,0.2,0.3$ use the uniform duration filter of the [whole-chart test](RELEASE.md), with 1,024 choices of duration and four repetitions. Program all parked steps first. Add one coherent choice of $2^k$ extra released steps versus the same number of parked steps. This ordering keeps the parked input an eigenvector throughout the initial wait. On each release line both arms have identical filter weights, and after the filter flags the relative phase measures $h2^k(E-V_{\rm home})$. Only the durations are in superposition. All trials use the same total length at each $k$.

The lower bound on success exceeds 0.0648 at unit gain and 0.0247 at half gain. Include all rejected heralds in planning the exposure. The off-line spectral fraction is below $8.0\times10^{-10}$ in every setting. This uses the finite gap below, the squared sinc bound for the passband, the inverse sine bound on the other lines and the [sixteenth moment estimate](clock.py) above 18. The first possible alias window begins above 18. Bias does not affect that moment bound since each hopping coefficient enters in absolute value.

For $k=0,\ldots,20$ count 4,096 independent heralds in each of two sign panels measuring the real and imaginary parts, with orientation chosen to report positive elapsed phase. A union bound over the 336 means at both gains gives joint coverage at least 99%. The complex error radius is
$2\sqrt{\log(2\cdot336/0.01)/4096}+2p$ for contamination $p$. For a unit phasor the angle error is bounded by the arcsine of this radius. The first turn uses the isolated principal band. Each successive reading is unwrapped nearest twice the last one because three angle errors sum to less than $\pi$. The decoder rejects a lost contrast or inconsistent turn. The [seeded counter](circuit.py) uses the central line alone to exercise that algorithm. The worst-case comparison below covers all counts on the confidence event, including the other lines.

## A test with two adjustable physical scales

Take $K(q)=E(q)-E(0)$. At unit gain the three positive differences are 0.00415114, 0.01626558 and 0.03502281. Suppose the imposed phase measured momentum up to any common factor. For any rest energy $R$ and speed, a positive relativistic shell would then give $K^2+2RK=bq^2$ for the same $b>0$. Hence $q^2/K$ must be affine in $K$. Allow the complete widths of the decoded intervals on either side of every true line, then subtract the common zero. At unit gain the first secant slope lies between **4.07 and 4.22** and the second between **5.87 and 5.92**. At half gain the respective ranges are **92 to 97** and **139 to 141**. They cannot agree. This exclusion concerns the three imposed biases and the work of the entire release. A freely translating carrier with an independently measured recoil would pose a different test.

## Why the oscillator cutoff does not set the result

Project onto at most six total quanta. Use the exact real displacement matrix elements there. Write $T=e^{iq}U$, $P$ for the projection and $Q=I-P$. For trial columns $v,w$ in $P$,

$$
\|Q(Tv+T^\dagger w)\|^2
=\|v\|^2+\|w\|^2+2\operatorname{Re}\langle w,T^2 v\rangle
-\|P(Tv+T^\dagger w)\|^2.
$$

The middle term uses the sum of two successive kicks before any projection. This controls every omitted occupation. For a normalized ground trial $f$ of mean $\mu$, compute the full residual $r$ by this identity and the residual in $P$. The [vacuum Schur bound](release.py) gives a lower bound on the first excited line at zero. Subtract $2J|\sin(q/2)|$ for the bias perturbation and then $\mu$ to get a strictly positive separation $d$. Temple's inequality and spectral projection give $\mu-r^2/d\le E\le\mu$ and angle sine at most $s=r/d$. A lower bound on the launch amplitude follows by subtracting $\sqrt2 s$ from the trial amplitude. The uncertainty of the current in the exact line is at most $2Js$. A filtered panel adds at most $2J\sqrt p$ by trace distance.

At zero choose a real ground vector $g$, write $H'=iA$, $H''=M$, and solve for a real trial $y$ for the imaginary derivative. The stationary energy curvature is the minimum over real $y$ of

$$
\langle g,Mg\rangle+4\langle y,Ag\rangle+2\langle y,(H-E)y\rangle .
$$

Indeed $A$ is antisymmetric and $Ag$ is perpendicular to $g$. Completing the square on that complement bounds the excess by $2\|(H-E)y+Ag\|^2/d$. In the projected solve replace $g,E$ by $f,\mu$. With $a=r^2/d$ this changes the functional by at most $2Js+4\sqrt2 Js\|y\|+2a\|y\|^2$ and the residual norm by at most $a\|y\|+\sqrt2 Js$. The omitted part of the derivative residual uses the same identity with $v=y+f$, $w=y-f$ and prefactor $J/2$.

These inequalities are evaluated in floating point with a $2\times10^{-13}$ allowance on the squared leakage and $10^{-11}$ on the line. They are numerical bounds without directed rounding. An [independent calculation](test_circuit.py) exponentiates finite oscillator generators on a Cartesian grid, puts the entire phase on the closing link, and differences its energies to check both slopes and currents. Reproduce both from the [experiment index](README.md#reproduction).
