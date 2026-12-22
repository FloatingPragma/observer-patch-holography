# Long-wave and end corrections on fresh native prisms

**Scope.** This development calculation records independent time and spatial signs on 320- and 768-dimer native prisms at scales 5 and 8. A separate 80-dimer critical prism supplies the reference speed. The cohorts are distinct from the reserved 64-, 144- and 576-dimer geometries. All probabilities and count banks are calculated on the native candidate with its specified material, shutters and active local guard. [Complete records](records.json) · [Count archive](counts.npz)

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

## What the observers recover

Each ruler count compares an actual two-unit arrival across one open contact with the same shuttered contact. Two consecutive contacts give one ordinary dimer step. An isolated exchange dimer records the elapsed time in each appointment class, including all private waits and all quarter-swap appointments. Independent one- and two-dimer quadratures give the material pulse angles $a,b$. The first critical reference line supplies the speed and the second checks it. The squared-gap and speed comparisons retain these count intervals throughout. The measured reference speed is $[0.01833128387,0.01833300146]$ dimers per exchange clock. [Replay](run.py) · [Clock and contact records](records.json)

The temporal scout reads the two signs at 131,072 appointments. It selects the fixed recorded ordinals in each arm. Separate zero-delay counts center the two triangular timers within the scout tag. A held temporal pair uses the physical clock for its additional lag. Two other banks compare the direction signs at disjoint even and odd sets of 16 receiver dimers against six source quadratures. Nearest-neighbor readings establish the spatial phase branch. Offsets at $2L$ dimers (four for the critical reference) sharpen the ordinary phase $q$ without relying on a model wavelength. The phase-clock pair is then reported as $k=Lq$ and $\Omega=L\theta/T$. All selected tags resolve on both measured banks. The receipt also preserves the complete scout and every original four-outcome count for the sampled stencils. [Acquisition and decoder](acquisition.py) · [Raw archive](counts.npz)

| Arm | Measured gapped waves | Waves with $0.15\le k\le0.50$ | Waves above $0.75$ | Strictly negative residue after the linear detuning correction |
| --- | ---: | ---: | ---: | ---: |
| Native ramp, 320 dimers | 10 | 7 | 1 | 6 |
| Native ramp, 768 dimers | 10 | 5 | 2 | 2 |
| Bounded alternate gap, 320 dimers | 10 | 7 | 1 | 6 |
| Bounded alternate gap, 768 dimers | 10 | 5 | 2 | 2 |
| Reduced unlike cost, 320 dimers | 10 | 7 | 1 | 5 |

All 50 lines intersect their exact lattice prediction and the signed second-order enclosure. All 12 native low waves reject the parabolic frequency tangent from the same calibrations. All 20 native waves reject using the critical speed unchanged at their independently measured current gaps. The highest native recorded phase reaches macro $k=0.8724$. The same-calendar reduced unlike cost retains adjacent handoff contrast above 0.08323 and misses all ten native forecasts. Each of its ten lines meets its own prediction using independently read angles. The held family has 131,208 comparisons with a simultaneous 1% failure allowance under the simulated count law. It uses $2^{56}$ draws per held sign law and certified signed source allowance $2^{-31}$. [Complete comparisons](records.json)

## A signed finite correction

Set $d=a-b>0$, $v=\sin a\sin b$, and call $v_0=\sin^2a$ the coefficient measured on the separate critical branch. The exact guard and interior signed recurrence yield

$$
\sin^2(\theta/2)=\sin^2(d/2)+v\sin^2(q/2).
$$

The ordinary material speed squared is $c_L^2=v\,d/(T_L^2\sin d)$. On the same intra-dimer pulse, the exact identity $v\,d/\sin d=v_0(d\cot d-d\cot a)$ isolates the linear drift. Put
$$
m_L=Ld/T_L,\qquad
c_{\rm lin,L}^2=v_0(1-d\cot a)/T_L^2.
$$
The ordinary squared frequency is compared with $m_L^2+c_{\rm lin,L}^2 k^2$. Its remaining speed contribution is negative and obeys
$$
\frac{d^2}{3}-\frac{d^4}{30}\ \le\ 1-d\cot d\ \le\ \frac{d^2}{3(1-d^2/6)}.
$$
Indeed, $\sin d-d\cos d=\int_0^d x\sin x\,dx$. Comparing $x-x^3/6$ and $x$ against $\sin x$ gives both estimates. The common phase rate $a$ comes from the same native pulse on both operating points and is checked by the isolated angle records. [Detuning identity and interval addition](PrismRefinement.lean) · [Small-angle lower and upper bounds](AngleRemainder.lean)

For the remaining lattice term write $z_0=\sin^2(d/2)$, $z_*=z_0+v\sin^2(q/2)$. The function $F(z)=4\arcsin^2\sqrt z$ has $4\le F'(z)\le 4/(1-z)$ and $0\le F''(z)\le4/(1-z)^2$. These follow by differentiating the integral for $\arcsin\sqrt z/\sqrt z$. The cosine remainder places $q^2/4-\sin^2(q/2)$ between $q^4/48-q^6/1440$ and $q^4/48$ in the acquired domain. Consequently the lattice difference $\Omega^2-m_L^2-c_L^2 k^2$ is negative here and its magnitude is bounded by
$$
\frac{L^2q^4}{T_L^2}
\left[v\left(\frac1{12}-\frac{q^2}{360}\right)-\frac{v^2}{8(1-z_*)^2}\right]
\quad\hbox{and}\quad
\frac{L^2q^4v}{12T_L^2(1-z_0)}.
$$
The first expression is its lower bound and is positive on every read interval. The second is the upper bound. The detuning and lattice intervals add with their signs. Their sum is $O(L^{-2})$ for bounded $k$ and $Ld$ when the independently timed $T_L$ stays positive. Among the native low waves the largest upper magnitudes are $5.721\times10^{-8}$ and $1.839\times10^{-8}$ in squared macro-frequency at the two scales. The quoted negative counts in the table require the independently read residue itself to fall below zero. The remaining reads intersect the theorem's negative interval at their available precision. [Finite interval implementation](material.py) · [Full read intervals](records.json)

## The free ends change the wavelength

The actual open comparator has two reversed tridiagonal blocks with unit off-diagonals after normalization. Their end diagonals are $\eta_+=\tan(b/2)/\tan(a/2)$ and $\eta_-=-\tan(a/2)\tan(b/2)$. Define $\psi(q,\eta)=\arg(e^{iq}-\eta)$ for $0<q<\pi$. The finite boundary rule is
$$
(N-1)q+\psi(q,\eta_+)+\psi(q,\eta_-)=j\pi .
$$
The left side is strictly increasing in $q$, since $d\psi/dq=(1-\eta\cos q)/(1-2\eta\cos q+\eta^2)>0$. It is increasing in each $\eta$ as well. The angle and fringe intervals therefore enclose an ordinal without using its frequency forecast. Each of the 50 gapped lines resolves a unique integer under this test, and each rejects replacing the observed phase by $q_D=j\pi/(N+1)$ in both the separate spatial and clock comparisons.

Write $p=\eta_+$ and $r=|\eta_-|=p\tan^2(a/2)$. The imaginary part of $(1-p e^{-iq})(1+r e^{-iq})$ has the sign of $p-r+2pr\cos q$. It is positive throughout this domain. The two component arguments have opposite signs and each magnitude is below $\pi/2$. Their sum lies between zero and $\pi/2$. Thus
$$
0<q_D-q<\frac{\pi}{2(N+1)},\qquad
0<\Omega(q_D)-\Omega(q)
\le\frac{L v\sin q_D}{T_L\sin d}\,\frac{\pi}{2(N+1)}
$$
on the observed $q_D<\pi/2$ branches. The latter uses the independently calibrated derivative of the finite clock phase. The source amplitudes and the measured $(q,\Omega)$ retain independent finite intervals. In the two native arms, the lower spatial shift limits are $9.63\times10^{-4}$ and $4.04\times10^{-4}$ radians per dimer. The falsifier places a shadow interval at the nominal $q_D$ with the same contact readings. It fails the unique-rank condition. [Exact open form](../confirmation/finite_source.py) · [Endpoint replay](material.py)

## What the gap and guard establish

The native ramp has $Ld=\mu(1+1/[4(L+1)])$ with $\mu=1/16$. Its count-inferred present gaps are respectively $[0.0095728472,0.0095729533]$ and $[0.0094451806,0.0094453492]$. Both differ from the common limiting gap $[0.0091899804,0.0091899821]$. The exact schedule fixes the approach of $Ld$ to $\mu$. The native return argument controls the full clock drift as the active dwell approaches critical duty. One explicit cofinal geometry containing both measured panels is $N_L=32L\lceil L/3\rceil$. Along it the independently calibrated speed and vanishing mesh $L/N_L$ entail the common shell with a single rest phase frequency. All 20 recorded native lines meet its finite mass, speed and lattice allowances. At other scales these are implications of the finite native theorem. A different experimental family requires a measured limiting gap, a common ruler and clock conversion, and a densely resolving bulk. A ratio of macro clock and ruler scale factors that tends to $\lambda$ multiplies the inferred speed by $\lambda$.

On the alternate schedule $Ld$ is $1/20$ at odd $L$ and $3/40$ at even $L$. This is bounded on all lengths. Both measured alternate branches move and satisfy the same finite comparator and correction with their own ingredients. Their macro gap intervals are $[0.0073519383,0.0073520440]$ and $[0.0110278923,0.0110280612]$. The exact cofinal alternate schedule gives two distinct mass limits with the same speed. The boundedness hypothesis controls the detuning; convergence of the measured macro gap selects one limiting mass. The framework supplies neither one numerical rest gap nor a specific exterior timetable through boundedness alone. [Separated-gap proof](PrismRefinement.lean) · [Alternate branch records](records.json)

The native mixed-degree echo restores each allowed amount record through its calibrated return phase. A matched offset to only the shuttered private phase produces a small amount-refusal probability. At offset $2^{-24}$ radians, the actual three-dimer columns for the longer arm differ in admitted operator norm by about $6.57\times10^{-11}$ even though the maximum sharp-start amount refusal is about $2.88\times10^{-21}$. The sharper phase premise is why an exact calibrated native guard participates in the derivation. Pure amount retention is also shared by the mobile changed-contact control whose frequencies differ visibly. Within the guard, the two-time signed statistic is independent of the admitted orientation preparation. [Actual native phase control](guard_error.py) · [Preparation independence](../source_preparation/README.md)

For a robust instrument variant, let $J$ include the admitted word register and let $V$ be its exact guarded one-period action. A per-period bound $\|UJ-JV\|\le\epsilon$ gives $\|U^nJ-JV^n\|\le n\epsilon$ by telescoping. The complete signed comparison changes by at most $2n\epsilon$ for a norm-one read and admitted preparation. Two signed triangular timers of size $M$ have expected sum of absolute delays at most $2M/3$. Thus at additional lag $\ell$ the score budget admits a worst-case guard allowance $2(\ell+2M/3)\epsilon$. For the largest lag cap here, the conservative sufficient per-period error is about $2.85\times10^{-16}$ to match the statistical/source score radius. If all four waits have per-rail phase error at most $\delta$ across $f$ degree-five rails, the bound $\epsilon\le4f\delta$ gives a conservative sufficient tolerance about $9.29\times10^{-20}$ radians on the large guide. These are sufficient bounds for the chosen long-timer reader. Applications with a perturbed physical implementation require an independently certified coherent error or a redesigned timing aperture. The exact supplied native columns meet the algebraic guard premise.

## Reproduce the records

An independent reader reconstructs all 50 gapped time and spatial readings directly from the sign counts. It diagonalizes the open tridiagonal chain and finds exactly one mode in each measured spatial interval. Every corresponding clock agrees, and cyclically mispairing the clocks and wavelengths fails all 50 cases. [Independent count and end-mode check](check_counts.py)

From the workspace root, use Python 3.12 and the RER virtual environment with NumPy, SciPy and mpmath. The runner also works from its mirrored location under the RER Row 30 packet. The ordinary replay decodes the saved count archive. Full reacquisition regenerates and compares every count bank.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
runner=openwave/row_30/local_research/run.py
reverse-engineering-reality/.venv/bin/python -I -B -W error "$runner"
reverse-engineering-reality/.venv/bin/python -I -B -W error "$runner" --negative
reverse-engineering-reality/.venv/bin/python -I -B -W error "$runner" --reacquire
~~~

Run the two Lean files with the RER Mathlib environment, for example `lake env lean ../../openwave/row_30/local_research/PrismRefinement.lean` and `lake env lean ../../openwave/row_30/local_research/AngleRemainder.lean` from `reverse-engineering-reality/Lean`. The raw count archive is about 10.6 MB. Its exact file digest and a separate hash of the uncompressed original count arrays appear in the receipt. [Executable proof chain](run.py) · [Source refusals and enrolled outcomes](source_audit.json)
