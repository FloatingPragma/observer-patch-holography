# Six spatial phases from one local echo experiment

**4874 can read the phase between two responders through a third.**
The smallest k gives two cells of separation. At the reserved pitch
1.8 radians per cell the predicted round-trip phase difference is 7.2
radians. The terminal readings agree. An intervening colour phase changes
that answer by 2.12 radians with no change to the clock schedule.

[Site and sign readings](phase_flight.json) · [Calculation](phase_flight.py) ·
[Five-write replay](test_phase_flight.py) · [Spherical comparison](../row_26/phase_volume.md)

## 2a · One clock, three independent marks

Use the [200-holder guide](../rest_reference/step.json) at Level 4, seed
2026120113, release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
These are simulated follow-ups. Start with colour 1 everywhere on the
path, zero internal flux. Each exterior component left after deleting
the path edges has room to balance its m active holders with
l = ceil(m/3) parked lowers and 3l−m positives. This uses 68 lowers
and 4 positives in total. Sum the integer charges along a spanning
tree to fix the exterior fluxes. Colour 3 has the same charge as 1,
so electric phases cancel throughout.

Use the [staggered appointments](../row_26/relay_slice.md) including
waits. The first counts at slots 96,98,100,102 are 19,17,19,17
respectively. Then add five local writes per sweep. Between cuts the
registered sequence equals even links followed by odd links. The test
also runs the original five priority layers with each launch, turn and
answer on the holder's own count. No alignment gate is needed.

* At its first appointment home 4874 prepares (1+3)/√2 in the colour
  basis. Prior turns leave the all-1 background unchanged.
* For terminal sweep n, independently choose one responder 4926, 4925
  or 4901 and prearrange a uniformly random appointment t from 0 to n.
  At it the responder multiplies colour 3 by +1 or −1 on separate
  copies. Use the [phase control](priority_phase.md), matched idle
  slots and no interim detection.
* At n, home reads X or Y in 1,3 with Y taking 1 to i times 3. Supply
  the preparation, gate slots, coherent reference, schedule and fresh
  copies. Count all attempts. Let p be the positive probability and
  form

      hₙ = iⁿ(n+1)[p(X,+)−p(X,−) + i(p(Y,+)−p(Y,−))].

Use n=0…95. The same rates serve every frequency. With U the one-marker
sweep, hₙ is iⁿ times the convolution of the outward and return
amplitudes. Indeed the difference of the two marking operators is twice
the site projector. The unchanged all-1 arm supplies the interference
reference. The factor n+1 undoes the random appointment average. The
calculation saves the first eight probability quadruples per responder
and all six weighted results. The test inserts the mark separately at
**every** appointment and checks the average.

## 2a · Local frequency calibration

On independent trials send at slot 96 or 97. Ask each of slots 94…99
for X,Y after the even layer or after both layers on the agreeing cuts.
These 24 complex means give the first-turn block and all three blocks
of the single-sweep impulse. Fourier summation with cell factor
−exp(ik), and multiplying the sweep by i, gives

    V(k) = i [[a,−b exp(−ik)], [−b exp(ik),a]] [[a,b],[b,a]],
    a=(1−i)/2, b=(1+i)/2,   cos ω = tr V/2 = (1+cos k)/2.

Choose 0<k<π and the eigenvalue exp(−iω). On its normalized ray, the
first site's population after both layers less that after the first
layer is the [rightward current](cell_current.md) per unit cell
population. The independent check gives sin k/(2 sin ω) cells per sweep.
This reconstructs a branch velocity from local transfer, with no
time-of-peak assumption. The pitch unit is a repeated two-slot cell.

## Why the phase differences give a length

Write Hₗ(z)=Σ hₙ zⁿ on the homogeneous continuation, with responder L≥1
cells to the right on the same sublattice. Put d=z+1/z−1 and choose
λ+1/λ=2d, |λ|<1. For |z|<1 the two legs are opposite Fourier
coefficients of the first diagonal entry of (I−zV)⁻¹. The carrier signs
cancel. The denominator is z(d−cos k), whose reciprocal has coefficient
λ^|L|/(z√(d²−1)) by the two-term spatial recurrence and the unit source
at zero. The numerator is 1−z(1+exp(ik))/2. Thus the two extra factors
are 1−z(1+λ)/2 and 1−z(1+1/λ)/2. Their product is z(1−z)²/2, giving

    Hₗ(z) = z λ^(2L) / (2(1+z²)).

**Discounted reading.** Fix λ=exp(−1.6+ik), take the root |z|<1, and
weight the recorded hₙ by zⁿ. This uses the local wave calibration and
the requested k, with no distance in the filter. The temporal angle of
z differs from ω. For any such discount the phase of Hₗ/Hₘ is
2(L−M)k modulo turns, identical to that of the outgoing boundary limit
z→exp(iω) from inside the disk. The common complex endpoint factor
drops out. Station-dependent phase shifts require independent calibration.

The shortest path touching a missing end link and returning to slot 96
takes more than 190 individual layers. Hence through n=95 the comparison
agrees exactly with the homogeneous continuation. Each convolution
coefficient has magnitude at most n+1 by unitarity. For r=|z| the omitted
tail is at most r⁹⁶[1+96(1−r)]/(1−r)². Add 4√2 ε/(1−r)² conservatively
for absolute error ε per raw probability. For each reading with error
budget e smaller than its measured magnitude |H|, allow asin(e/|H|)
radians. Add the two allowances for a ratio. Truncation costs below
1.1×10⁻⁹ radians here. At ε=10⁻¹⁰ the total is below .00027 radians,
assuming exact local calibration. These are precision targets.

**Independent short reconstruction.** If the responding sites are
within three cells, the normalized analytic function
2(1+z²)Hₗ(z)/z is a polynomial of degree at most six in λ. Use
z=2λ(1−z+z²)−λ²z at zero and the first seven hₙ after launch. The
coefficient check recovers the monomials of degrees 2,4,6. Evaluating
at λ=exp(ik) gives the same phases. This continuation requires the
bulk law and distance bound. The weighted absolute sum of decoder
entries including n+1 is 90400, so 2√2·90400 ε bounds the complex
error per normalized value. Neither method measures an undamped
stationary line on a finite reflecting chain.

## 2b · Two checks on the distance

The near phase compares 4925 with 4926. S compares 4901 with 4926.
At k=.1 assume a positive separation below π/(2k) cells to fix the
first turn. Use S/(2k) there to select the nearest turn at the other
pitches. The near comparison uses the one-cell interval 0…2π. The
last row is reserved from the calibration. All rows reuse one impulse
experiment, so they do not represent independent samples of noise.

| k | Near phase | S |
|---:|---:|---:|
| .1 | .2 | .4 |
| .4 | .8 | 1.6 |
| 1.25 | 2.5 | 5.0 |
| 2.2 | 4.4 | 8.8 |
| 2.9 | 5.8 | 11.6 |
| 1.8 | 3.6 | 7.2 |

The [immediate relay](../row_26/priority_echo.md) gives 6.5,10,16.5
writes from home. Its two increments 3.5 and 6.5 sum to 10, agreeing
with two cells at five writes per cell. Their unequal split rejects one
common proportionality on both intervals. As a separate control, give
4927 at slot 99 a minus phase on colour 3 at every subsequent full
sweep appointment. The reserved S changes by +2.12172 radians modulo
turns. A local intervention can therefore distort the phase ruler
without changing any of those appointments.

This establishes a one-dimensional phase comparison on prepared
material. Three-dimensional isotropy, identification of the same
geometric path, station gains, proper clocks and an independent source
response remain open. No light bending or gravitational strength is
inferred from the guide.
