# What can two planar phase readers measure?

[Paired experiment](README.md) · [Planar commands](planes.py) ·
[Angular measurements](response.py) · [Reversal](CARRIER.md)

## From two sightings to loop phases

Let i,j denote bookings. Subtract the initial mean
position. Keep that origin for the finite pulses.
Write L = Y−Z and R = Y+Z. Supply a phase on the
lower with

    Aᵢⱼ = B · (xᵢ × xⱼ)/2.

The phase round a triangle is B dotted with its
oriented area. This sets the circulation convention and
units. The apparatus controls B. Its equality to a
physical magnetic field in laboratory units is open.
With separated phases on (X,L) and (X,R), the two
signed planar areas give the Z plus Y and Z minus Y
components respectively. Sums and differences thus
give the Y and Z commands.

There are 6395 four-step rectangles in the survey
changing L and R alternately. The first uses reports
0,5,4,6. On each, every reciprocal phase restricted to
one plane cancels its own reverse. The X area is ±1/2.
This excludes a sum of two independent planar phases
even allowing a change of origin or a point gradient.

The missing component is

    (Lᵢ Rⱼ − Rᵢ Lⱼ)/4 = (Lᵢ ΔR − Rᵢ ΔL)/4.

Each doubled difference is in {−2,−1,0,1,2}. One
reusable five-value record suffices. For a booked move
write the doubled R change by cyclic addition to zero.
Use this value with the left reading to give phase
Bₓ Lᵢ (2ΔR)/8 on the lower. Undo the addition. Exchange
the roles and reverse the sign for the second contribution.
The [phase route](../echo.py) supplies coherent access
to the lower at both ends. No change of the internal
two-state basis is commanded. Reversal uses the adjoint
phase. The transient record and its erasure are supplied
operations. Leaving a path log changes the comparison.
The replay calculates each score from its own optical
terminal table and checks the joint result against
all 56458 route areas.

## What does the price predict?

Let P project to the [lowest pair](LAW.md). Prepare a
column there, apply the scalar phase setting and compare
work on fresh copies. For the three unit fields project
the derivative of H at zero onto P. The result is a
traceless Hermitian two by two matrix by time reversal.
Write it as Mₐ·σ in any one basis. The derivative in
the code differentiates the link factors and both
occurrences of each current. The small independent test
differences the rectangular detector instead. A point
gradient has derivative i[χ,H], which vanishes between
equal-energy columns. Translating the origin changes
no projected derivative. With the currents separated,
the projected slopes vanish in all three directions.

The basis-independent readings are the Gram matrix
MMᵀ and the signed volume. The singular values of M
are the extreme and intermediate half-splittings per
unit field strength. With no charge on missing directions
they are .006952, .003468 and .002286. With the wall
they are .104795, .076669 and .069040. Two planar
controls give the two independent rows Y,Z. In the
first setting their normalized cross product has dot
product −.95904 with the normalized X row. Ordering
two planar operations therefore tests an additional
direction without reproducing the physical X command.

Hold out B = ±(2,1,2)/(3 × 256). For a positive direction
n let F(B) be evolution for eight counts compressed
between the input and final P records, relative to the
unperturbed evolution. Form the signed quadrature

    C(B) = (F(B)†−F(B))/(2i),
    R(n) = [C(B)−C(−B)]/2.

The first derivative predicts R(n) = (8/256) nᵀM·σ to
first order. The [calculation](response.py) instead
evolves the full columns with both finite settings.
The figures use operator norms, with the common factor
8/256 divided out. Error compares matrices before
taking their norms.

| Missing directions | Forecast | Measured by evolution | Relative error | Largest escape from P |
| --- | ---: | ---: | ---: | ---: |
| Inactive | .005507416 | .005507452 | .00000657 | .00000419 |
| Charged | .089830358 | .089829991 | .00000412 | .00000178 |

These are calculated amplitudes. The small prediction
error does not measure the cost of obtaining the required
frequencies. At eight counts the nominal signed signals
are only .0001721 and .0028072.

## A comparison using the order of the pulses

Obtain R without a choice of spin basis. Supply a coherent
choice among the two field signs and direct or inverse
relative evolution. Start and recombine an equal
superposition of four flags with phases giving the
coefficients ±1/(4i) above. Keep the common output flag
and the spectral test P. Preserve every other flag as a
failure. The inverse uses a controlled reversal of the
dynamics. The relative phase can use the undriven arm
on the same column. Neither a laboratory frequency nor
the value of the proposed ground price sets it.

On the pair, time reversal takes C(B) to C(−B). Thus
R is traceless Hermitian with R² = s²I. Conditional
on the flag it implements the unitary R/s for either
input and any reference. With coherent reflections
about the successful and input subspaces, k repetitions
give success sin²((2k+1) arcsin s). The two-dimensional
rotation in the success and failure plane gives this
formula. The [test](test_current.py) also checks the
full unitary extension. The reflections and spectral
access are strong apparatus assumptions. The choices
of repetition counts use the computed signal sizes.
They calibrate the amplification.

Compare the order of Y and Z by a balanced control.
Set Uₐ = R(a)/sₐ. On the two success flags the
difference frequency is ‖UᵧU_z−U_zUᵧ‖²/4, independent
of the input. The code evaluates half the squared
Frobenius norm for the squared operator norm. On the
mixed pair the signed triple is Im tr(UₓUᵧU_z)/2.
Interfere that path against a reference with the same
success amplitudes, or compare the imaginary trace
with an unattenuated reference and account for the
known amplitudes.

| Missing directions | k per operation | Y,Z success rates | Difference on successes | Difference per input pair |
| --- | ---: | --- | ---: | ---: |
| Inactive | 255 | .003079, .001469 | .99312 | .00000449 |
| Charged | 31 | .020431, .020545 | .98910 | .00041517 |

For example, without amplification the first Y,Z rates
are 1.18 × 10⁻⁸ and 5.63 × 10⁻⁹. The conditional
triple signs are −.95573 and −.99453. With matched
success flags and zero on failure their means are
−5.24 × 10⁻⁸ and −.00001752. These rates start with
a prepared low pair. They exclude preparation overhead.
The two projective actions do not commute. An imposed
internal rotation in a reader could imitate them if
the apparatus restriction to scalar charge phases
were dropped.

The noncommutation survives the [voltage allowance](LAW.md)
at fixed commanded phases. Let ε = 1.50 × 10⁻⁸ bound the
diagonal error and δ = .0027 bound the gap from below
on the inactive boundary. Each shifted low column has
component outside P of norm at most ε/(δ−ε), by projecting
its eigenvalue equation onto the complement. This also
bounds the norm difference of the two projections, using
the largest sine of their principal angles. Each driven
propagator changes by at most 8ε and its undriven phase
by at most 8ε. Thus each compressed R, extended by zero,
changes by at most

    r = 2ε/(δ−ε) + 16ε < .00001136.

The Y and Z norms are .000108645 and .000075029.
Their commutator has norm above 1.62 × 10⁻⁸. Its
change is at most 2r(sᵧ+s_z+r), below 4.5 × 10⁻⁹.
This protects a nonzero commutator against that error
alone. The quoted reversal frequencies are nominal.
Errors in phase commands, amplification or count
frequencies require separate bounds.

## Does the spin coupling match the motion?

For a comparison with kinetic tensor K, use a real
invertible matrix V and test a long-wavelength operator
(σ·Vπ)², where π denotes a covariant momentum. Use
unit charge magnitude and area phase as above. The
commuting quadratic part gives K = 2VᵀV. The cross
terms contract the momentum commutator with the cross
products of the columns of V. Their Gram matrix must
then obey

    4 MMᵀ = det(K) K⁻¹.

This condition removes the choice of internal frame
and allows unequal kinetic axes. In the isotropic case
the half-splitting is half the work curvature. Test
the square root of the extreme generalized eigenvalue
ratios of the two sides. With missing directions inactive
they range from .02860 to .08502, with the wall from
.58753 to .81422. Even using K² in place of its cofactor
gives .02795–.08934 and .53151–.96788. Neither matches
one within one percent. This excludes the specified
free response interpretation of these finite lines.
Bound or boundary-dependent magnetic responses need
not satisfy this comparison.
