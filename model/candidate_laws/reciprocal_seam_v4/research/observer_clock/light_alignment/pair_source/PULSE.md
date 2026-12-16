# Can a receiver measure the field correction locally?

**The delayed response to a single sharp write recovers all
45 cross-link voltage differences and the extra work of all
14 local moves.** The calculation uses separate held copies
of the [continuous field experiment](FIELD.md) on the same
Level 4 chart. It neither erases the field displacement nor
requires an instantaneous response at a distant holder.

[Calculation](pulse.py) · [Checks](test_pulse.py) ·
[Field action](../../../../openwave/joint_field/ACTION.md)

## Two runs per write

Start with the paired charges in a sharp placement. On one
copy move a charge one link using a full exchange and on
another omit the exchange. The change on the oriented link
is +3 for the outgoing lower or −3 for the outgoing dual.
Hold the two positions and continue the free field visits.
Assume the same incident field, fluctuations, release and
visit alignment, with zero difference of incident face flux.
The holders compare the mean of their signed electric reports
between the two runs. Keep the ordinary full local write.

Use each of the five links along 1197 through 1188 as the
source and each of the nine along 1207 through 1237 as
receiver. The first calculated differences above 10⁻¹²
occur two to four writes after release. For each receiver
average its own readings over stops selected by adding
eight independent uniform integers from 0 to 127. The last
possible stop is 1016. The code evaluates the complete
weighted sum of the simulated means.

These stop settings were chosen after comparing windows on
the 45 cross-link responses. Keep them unchanged for the
separate test of a receiver on the source link itself.
No static voltage or fitted work enters this reader.

## Which part survives the average?

Let B = C A⁻¹ᐟ²/3 in terms of the complete face incidence
and area matrix. The field difference at release is v, with
norm three. Its projection onto the kernel of Bᵀ is unchanged.
On this connected chart the kernel is the space of potential
differences by the dimensions and orthogonality in the
[field comparison](FIELD.md).

For a unit eigenvector of BBᵀ of positive eigenvalue λ,
the two shears give the electric coefficient relative to
the initial coefficient as

    x₀ = 1,   x₁ = 1−λ,   xₙ₊₂ = (2−λ)xₙ₊₁ − xₙ,
    xₙ = cos((n+1/2)θ) / cos(θ/2),    cos θ = 1−λ/2.

Each uniform stop contributes a geometric mean of phases
of magnitude at most 1/(128 sin(θ/2)). Independence raises
this factor to the eighth power.

The [certificate](pulse.py) bounds all positive eigenvalues
between 1/400 and 4/3. For the upper bound each face row of
CᵀC sums to zero, its absolute row sum is twice its diagonal
and its diagonal is at most six times its area. Use a largest
component in CᵀC x = 9λ A x. For the lower bound form the
integer matrix 2400 CᵀC − 54 A. Symmetric elimination gives
exactly one negative pivot and no zero pivot. The solver
selects a permutation only. The replay encloses each Schur
update by integer bounds with denominator 2¹²⁸, rounding
outward, and rejects any pivot interval crossing zero.
Congruence therefore puts only the constant direction below
the lower threshold.

By orthogonality the error of the weighted electric mean
relative to the static projection on any one link is at most

    3 √(3/2) (40/128)⁸ < .000335.

This is a finite-window bias bound. An additional uniform
measurement error on the differences adds directly to it.
The smallest calibrated cross-link voltage magnitude exceeds
.00124, so an error of .0009 still preserves every sign.
These are resolution requirements on means. No finite
sampling budget is inferred for the continuous reader.

## Forecast the extra work

On opposite links multiply the observed electric difference
by 6/108 to predict the corresponding four-placement mixed
bill. On the source link divide by the signed initial change
to estimate R, the unit-current voltage. Predict 9(1−R)/108
for the emission into the other field directions. The 45
cross-link responses agree with the static voltage calculation
within 10⁻⁹. The 14 same-link predictions agree with all
208 transfer bills within 10⁻⁸. These are replay discrepancies,
much smaller than the general bound. Disabling field evolution
would leave every distant contrast zero.

This is a way to infer a stationary field contribution while
its complementary part keeps moving. The conserved comparison
on the complete field still includes that part. A physical
radiation loss requires an additional receiver or a proved
flux balance at the boundary.
