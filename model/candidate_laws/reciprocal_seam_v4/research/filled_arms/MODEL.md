# Which operations make the filled reference stationary?

The [earlier filling calculation](../../../reciprocal_seam/openwave/row_02/dressed_charge/FILLING.md)
shows why a single electric reading per link obstructs filling an
independent band. Two transfers add to the same field before it is
squared. They can also change the number of adjacent occupied pairs.
The [blocking comparison](../pair_conversion/README.md) has a different
problem. Its gap can change with no effect on motion.

The [two arms](README.md) test a separate construction. Its extra
resources are parallel electric records with coherent channel order,
a simultaneous exposure, an end price and supplied preparation and
readout operations. Every result below refers to this finite device.

## One exchange on parallel records

Use five copies of the [v4 link and single](../../SPEC.md) on a path of
ten roots. Each track carries exactly one lower with charge −3 in thirds.
No two lowers occupy the same root. At each active edge use

    g (I − S₁ S₂ S₃ S₄ S₅),    g = π/4 ,

where each S exchanges the track's stocks and updates its signed field.
Both ends of every track read the electric change with opposite signs.
Charge minus outward field is conserved on each track. Pay each field
square divided by 108, including inactive links. With one track the
product is the registered whole exchange for any label inventory.
The [one-track test](test_channels.py) checks both layers of the
[four-holder comparison](../../openwave/calibration/LOCALITY.md).
Extending a five-track booking to the full carrier requires a capacity
and port construction.

The background on link j pointing to j+1 is fⱼ = −2 for even j and
−1 for odd j, unless the join is explicitly changed. A track with its
lower to the right reads fⱼ+3, otherwise fⱼ. Every distinct placement
therefore has one field assignment for each permutation of the tracks.
For k lowers to the right the total link price is

    [(5−k) fⱼ² + k (fⱼ+3)²] / 108 .

A transfer changes that price by (2fⱼ+3)/36 independently of k.
This equality would fail if the increments shared one squared field.

For each of the 252 possible occupied sets take the unit superposition
of all 120 track orders, with the sign of their permutation in spatial
order. A vacancy transfer preserves order. An exchange of two occupied
neighbours transposes two tracks, giving a minus sign. Hence a double
occupancy of a link costs 2g in this preparation. It costs zero in the
uniform superposition. This is a property of supplied channel coherence.
It gives no exchange law for two free electrons.

The [track calculation](channels.py) uses 30,240 distinct placements.
The [matrix tests](test_channels.py) compare every encoded column with
the [reduced calculation](arms.py) for the generator, directed transfers
and both store couplings. Those equalities extend by linearity to a
reference entangled with the encoded space. The signs in booked
two-port rotations have to use the same encoding. Resolving track
identities can take the records outside that domain.

For the same occupied-set distribution the alternating source has mean
price 4.58987665 and the uniform source has 2.96362927. Copying the
order while preserving coherence between placements of that order gives
3.77675296 and a three-count return probability of .00234368. The
uniform sector has a line below 2.222. Thus the prepared reference is
a ground preparation within its symmetry sector. It is not the least
price on the whole apparatus.

The sign cannot simply be assigned to every pair of lowers in v4.
Keeping the [registered four-holder fields and visits](../../openwave/calibration/LOCALITY.md)
and changing only that sign changes the return after four counts from
.195408 to .094076. The [comparison](test_arms.py) uses the declared
sector directly. It makes no claim of an archived detection.

## The generator on five occupied roots

Expose the four edges of each arm together. At each of the four ends
pay g for an occupied root to supply the missing diagonal. With one
lower on an edge the exchange term has diagonal g and hopping −g.
With two it has diagonal 2g on the alternating preparation. Summing
yields precisely 2g per lower. Nearest-neighbour hopping past a vacancy
preserves the order of the other occupied roots. These are the matrix
elements of the additive exterior power of one hopping operator.
This reduction follows from the joint comparison above.

The field increments telescope. Taking the leftmost root as zero of
the position cost gives 0 on even sites and −1/36 on odd sites. Up to a
common price, the one-body operator has hopping −g and alternating
diagonal ±m with m = 1/72. Changing only the middle bias adds a constant
on B. Denote the two arm offsets by u and v. The sign of m requires an
orientation reading. The magnitude enters the moving probabilities.

On either open five-site arm take the sine profiles sin(rπj/6) with
local j from 1 through 5. The r = 3 profile is supported entirely on
one parity. Its two projections onto A and B have energies u+m and
v−m. For line ℓ = 1 or 2 split the r = 3−ℓ profile by global parity
and normalize both parts. The hopping connects these two parts. In
the even, odd order the block after subtracting the arm offset is

    [ m    −t ]      t = 2g sin(ℓπ/6)
    [−t    −m ]      Eℓ² = m² + t² .

The positive and negative frequencies are ±Eℓ. Filling the four lower
mobile lines and the stationary B port gives the least price in the
alternating sector at equal offsets. A transfer B to A between the
stationary ports costs 2m. An offset favouring A can reverse the order.
The calibrated rotations that fill the lower lines turn the odd port
toward the even one through half the angle atan2(t,m).

At three counts the return to this prepared filling has probability
one. Pool the field increments on one slot, keeping every first step
price, and the return falls to .12284. Use the uniform exchange sector
and it falls to .21086. Omit the end payments and it falls to .65511.
These tests keep the input angles fixed.

## From terminal occupancies to an energy

On the odd-site launch every odd port is occupied and every even port
vacant. At count n the even probability on one mobile line is
P(n) = t² sin²(n Eℓ)/Eℓ². Consequently P(2)/(4P(1)) = cos² Eℓ.
Both frequencies lie in (0,π/2) for the declared biases. The
[reader](meter.py) checks the absolute mixing as well as these ratios.
It infers

    m² = (3E₁² − E₂²)/2,     g² = (E₂² − E₁²)/2 .

The two pitches correspond to q = ℓπ/3 per two-site cell. In the repeated
interior E(q)² = m² + 4g² sin²(q/2). The inverse curvature m/g² is
.02251579 to .02251585 counts per squared cell. This uses the discrete
branch. Identifying g with a physical limiting speed needs its own
calibration.

On the filled input transfer the stationary B lower to A. The end
holders see the added and missing charge distributions of the two
r = 3 profiles. Mix the extra lower with a positive line on A or the
hole with a negative line on B by opposite quarter turns. The
difference of the two end occupancies divided by its count-zero value
is cos(n Δℓ) with Δℓ = Eℓ − m. Both signs of charge then yield

    2m = (Δ₂² − 3Δ₁²)/(3Δ₁ − Δ₂) .

The [end tests](test_arms.py) use counts zero and one and predict the
contrasts at seven and 23. The two sides give opposite charge changes.
Writing 2m as two equal positive costs uses the spectral symmetry about
the band centre. Adding a common chemical potential times total load
is invisible here, since every preparation carries five lowers.

### Remove the price of crossing

In the sharp odd preparation split the occupied stationary port equally
between A and B. On a mobile line move B's odd occupancy into its even
port and split the latter equally between arms. Read each overlap by
interfering corresponding ports with relative phases 1, −1, i and −i.
Take the probability differences of the opposite settings as real and
imaginary parts. The stationary fringe is exp(i n (u−v+2m)). Summing
the two mobile fringes gives exp(i n (u−v)) because the common internal
two-port evolution is unitary. Multiply the first by the conjugate of
the second. The corrected frequency is 2m.

For the work comparison subtract two increments. One transfers the
stationary lower from B to A. The other transfers the occupied even
mobile port from B to the empty even port on A after the same
provisioning of B. Each changes the central cursor by one. Their
difference cancels the centre price exactly. These controlled
comparisons motivate the fixed-load store test.

### A transfer entirely within each arm

The [store](reservoir.py) pays by changing its signed reading from F
to F+3. During an exposure a rightward store transfer couples to
3→4 and 5→6 simultaneously with the adjoint included. Each arm keeps
its charge. In either starting alternative a mobile promotion on one
arm costs 2Eℓ. In the final arrangement the changes from the filled
reference cost m+Eℓ on each arm. The difference is 2m independent of
u and v. The central electric record cannot distinguish any terms of
the evolution.

On each of the two input alternatives the magnitude of the matrix
element to the target, divided by the instrument coupling, is
sin(2θℓ)/12 for the lower-line turn θℓ. The two stationary end
amplitudes have product 1/3. The two neighbouring sine factors give
1/2, and the two mobile components contribute sin(2θℓ)/2. The sum
preparation gains a factor √2. Setting sin(2θℓ) to one in this estimate
gives a comparison time of 12√2 D rounded to a whole count when the
coupling is g/D. This timing rule estimates an exposure. The reported
probabilities use the complete evolution, including other transitions.
The [independent calculation](test_reservoir.py) builds two five-site
determinant bases and a store with no centre price. It reproduces both
lines at all four store settings to 10⁻¹⁰ in joint probability.

All fitted and inferred scales here refer to simulated records.
The auxiliary tracks, their alternating sign and the bias have
specified preparation costs only to the extent of the measured
increments. Establishing these resources in a native equilibrium,
the spatial spin of the travelling signal, the cost of the apparatus
and a common physical clock requires further evidence.
