# How do the occupied charges return?

[Results](README.md) · [Calibration](SPATIAL.md) ·
[Echo](echo.py) · [Filled example](bank.py) · [Tests](test_electric_turn.py)

## 2a · Calibrate the three switches

Take the three axial slope transfers as columns. Mix them
by the positive inverse square root of the measured Gram
matrix. Divide each new column by the one-norm of its
coefficients so the path splitter can realize it. A fresh
strength measurement fixes each exposure. Call the three
normalized transfers V₁,V₂,V₃. All are unitary by the
[opposite-copy calculation](SPATIAL.md). No direct control
of a tag appears in the procedure.

For an exact calibration the columns satisfy

    Vᵢ†Vⱼ + Vⱼ†Vᵢ = 2 δᵢⱼ I.

This follows by polarizing M†M. At the measured calibration
let η be the norm of the entrywise Gram error bound divided
by the smallest measured eigenvalue. Before column
normalization the true Gram matrix differs from identity
in norm by at most η. After normalization each off-diagonal
cosine is at most η/(1−η), below .000068 at both homes.

### Exchange the two modes without emptying the sea

Take the source columns S, output columns T and full path
unitary U of one switch. Use the same frozen empty windings
on the additional paths. Fill their negative orbitals.
The incoming S modes lie in the empty positive band.
The scalar path splitter can prepare S from one designated
bank and collect T in another. Rotate the path basis back
on reversal. Select an external pair D of vacant modes with
the same addition cost, for example the B constant modes
of another filled bank.

Attenuate the transfer by sin(π/(2N)) divided by the
measured strength with N = 513. Use an extra idle path
orthogonal to the accepted port. With exact strength,
the [two reflections](SPATIAL.md) give a unitary W
with WS = TVᵢ. Apply W, interchange T and D, then
apply W†. This interchanges S and D through Vᵢ and Vᵢ†
and is the identity on the orthogonal complement. Indeed
the unitary is I−(W†T−D)(W†T−D)†. The incoming occupation
of T requires no vacancy assumption. The inverse restores
every spectator column. The [occupied lift](../TURNS.md)
implements the same column operations on a filled word.

### Finite accuracy and work

For the true attenuated strength s write a = sin(N arcsin s)
and bound the missed amplitude √(1−a²) by r from the
calibration interval. The angle lies close to π/2.
At each home r < .000009. For the projector P on S or
T put R(P) = I+(z−1)P with z = exp(iπ/3). Replace W by

    W′ = z⁻² W R(SS†) W† R(TT†) W.

Its accepted coefficient is
a [1+2(z−1)+(z−1)²a²] / z², by multiplication on the
two columns. Its squared modulus is 1−(1−a²)³. The
missed amplitude is bounded by r³. The accepted
coefficient differs from one by at most 2r². Use the
same bound on W′†T against S Vᵢ†, including leakage.
The resulting interchange differs by at most
2√2 (2r²+r³) in operator norm. For the simulated counts
keep the actual phase of the accepted coefficient.
Dropping the missed ports and normalizing then also
satisfies this bound.

The relative unitary differs from identity on at most
six dimensions, the span of S, W′†T and D. Each occupied
eigenphase occurs at most once in an exterior product.
A telescoping sum gives at most six times the one-body
error on every inventory. This is below 2.17 × 10⁻⁹
per transfer. Use at most eight transfers on a path.
Independent arms have their own spectators. In a two-arm
order comparison count four interchanges per arm. The
error on a probability is at most the vector error for
normalized pure inputs, also after mixing.

Each pulse uses a switched Hamiltonian. For an incoming
occupied projector P and outgoing P′ a switch sequence
starting and stopping at h costs Tr h(P′−P) in mean.
This follows by adding the expectation changes at the
switches since evolution with a fixed generator preserves
its expectation. Idle holds and reversals are included.
The exact echo returns the negative orbitals and puts
the additional lower at the same price. The net work
vanishes on this domain. For a finite interchange the
error in this mean is at most 12 ‖h‖ times the one-body
error, by expanding the two terms in the projector change
and bounding each trace by its rank times its norm.
The source is paid separately by the [store](../LOOP.md).
This calculation assumes ideal reversible controllers
and fixed phase references. It leaves out constructing
and operating the banks themselves.

The [dense replay](bank.py) uses a separate three-booking
array, two active paths, an idle path and a spare pair.
It changes the calibration by one part in 100000. For
delivery and return it follows 24626 operations, checking
the occupied columns directly. At the intermediate
delivery the background discrepancy is below 2 × 10⁻¹²
in Frobenius norm. The sum of absolute work changes
at the sampled stops exceeds 2200 radians per count.
The signed sum is below 10⁻⁹ in magnitude. The check
on a separate 17-booking star preserves a failed setting.
At half gradient that star has insufficient transfer
for the chosen length. The full pulse works.

## What readings identify a spinor pair?

Make X = V₁†V₂ and Y = V₂†V₃ by two interchanges each.
Compare X² and Y² separately with idle, then XY with YX.
Use a balanced path splitter and count the difference
port without resolving either tag. Hold all paths to
the same stop and remove the common phase. For an equal
mixture the probability for A against B is ‖A−B‖²_F/8.
When the columns are orthogonal, X† = −X and Y† = −Y.
Thus X² = Y² = −I. Also XY = V₁†V₃ is anti-Hermitian
so XY = −YX. Four applications return the original sign.
A common diagonal phase pair can imitate both squares
but always gives a dark difference port for the orders.

The following inference uses the counts, independent of
the particular matrices used to predict them. Assume two
repeatable unitaries on a two-dimensional return space,
an equal mixture and the stated path comparison. If k
failures to see the sign occur in n trials, use the
upper bound max(2k, 8 log(1/α))/n. For a larger mean the
observed count is below half the mean with probability
at most α by the multiplicative Chernoff bound. Add eight
occupied interchange errors and call the largest resulting
bound p. Then X²+I, Y²+I and XY+YX have norms at most
δ = √(8p) since the sum and difference port probabilities
add to one.

Round each eigenvalue to the nearer of ±i. Its distance
to the other sign is at least √2, so the change is at
most e = δ/√2. Write the rounded unitaries as iA,iB.
The Hermitian involutions obey ‖AB+BA‖ ≤ δ+4e < 2,
excluding either scalar. Diagonalize A as diag(1,−1).
B has opposite real diagonal entries of magnitude at
most ρ = δ/2+2e. A diagonal rephasing makes its
off-diagonal entry real and positive. Its distance
from the interchange matrix is at most √2 ρ since
2−2√(1−ρ²) ≤ 2ρ². Thus the original pair differs
from perpendicular spinor half turns in one basis by
at most e and e+√2 ρ. These are finite commands.
Inferring the response to arbitrary physical rotations
still requires an apparatus correspondence.

## Charge, exchange and elapsed counts

Interfere X against idle in quadrature. The two ports
give the filters (I±iX)/2. On two independent additions
retain equal selections or opposite ones. Mix their
paths on a balanced junction, acting identically on
both tags. The two occupied columns transform by the
second exterior power. For equal selections the same
output has a repeated column and zero amplitude in the
ideal limit. Orthogonal selections give a common output
half the time conditional on both passing. Each combination
passes with probability 1/4. Preserving an orthogonal
source label gives half the accepted trials at a common
output even with equal selections. The [crossing test](test_electric_turn.py)
checks the mixer via two adjacent scalar gates and the
registered occupied crossing. The exchange sign belongs
to the construction. This test probes its consequence
with the same electrically selected charges.

After X use fresh copies for a six-count clock. Split the
returned addition coherently between its own modes and
equal-price storage wires with zero incremental price.
Use the full free matrix for the mobile arm. Recombine
in quadrature and count the uniform output. The stationary
subspace has no transfer term. Its calibrated phase x
therefore gives (1+sin(6x))/2 on the signed branch
0 ≤ 6x < π/2. Keep any missed output in the denominator.
A relative array shift of 1/108 moves this reading by
1/108 in the [control](test_electric_turn.py).

## Error budget

Use [the motion count bound](../motion.py) with α = .0001
per frequency. Each home has 60 calibration readings,
six trim readings, six single-charge rates, nine outcomes
of the three two-charge tests and a clock. Add the three
one-sided sign bounds per home. Conditional on prior
calibrations the new samples use fresh copies. The union
bound gives risk at most .017 for the ideal count experiment.
The clock adds 10⁻⁷ in probability for transfer and numerical
errors. The free count uses 20 Taylor terms with truncation
below 10⁻¹⁸ at norm below 1.2. The amplitude allowance of
10⁻¹¹ for rounding is checked against an independent matrix
exponential on the reserved pulse. It is a numerical
allowance without a full interval certificate. The count
bands omit uncontrolled voltage, timing and phase errors.
