# What supplies the charge energy?

**2a · The independent source comparison resolves the
difference between the terminal coefficient and the
propagating line.** The sign of exchange matters. A pair
completion probability near one by itself would miss this
difference. The estimate applies to a limiting charge
column on the [registered refinement](CUTS.md).

[Prediction](STORE.md) · [Source intervals](release.py) ·
[Occupied calculation](pulse.py) · [Finite donor](single.py) ·
[Checks](test_release.py)

## What is actually coupled?

Keep the finite array H, its filled negative seats and the
positive trial u from the cut calculation. Take v to be
its negative partner under frame inversion and rail
interchange with a sign. They are orthogonal since the
two periodic columns are orthogonal in every complete
residue sum. The two normalized shapes include the fine
corrections. They are designed from neutral transfers and
the local electric law. Implementing those shapes requires
a collective apparatus.

Two source terminals have energies m and −m with the
positive seat occupied. One terminal initially at −1 in
thirds and the other at −2 give these prices by adding three
and subtracting the empty square. The energy origin is the
same store subtraction on both sides. One coupling moves a
lower between the positive source and u. The other moves a
lower between v and the negative source. The contacts use
the same strength g = π/64 per comparison interval. Release
either or both for 32 or 64 intervals on separate copies.
Every lower stays in the inventory. In charge units the
target addition is −1 and withdrawal +1. A successful joint
release has zero net charge. Turning a coupling on and off
is an external work operation.

The changed control adds a common energy per target lower
with the same initial reference and the same store. It
shifts addition and vacancy in opposite directions. A common
shift of the entire instrument, including the store, cannot
be detected at fixed total charge.

## Why the four-seat calculation applies

The following argument includes leakage into the other
occupied modes. Put U = (u,v), H₀ = diag(E,−E) and let
R be the [residual bound](CUTS.md). Then ‖H U−U H₀‖ ≤ √2 R.
The negative projector of H has norm at most R/E on u
and its complementary projector has the same bound on v,
by spectral distance. Thus both preparations become pure
in sign as the resolution increases.

Let K be H with the two source seats and active couplings.
Write I for the embedding of the four seats into the
array and stores and K₀ for their four by four generator.
The coupling part is implemented exactly on these columns,
so ‖K I−I K₀‖ ≤ √2 R. Integrating the difference of the
two evolutions bounds its action on each embedded column
by t√2 R at fixed t. The same convergence holds after
one application of K. Commute K through its evolution,
insert K I = I K₀ plus the residual and use boundedness
of K₀. A fixed target offset adds no residual.

For the filled initial covariance C, write B for the
couplings. The free part commutes with C. At time t the
change of covariance is

    −i ∫₀ᵗ exp(−isK) [B,C] exp(isK) ds.

The commutator is a finite sum of outer products of source
vectors and projected u or v, with their adjoints. This
follows by multiplying each source-to-column term by C
on the two sides. Removing the wrong-sign components makes
an error O(R/E) in each vector. Even after applying H
their error is O(R), since on the wrong side |λ| is at
most the distance from the intended eigenvalue. The column
convergence above therefore applies to the entire change,
including energy expectations. This avoids multiplying a
small probability by an uncontrolled number of spectators.
The joint occupancy probabilities on the four seats also
converge, by the determinant rule for an occupied Slater
array. The two originally occupied columns in the small
calculation are the positive source and v.

There is one further issue for field work. The terminal
operator n m β P has growing norm. For every vector q,

    n m ‖P q‖² = Re ⟨H q,β q⟩ ≤ ‖H q‖ ‖q‖.

The identity follows by anticommuting H with β. Convergence
of the vectors and of H applied to them therefore controls
the square-root field norm, hence all the field matrix
elements in the covariance difference by Cauchy-Schwarz.
Use the target component here, since the source and coupling
terms are bounded.

At an anchor the periodic column is E β u₀/m before the
normalizing factor √Z, where u₀ is its leading unit rail
vector. This follows by summing the eliminated harmonics.
There is one paid location in n. Thus the finite expectation
of terminal work in the trial is Z E² ⟨β⟩₀/m. The sign
reverses on the negative column. As Z tends to one and
E to M, the expectation tends to

    F = M³/m²,       kinetic contribution = M−F.

Here ⟨β⟩₀ tends to M/m. In the limiting four-seat evolution
the two source couplings act on disjoint pairs, with no
coherence between the pairs. Only these diagonal expectations
enter their field work. The holding term cancels the trunk
on each word as in the [fork test](../matching/README.md).
The [independent check](test_release.py) obtains the finite
field contribution directly from the occupied modes at the
paid residue.

## Signed energy comparison

For either single transfer let p be its completion probability,
x the expectation of the exchange between the two seats,
and E₁ its individual energy above the starting preparation.
With the active coupling, conservation gives

    (E₁−m) p + g x = 0.

Opening has zero mean switching cost. Closing gives work
−g x on the system. The first term above includes release
of the independent source. On fresh copies count the
transfer and the positive exchange sign, with rates p and
(1+x)/2. A two-seat rotation and an occupation read implement
the sign question on the single-occupancy block. For empty
or double occupancy use a fair answer, giving zero mean.
This requires a coherent analyser. The detector reconstructs

    E₁ = m − g x/p.

The [source calibration](../frames/CLOCKS.md) comes from
the returned AB and BK beat and electric orientation, with
their original count intervals. The division uses every
corner of the frequency intervals and rejects an unresolved
denominator. No predicted charge price enters that inversion.

The [frozen forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/064362f2c9adb690f05e1ee24bedcd1105eaea08)
uses the h crossing interval and the source. With detuning
Δ = E₁−m put ω = √(g²+Δ²/4). Then p = g² sin²(tω)/ω².
A detuning radius d costs at most td/2 in probability after
dropping the common phase, by the unitary difference bound
and the trace distance between the two pure outputs. For
the two independent trials p² the radius doubles. The
contrast follows by interval multiplication in g x = −Δp.
The [replay](pulse.py) instead exponentiates the generator
on all six two-lower words. A test compares every probability
to the minors of the four-seat one-body evolution.

| Home | Addition | Withdrawal |
| --- | ---: | ---: |
| 1597151118 | .02774886–.02774924 | .02774888–.02774926 |
| 1597151106 | .02774889–.02774927 | .02774890–.02774928 |

Both individual contrasts are about .000585, excluding
zero under the same calibration. The common offset control
of 1/108 gives addition near .037008 and withdrawal near
.018490. The unchanged joint calculation gives probability
.9999998290 of both transfers at 32 and a remaining single
transfer probability below 2 × 10⁻¹⁴ at 64. These are
calculated rates. Zero simulated hits at 64 have the
declared count uncertainty. No exact reversal is claimed.

| Term at 32, joint release | Change in angular energy |
| --- | ---: |
| Source | −.055555551 |
| Target terminals | +.055383501 |
| Target kinetic | +.000114641 |
| Sum | −.000057409 |
| Work by closing the couplings | −.000057409 |

This accounts for the specified active experiment. The
electrical partition is a derived expectation. The charge
price and signed switch are read from counts. Manufacturing,
resetting and phase locking the apparatus remain supplied.

## Direct finite control

The [small experiment](single.py) isolates reports 14 and
5 and closes the other exits. Start with one available
lower at the donor and an empty array. Operate the same
positive column coupling with all other charged modes
active. This tests single delivery outside the filled
experiment. The code exponentiates the sparse generator
without replacing the target column by an eigenvector.

At L = 1 transfer completes at 32 and reverses at 64 to
numerical precision. At L = 2 total transfer is .99999857
at 32 but occupation of the intended mode is .99687837.
At 64 the corresponding probabilities are .00922532 and
.00000671. The remaining energy includes .00004143 on
the target terminals, .00035155 in kinetic energy and
−.00025626 at the source. Their sum agrees with the
switch work .00013672. A detector watching only the
prepared mode would severely undercount this leakage.
