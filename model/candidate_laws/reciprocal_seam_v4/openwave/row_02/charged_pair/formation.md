# What does it cost to deliver one negative charge into an empty guide?

Holder 1950 can read a **signed transfer price against no transfer**
with a local pulse, one contact and a charge question. On the first
setting the lowest joint line is **.11022112 to .11022115 radians
per two-count sweep** above the untransferred word. Reversing the
electric setting at the join makes the price negative. The moving
charge on the receiving side has the same positive inertia in these
two comparisons.

The source is a strict repair. A contact releases its lower into
vacancies with probability .49996645. No stationary line or moving
pattern is prepared. The release populates the lowest joint
line. Its receiving-arm frequency lies below the band for
propagation far from an end. The missing lower on the donor side and the
electric path both enter the price. A free electron rest energy
cannot be read off this comparison.

[Experiment](formation.py) · [Charge reports](formation.json) · [Reader](formation_meter.py) · [Tests](test_formation.py) · [Collider replay](formation.mjs) · [Algebra](Reading.lean) · [Commands](README.md#replay)

## One contact supplies both alternatives

Use the enrolled Level 4 path in this order, with priorities below
each arm. The join 1951–1950 has priority 7.

    2004 2036 2024 1940 1943 1941 1949 1951
       9   24   23   27   25   33   28
    1950 1938 4129 4131 4130 4142 4137 4139
       9   11   10   19    7    8    2

Release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
The archive supplies the contacts and priorities. The simulated
follow-ups supply the following apparatus. The path was selected
for its alternating visit order and an exterior able to balance
every holder.

Place lowers on the first seven holders, a vacancy at 1951 and
vacancies throughout the right arm. At 1948 place a determinant
double. Prepare the exterior with 24 held positive colours and
the listed electric paths. For the word with a lower at 1951
and the neutral upper at 1948, the links within each arm from left
to right alternate f and −3−f starting with f. The join reads b.
Before repair add three to the reading from 1951 to 1948.

Apply the [strict write](../../../../reciprocal_seam/electric.py)
at 1951–1948 and record which holder has the lower. If it is at
1948, book a whole exchange. Both collars and both charge reports
give the same lower and exterior at 1951. Keep all four records.
Park the neutral upper at 1948. The control and apparatus records
from this preparation have no information about the next transfer.

Make one isolated v4 contact at 1951–1950. Keep coherence between
the untransferred word and the word with a lower at 1950 and a
vacancy at 1951. A separate copy measures the transfer probability.
During the subsequent flight keep the electric price of the join
in every count and isolate its exchange. This is the [electric
wait comparison](../../row_15/local_join.md#what-the-holders-compare).
Each holder counts its own continuing records from this release.
The first count visits the four within-cell links of each enabled
arm. The second visits its three between-cell links. Retain all
waits, including on disabled arms. Repetition and clock matching
are supplied. The central release and terminal contact lie
outside the reported delay.

## Read the return at 1950

The [local charge meter](../../rest_reference/local_meter.md)
uses pulse signs to reveal a comparison hidden from sharp reports.
Here only the right holder at the join needs to answer. Use
z = 1, −1, −i and i on separate copies. Apply phase z if 1950
has the lower, run one more isolated contact on the join, then
ask whether 1950 has the lower. Keep every attempt.

Write A for the amplitude of the untransferred word and B for
the return amplitude of the transferred word with both changes
next to the join. Only these two words can interfere in this
charge reading. If both changes are away from the join a second
transfer is possible, with incoming reading b+3. If only one
change has moved away the two central labels agree. All these
cases contribute a common term P. With a,c the two entries of
the receiving row of the central contact, the four rates obey

    R(z) = P + |a A + z c B|²,
    Z = R(1) − R(−1) + i[R(−i) − R(i)] = 4 c B conjugate(a A).

All link writes are included. A separate mark of the transfer
would destroy the interference. For example, copy the first
arrival at 1950 into an unread bit. During flight the receiving
arm contains either zero or one lower. Each sharp word belongs
to just one alternative, so all sharp flight probabilities
survive. The bit makes the cross term at the final contact zero.
The [test](test_fork.py) checks all 1,041 flight stops and
verifies that the four rates lose their spread of over .497 at
the first sweep on each setting.

The charge probabilities in the receipt are ideal simulated
rates with required absolute accuracy
10⁻⁹. No sampling confidence is claimed.

For a lower moved to position j on the right and a vacancy to
position i on the left, index both positions outwards from zero.
Every cut from the vacancy to the lower gains three. Thus the
excess electric price **per count** is

    D(b) + D(f) ([i odd] + [j odd]),     D(t) = ((t+3)²−t²)/108.

Adjacent increments cancel on each arm. The untransferred word
has no exchange price during the flight. The other 64 words
therefore evolve by two copies of the same eight-position sweep V
times exp(−2iD(b)) per sweep. The [joint calculation](formation.py)
forms the 65-word generators directly. The [independent replay](formation.mjs)
uses separate walks. The Python tests check the factorization
on every input. An added common cost per stock cancels.

## Predict the lowest price before reading both moving arms

At delays 0 through 18 sweeps measure Z with both arms waiting,
then each arm moving alone. The wait record has phase increment
−2D(b). Dividing a one-arm Z by the wait Z at the same stop gives
mₙ = ⟨0,Vⁿ0⟩. The ratio removes the launch, terminal contact and
bridge phase. It retains the absolute phase of motion **relative
to holding the transfer in place**.

Take shifts 0, 5, 6, 9, 10, 14, 16, 17 selected for conditioning
on simulated data. Form matrices Gᵢⱼ = mⱼ₋ᵢ and Hᵢⱼ = mⱼ₋ᵢ₊₁
with i,j drawn from these shifts. Use conjugation for negative
delays. If X has columns Vⁱ|0⟩, then G = X†X and H = X†VX.
Invertibility of G proves that the sharp transfer sees the entire
eight-dimensional arm. No lower mode on that arm can be dark.

The [interval tests](test_formation.py) check the following
error bounds for all ten reconstructions.

1. The complex error in Z is below 3 × 10⁻⁹. The wait magnitude
   exceeds .99 and the exact moment has modulus at most one.
   Each matrix entry has error below 6.1 × 10⁻⁹ including rounding.
   The norm error is at most eight times that.
2. An approximate inverse of the measured Gram matrix has
   Frobenius norm below 20 and entrywise product residual below
   10⁻¹⁰. The exact smallest singular value of G thus exceeds
   (1−8 × 10⁻¹⁰)/20 minus the norm error.
3. For each reported z = exp(−iω), the measured pencil H−zG has
   residual below 1.1 × 10⁻⁸ on a unit trial. Add two matrix
   errors. Dividing by the lower bound on the smallest singular
   value of G bounds the normalized residual of V−z on X times
   that trial. This follows by inverting X† and normalizing the
   vector. Spectral distance is at most that residual. Each
   recovered angle has error below .000004. The eight disjoint
   intervals exhaust the arm.

Use the short per-arm branch. With g = π/4 each visit generator
relative to the parked transfer lies between −1/12 and 2g+1/12,
excluding the bridge. Scaling both visits continuously from zero
gives sweep angles in [−1/6, π+1/6]. Indeed the derivative of
each lifted angle is the sum of the two generator expectations
on the incident rays, with the same bounds on every vector in
a degenerate space. The reported intervals admit only one lift
there. Add the lowest two lifted arm angles and the measured wait
price. **The pair uses that additive convention.** The experiment
cannot distinguish adding whole turns to a joint angle.

## Joint test on fresh copies

Release both arms together. Use the predicted angle τ to set a
terminal phase exp(i n τ) in addition to z. Choose n by summing
sixteen independent uniform choices from 0 through 63. Repeat
with 32 additional sweeps. These are mixtures of terminal charge
probabilities. The calculation sums the exact delay law. The
longest delay is 1,040 sweeps or 2,080 matched counts.

At offset x from the prediction, the first mixture multiplies a
line by the sixteenth power of the mean of exp(−i j x) over the
64 choices. The two arm errors and the wait calibration place the
predicted line within .0000081. Its multiplier has modulus above
.99999 by cos t ≥ 1−t²/2. Every other sum differs by at least
.139 modulo 2π, including the uncertainties. Its multiplier has
modulus below (64 sin(.139/2))⁻¹⁶ < 5 × 10⁻¹¹. The return
weights are nonnegative and sum to one.

Let X and Y be the two mixtures of Z with the additional phase.
Estimate the joint angle by τ − arg(Y/X)/32. The prior interval
fixes the turn count. Both magnitudes exceed .006. With
e = 3 × 10⁻⁹ + 5 × 10⁻¹¹, bound the two arguments by
asin(e/|X|) and asin(e/|Y|). Divide their sum by 32 and include
10⁻¹⁰ for arithmetic. The ratio |X|/|Z at launch| gives the
line weight conditional on transfer with the same leakage and
the stated multiplier allowance.

| f | b | Predicted joint angle | Measured joint angle | Weight on transfer |
| ---: | ---: | ---: | ---: | ---: |
| −1 | −1 | .11022114 | .11022112 to .11022115 | .01956 to .01958 |
| 0 | −1 | .21422849 | .21422847 to .21422850 | .02979 to .02980 |
| −2 | −1 | −.00088998 | −.00089000 to −.00088995 | .01235 to .01237 |
| −3 | −1 | −.11910485 | −.11910488 to −.11910482 | .00752 to .00753 |
| −1 | −2 | −.00088998 | −.00088999 to −.00088996 | .01956 to .01958 |

On all five settings the lowest line carries more than .0037 of
the **entire** launch. Its joint eigenray preserves both charge
distributions at every completed sweep. Each cut of an arm has
one crossing opportunity per sweep. Zero net change on either
side at the end of the sweep implies zero transfer in probability
at that visit. Thus the stationary line holds the same charge
probabilities at each count. This does not imply that the entire
unfiltered launch holds still.

## Weigh the same lower in the interior

Keep the donor side waiting. Number right positions 0 through 7
from 1950. On separate copies transpose position 0 with i before
one free sweep, then j with 0 before the terminal test. Use
(i,j) = (2,2), (3,3), (2,4), (3,1). A transposition uses whole
exchanges out and back, restoring all intermediate vacancies.
It keeps the electric path of each alternative. These operations
leave the untransferred word invariant. Dividing by the one-sweep
wait Z gives four complex matrix elements with the same
6.1 × 10⁻⁹ error. The two visits sample interior links only.

Let C be the mean of the two stays and B the mean of the two
directed crossings. Put p = |B| and θ = −arg(−B). In the
interior each charged contact has the same two by two matrix
in even, odd order. A stay on one parity squares its diagonal
entry and either crossing squares the off-diagonal entry. For
the registered real symmetric generator the latter square is
−p times the contact determinant exp(−iθ). The cell sweep at
translation phase K has half-trace C+B cos K and determinant
exp(−2iθ). Thus with x = Re(exp(iθ) C) − p the lower frequency
at K = 0 and its inverse curvature are

    ω₀ = θ − acos(x),       I = √(1−x²)/p.

Indeed the two frequencies are θ ± acos(x+p(1−cos K)).
The lower has its minimum at K = 0. Its second derivative
there is p/√(1−x²) in squared cells per sweep. Each cell has
two holders. This inference uses the calibrated contact law
and the measured transfers. It needs no continuum fit.

The trace of the two arm generators gives an independent check.
The seven contacts contribute 14g and the electric terms
contribute 8D(f). Hence the sum of the eight lifted arm readings
predicts θ = 2g + (Σω−14g)/8. The sharp one-sweep moment m₁
is the first contact stay amplitude because the outer visit
leaves position zero waiting at zero additional price. It
predicts p = 1−|m₁|². Both predictions agree with the separate
interior reports. The [checks](test_formation.py) also compare
each complex entry with direct contact evolution.

| f | Lowest stationary arm angle | Moving band minimum | I in sweeps per squared cell |
| ---: | ---: | ---: | ---: |
| −1 | .027328 to .027337 | .0275321 to .0275323 | 2.0001341 to 2.0001342 |
| 0 | .079332 to .079341 | .0811243 to .0811245 | 2.0012035 to 2.0012036 |
| −2 | −.028227 to −.028218 | −.0280235 to −.0280233 | 2.0001341 to 2.0001342 |
| −3 | −.087335 to −.087326 | −.0855424 to −.0855422 | 2.0012035 to 2.0012036 |

The angles here subtract the electric wait at the join. The
moving band describes the repeated interior. Its minimum is above
the lowest finite arm line by more than .00019 in every case.
Identifying those two readings fails. The inertia uses the bottom
of this band. The [gap comparison](../three_cells.md) concerns
the other edge. Each uses its own specified charge background.

## What changes the answer?

* **Bridge.** Reversing b from −1 to −2 changes the joint price
  by −1/9 per sweep and leaves the motion on each arm unchanged.
  The measured sign reverses. A single positive conversion factor
  cannot turn both formation prices into one positive mass.
* **Arms.** Reflect either even-length arm. Reflection preserves
  both matchings and swaps even and odd sites. Changing f to
  −3−f therefore subtracts 2D(f) from each lifted arm price and
  reflects the eigenvectors. Reversing both arms at f = b = −1
  gives exactly the same joint price as reversing only the bridge.
  The endpoint weights distinguish them. The equality follows
  from the [electric identity](Reading.lean).
* **Inventory.** Replace all eight right vacancies by neutral
  uppers. The writes and every charge rate agree because an upper
  and a vacancy both carry zero and the exchanges act identically
  on the two alphabets. At 4139 after sixteen sweeps the negative
  charge probability is .12479951 at f = −1 in both cases. The
  probability of any occupancy is .12479951 with vacancies and
  one with uppers. These are separate copies without the final
  central contact. This distinguishes delivery of one stock to
  an empty arm from propagation through occupied holders.
* **Dynamics.** Halve the flight exchange on both arms while
  retaining the clock, writes, contact order and end apparatus.
  At one sweep at least one of the four terminal charge rates
  changes by more than .29 on every setting.

This experiment resolves the price of transferring an existing
lower and leaving a deficit in the donor reservoir. A common cost
for each lower multiplies both alternatives by the same phase.
The comparison cannot fix that cost. Spatial spin, lepton
family and the conversion to laboratory units require independent
evidence. The deficit in this prepared material has no established
positron interpretation. The [two-copy return](fork.md)
tests whether the bare lower itself has the odd exchange sign
under the registered contact calibration.
