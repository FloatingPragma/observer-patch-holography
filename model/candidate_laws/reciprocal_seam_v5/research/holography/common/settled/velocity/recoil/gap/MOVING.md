# Can a moving negative carry an internal clock?

**Coherence arrives. A single ticking frequency fails.** On
each of seven lines, two neighbouring receivers can recover
a phase-sensitive signal that excludes measuring the original
orientation and preparing a new one. But their readings over
25 successive stops need 16 independent response patterns.
An isolated two-level clock yields three, even allowing an
unknown rate, losses and random flight times.

[Plan, selection and pins](MOVING_PLAN.md) · [Two-mark release](pair.py) ·
[Detector](moving.py) · [Counts](moving.json) · [Inverse](carry.py) ·
[Repeated stops](series.py) · [Time series](series.json) · [Checks](test_carry.py)

## 2a · Which clock travels?

Use the [registered lines](PLAN.md) and [two clocks](CLOCKS.md).
These are fresh Collider simulations on the Level 202 World and
Level 4 replicas. The archive identifies the opening. The negative
starts at 1600534774 on World and 3584 on Level 4. Put a vacancy
at the next home. On this first bond the two distinguishable
orientations are negative on the left or negative on the right.
Both have exterior charge contrast −3 in thirds. The internal
electric reading differs. The neighbouring observers can ask
about their charges and loads, or interfere the two alternatives
before making that comparison. These two alternatives form the
clock under test.

In the [zero-field preparation](BAND.md) change the last drain
to a vacancy. On World this is 1600534546 and on Level 4 it is
495. Keep the primary tie that leaves the vacancy there. This
halves the probability of preparation. Removing the last
positive then leaves a vacancy at the end of the line. Guide it
to site one among neutrals. With equal charges, two exchanges
transfer the vacancy with certainty. Confirm load one at the end
it just left. The success probabilities including the strict
preparation are 0.248061267 on World and 0.245258838 on Level 4.
Each rejection weight follows from the stored conditional
probabilities. The later readings concern accepted launches.
They keep every failure to reach the receiver.

At the source use zero to three exchanges on the initial bond
and a delay with a distant contact active. Apply the HY opening
pulse before the free release. It adds one more comparison of the
two electric prices. At the receiver delay first, then pulse the
observed bond. A delay there uses the source contact. The two
endpoints of this probe stay isolated from the other exchanges
during analysis. The event that the pair is on the tested bond
is preserved by those operations. For that event the other
homes are all neutral singles. Read a hit when the negative is
on the left and the vacancy on the right. The [six settings](MOVING_PLAN.md)
use the pulse and delay in reverse order at the two ends.
Use separate copies for all terminal questions. In a control
copy the orientation before the receiving pulses.

On matched copies the independent C and Y instruments date the
free window. Every movement of the vacancy preserves all electric
readings apart from the change due to the negative. The two
clock hands still factor from the released line. The inactive
attachment fields stay fixed. Their masked readings recover all
98 dates of the first comparison and 175 dates of the additional
survey. This compares local responses to the named instruments.
The observation windows and active contacts are supplied.

## What propagates?

Given the negative at $i$, the first $i$ links change by +3 in
the orientation of the [band calculation](BAND.md). This holds
at every allowed vacancy position $j\ne i$. On a matching there
are three possibilities.

* When the marks use different active edges, the vacancy
  experiences a price-free exchange. The negative's two-site
  evolution includes every electric price once. The generators
  add on the occupied block and the exponential factors.
* If only one mark can move, keep just that exchange with the
  same electric prices. Two idle marks acquire the electric
  phase alone.
* On a common edge one whole swap interchanges both marks. The
  two possible electric readings are the same as for a negative
  crossing a neutral single.

This gives the [sparse construction](pair.py). For the common
edge replace the two rows of the tensor product by the two
physical swap rows. Drop all impossible coincidences. Each
case uses the pinned Collider gates. The [independent replay](test_carry.py)
instead exponentiates the entire 56-word sector on eight homes,
including every internal field. Reversing the roles of vacancy
and neutral single throughout the line gives two singles among
vacancies. This supplied second release has identical matrices
under that relabelling since the two labels have equal charge.
Their actual load reports differ. This equivalence concerns
only the release after preparation.

The clock forecast uses the measured $g$ and $\delta$ from C and
Y with the oriented fields and sealed priorities. Both marks can
participate in distinct exchanges at once. After a constant shift
the sum of exchange generators has norm at most two on the
sector. Indeed at most two pairs of unequal labels occur in any
matching block. The price after subtracting its midpoint is
$\pm 3\delta/2$. Apply the [same error argument](CLOCKS.md)
with twice the exchange tolerance, plus the separate preparation
and analysis pulse errors. All measured bond counts and the
nonadjacent remainder agree. No bond readings set the rates.

## How much information reaches the far half?

Let $K_j$ send the two launch orientations to the orientations
at bond $(j,j+1)$ at a given stop. A bond is far if both homes
are in the far half. The arrival effect is $F_j=K_j^\dagger K_j$.
For any prepared input $\rho$ the probability of arrival there
is $\operatorname{tr}(\rho F_j)$. Use the four initial settings
to determine the four real components of $F_j$. Predict the
total far arrivals on the remaining two. The [count reader](carry.py)
tests both against held copies.

The greatest possible input-independent probability of exactly
recovering an arbitrary initial orientation from a selected bond
is $\lambda_{\min}(F_j)$. Indeed recovery cannot exceed the
arrival probability for any input. In the single coherent sector
one can attain this bound with an ideal contraction, by dividing
out the two singular values and multiplying by the smaller one.
A zero singular value gives zero probability. This is an upper
limit on a native decoder. Implementing that filter is a separate
experiment. If the receiver resolves the bond first, add the
limits over bonds. Even a decoder with coherent access to the
entire far region is limited by $\lambda_{\min}(\sum_j F_j)$
when both marks have to arrive together on adjacent sites.

On 80 homes these readings separate frequent arrivals from
faithful transmission. All entries use the same denominator of
accepted launches. The independent control pairs the two
individual one-mark distributions and asks for the same adjacent
arrival, starting with the negative on the left.

| Services | Sharp launch | Independent control | Best input | Ideal coherent recovery | After resolving the bond |
|---:|---:|---:|---:|---:|---:|
| 79 | 0.131181 | 0.037417 | 0.193905 | 0.038931 | 0.026045 |
| 128 | 0.109800 | 0.003659 | 0.187256 | 0.003412 | 0.001810 |

Radii allow 0.000002 on the first four readings and 0.000020 on
the last. At 128 services the joint arrival is more than 29
times as likely as in that control, yet an exact recovery on
resolved far bonds can succeed on fewer than two in a thousand
accepted launches. A meeting at the detector does not establish
that the marks stayed together during the flight.

In a separate equal-price control use a 5 and a 2 among 1s on
links initially at −2. The charge contrast is now −4. The
relative electric price vanishes. The two orientations give
the same arrival probabilities. The antisymmetric combination
is exactly a determinant of two independent one-body waves.
On separate edges the particles follow independent rotations.
On a shared edge the antisymmetric state gains the phase
$e^{-2ig}$, exactly the determinant of that edge's one-body
rotation. Multiplication proves the statement for every list,
with the common electric phase included once. The checks compare
all terminal amplitudes against this separate calculation. That
identity fails on the alternating preparation.

## Is the delivered signal coherent?

Use the selected bonds from the [exploration](MOVING_PLAN.md).
Measure a table with all pairs of preparation and analysis
settings. Fixed local gates and clock calibrations define the
input states $\rho_i$ and output effects $E_j$. For the
trace-decreasing channel let $J$ be its unnormalized Choi
matrix in input, output order. The table entries are

$$
 p_{ij}=\operatorname{tr}[(\rho_i^T\otimes E_j)J].
$$

Expand in tensor products of the four normalized Pauli matrices
including the identity. Invert the first four settings on each
side. The other 20 entries test the reconstruction. A channel
that measures an input and prepares a fresh output has
$J=\sum_k M_k^T\otimes\sigma_k$ for positive effects and positive
outputs. Its partial transpose must be positive, including
with arbitrary input-dependent failure. By contrast for one
coherent transfer matrix $K$ with singular values $a,b$ the
four eigenvalues after partial transpose are $a^2,b^2,ab,-ab$.
This follows in the singular vector bases by transposing the
two cross terms. The measured negative eigenvalue below excludes
the former explanation under the registered instrument
calibration. Copying the receiving orientation gives an
interval containing zero on every arm.

| Line | Receiving homes | First service tested | Least eigenvalue | Ideal recovery at this bond |
|---|---|---:|---:|---:|
| World 8 | 1600534731, 1600534729 | 7 | −0.163159 | 0.113888 |
| World 12 | 1600534556, 1600534559 | 11 | −0.070819 | 0.068383 |
| Level 4 at 12 | 3645, 3637 | 11 | −0.087179 | 0.079150 |
| Level 4 at 40 | 3746, 3747 | 41 | −0.005866 | 0.004713 |
| Level 4 at 48 | 4918, 4919 | 97 | −0.003396 | 0.002762 |
| Level 4 at 72 | 1300, 1303 | 79 | −0.002693 | 0.002031 |
| Level 4 at 80 | 1300, 1303 | 79 | −0.004292 | 0.003280 |

Allow 0.000004 on the eigenvalues and 0.000001 on the recovery
limits. The choice of favourable receivers uses the original
two-column calculation. The detector counts are new. No
incidence rate for unselected lines follows.

## Can any single clock rate explain what arrives?

At each fixed destination take the first four settings at
each end on new copies over 25 consecutive services starting
at the listed stop. Form the matrix $P$ of 25 rows and 16
columns of joint success probabilities. **Never divide by
the arrival rate.** Rank does not use a time coordinate or
a choice of ordering of these rows.

Suppose a fixed preparation and reader see an autonomous
Hamiltonian with $D$ distinct energies and $G$ distinct
nonzero positive differences. At elapsed time $\tau$ every
output is a linear combination of one constant and the
cosines and sines of these differences times $\tau$. This
follows by expanding the two sides of the density matrix in
energy projections. Allow any fixed input and output channels,
an arbitrary elapsed-time distribution at each stop and
a scalar delivery probability depending on time and stop.
The time and delivery weights must be the same across settings
at a stop. These averages still multiply the same fixed
response vectors. Hence

$$
 \operatorname{rank} P\le 1+2G\le 1+D(D-1).
$$

Even coherent alternatives for the time of flight admit a
bound. If each amplitude is a sum of scalar path amplitudes
times the same internal evolution, expand that sum as
$\sum_a c_a \Pi_a$ in the $D$ energy projections. Squaring
and averaging gives coefficients of $\Pi_a\rho\Pi_b$ forming
a Hermitian matrix of size $D$. Thus the real rank is at most
$D^2$. Both bounds allow fixed losses at either end. Neither
covers arbitrary path-dependent rotations or a detector that
changes its reading rule between stops.

**All seven moving tables have rank 16.** With random times
an autonomous explanation of this kind would need at least eight
positive frequency differences and five distinct energies. Even
the coherent path version needs four energies. This is a lower
bound in the tested class. Additional states of motion can
contribute to the rank. It is not a count of internal levels
of a discovered particle.

The isolated starting bond instead gives rank three within
resolution. Its repeated fixed pulse has only one frequency
difference. On the moving lines a second check stacks the 25
two-by-two transfer matrices as four-component vectors. These
span four dimensions in the coherent calculation. Two fixed
couplings around a two-level phase could span at most two.

| Route | Lower bound on smallest singular value | Minimum relative error for rank three |
|---|---:|---:|
| World 8 | 0.00000086 | 9.98% |
| World 12 | 0.0000671 | 18.27% |
| Level 4 at 12 | 0.00000957 | 12.47% |
| Level 4 at 40 | 0.00000434 | 6.20% |
| Level 4 at 48 | 0.0000225 | 16.14% |
| Level 4 at 72 | 0.0000110 | 4.56% |
| Level 4 at 80 | 0.0000162 | 23.98% |

For the last column take the Frobenius norm of all singular
values after the third, subtract the error norm and divide by
the measured Frobenius norm plus the error. This bounds the
relative change necessary even with a free rank-three fit.
The [integer check](series.py) verifies the full rank separately.
For the measured proportions $P_0$ it constructs a scaled
integer left inverse $B$ and checks

$$
 \|BP_0-I\|_F + 20(28\times10^{-9})\|B\|_F < 1.
$$

Clearing denominators and rounding square roots upwards makes
the inequality independent of the quality of the proposed
inverse. Every table in the stated entrywise error box then
has a left inverse.

## Precision, scope and replay

Use independent grouped samples with fixed seeds as in the
[band replay](README.md#precision-and-replay). The moving
detectors use $2^{52}$ trials, the repeated comparison
$2^{56}$ and the two clock hands $2^{60}$ per setting.
Use a sampling radius $\sqrt{20/N}$ and add $1.1\times10^{-8}$
for rounding and numerical evaluation on moving and repeated
outcomes. This gives less than 28 parts per billion per entry
in the rank comparison. The clock hands use their original
rounding allowance. Fewer than 40,000 scalar proportions are
used here, including the contiguous far totals. Their combined
Hoeffding tail bound is below $3.4\times10^{-13}$. These
counts express simulation precision.

For arrival effects and Choi inversion, add the gate uncertainty
of the calibrated input or both ports respectively. Multiply
the per-entry bound by the square root of the number of entries
and the spectral norm of the inverse. The orthonormal expansion
and partial transpose preserve the resulting Frobenius bound.
It also bounds each eigenvalue error. For a common far event
invert the sum directly. For the sum of separate local limits
add the individual errors. The matrix calculations assume the
indicated numerical allowances.

**2b · Clock interpretation.** The receivers measure separation
along the same one-dimensional journal ruler. The result
excludes identifying the two orientations with a freely
ticking two-level clock at these ports. It allows a coupled
internal and spatial response, and it leaves other carriers
and encodings open. Neither a proper time in the reconstructed
volume nor a rest energy follows from this signal.

From the [replay environment](README.md#precision-and-replay)
use the same module prefix and Collider checkout.

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.velocity.recoil.gap
python -m "$p.moving" --ldc "$OPH_LDC_ROOT"
python -m "$p.carry"
python -m "$p.series" --ldc "$OPH_LDC_ROOT"
```

Use `--write` with the first and third commands to regenerate
their respective records.
