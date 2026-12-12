# Can a receiver hear the first change without being told when to look?

**Yes, with a continuously armed coherent meter.** In a calculated
follow-up to catalogue event 30004791520251 a single receiver can
date a previously unannounced pulse. The same local interaction can
make the [radial mark](../../turn/README.md#the-clock-test-and-the-missing-scale)
on the first change, with no measured angle sent to the apparatus.
The proposed meter needs additional couplings. Its reaction reaches
the source. A passive flight and a proper clock remain open.

[Replay](read.py) · [Exact codes and predictions](record.json) ·
[Checks](test_flight.py) · [First decisive click](../../../../../record_ball/recovery/vacuum/ray/first/README.md)

| Contact | Receiver | First alarm after launch on shot zero | First identification of 71 and its date | First certain decision with history only since known launch |
|---|---:|---:|---:|---:|
| 51, Near | 1597173411 | 2 | 6 | 49 |
| 1, Far | 1597173328 | 3 | 5 | 49 |

All counts use the [declared comparison schedule](../../../../../../../SPEC.md#declared-construction)
and continuing local records, with the two apparatuses tested
separately. The release `20261203-electric-seams-v1`, Level 202 run
`level202-r3000`, has manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use its [closed aperture](../../../../../record_ball/recovery/vacuum/ray/README.md)
with 27 faces, the six possible sharp currents and the registered
first sharp readings. Only the follow-up supplies the detector
and the extra free history. Neither an alarm nor a causal exchange
with observer 0 was archived.

## 49 is exact for a receiver starting at release

Allow the full local history algebra of the first-click test. The
only changing electric coordinate is X, the smaller-to-larger reading
on the selected link, up to signs and common constants. Incident
magnetic flux at release also gives X₋₁ = X₀ − (CB₀)ⱼ/3 by the
inverse free step. Use the c5 ground with known central offsets.
The local record through count t has t+2 fluctuating coordinates.
It sees exactly 25 positive phases and their distinct conjugates.
This follows from the degree-25 minimal polynomial p of CᵀC on
the incident face, checked again for both stations.

Through count 48 these rows are independent **over the reals**.
Any dependence would give a real polynomial of degree at most 49
vanishing at 50 distinct points. Consequently every change in their
means is reproducible by a finite coherent displacement on the
visible modes. The other local constants agree because none of
the six currents is incident. The commutators and covariances agree,
so these representatives reproduce all local Weyl expectations.
Two finite coherent displacements have nonzero overlap. No effect
can distinguish them with certainty, even on a finite product of
independent copies. This permits a conclusive outcome on **some**
trials, as at count 24.

For a delay variable z put

    D(z) = −z²⁵ p(18−9(z+1/z)),    D(0) = 9²⁵.

Its 50 roots are the phases above. On a free run starting with
electric column E₀, the 51-term sum Σ Dᵢ X₄₉₋ᵢ therefore leaves
only the stationary part

    D(1) [(I − C(CᵀC)⁻¹Cᵀ)E₀]ⱼ.

The replay checks this identity on every electric and magnetic
coordinate. Subtract the known central baseline. The six individual
changes are integers. At Near the result modulo 2 is 1 exactly when
the −3 launch at 71 occurred. At Far the residue modulo 7 is then 5.
It is zero on every blank at both receivers. This includes **all 64**
opening choices. A Fourier meter of size 2 or 7 suffices. Give mode
k the phase 2πk times the sum divided by the modulus, then invert
the discrete Fourier transform. An unknown central baseline can
imitate a launch. This test requires the known origin and release
sector.

## A running comparison without a launch label

Now arm before release. Use one new meter each comparison and
keep 52 successive couplings per meter. Wait for the bank to fill
before admitting a single simultaneous opening of the six contacts.
The release can occur at any later comparison.
Use the same fixed weights throughout,

    W(z) = (1−z)D(z),     Lₜ = Σ Wᵢ Xₜ₋ᵢ.

The extra difference removes the stationary part, including arbitrary
initial offsets. Thus a homogeneous field gives zero at every
completion, including quantum fluctuations. The 51-degree polynomial
is shortest among consecutive electric sums cancelling the 50 phases
and an arbitrary constant. The replay pulls all coefficients back to
the first comparison and gets zero exactly.

An instantaneous sharp launch inserts a scalar into each later
reading. The resulting Lₜ values are integers for these six
currents, verified individually. Only 52 outputs need checking.
Thereafter every term in the window is on the same free solution.
For each completed meter prepare a two-level probe in the plus
superposition and give its second component phase πLₜ. Reading it
in the plus/minus basis returns the parity exactly. Before the
first change the reading is plus. On the two shot-zero fronts
Lₜ is 9²⁵ times −1/27 or +1/243, both odd.

All six individual binary responses are stored in the receipt.
Take their exclusive or for any simultaneous opening. Start at
the first one and discard any earlier count labels. At Near the
prefix **10000** determines both the presence of 71 and the delay
of two comparisons since launch at the first one. At Far **101**
determines presence and a delay of three. One fewer bit in either
prefix leaves alternatives. The two identifications occur at 6
and 5 respectively. Across all visible openings, at most eleven
bits from the first one determine the date and all four bits for
71, 114, 130 and 163. Contacts 7 and 31 are invisible here.
The four silent words have no recoverable date. A second release
during the comparison would require a new decoder.

## A radial mark on that very front

For each window supply a parked balanced pair whose two correlated
orders are the home ±X signs and their partners at the receiving
instrument. Bring in two more plus probes and give their second
components opposite phases ±2Lₜ/(27·9²⁵) only on the partner
of −X. The gain 2/27 is the
[terminal electric phase per third](../../../../../record_ball/recovery/vacuum/ray/transfer/ground/scale/README.md).
The divisor is the leading coefficient of W. Neither depends on
which source fires or when. At the first alarm the phases are
±2d/27 for the arriving electric change d. Count all outcomes
and keep two plus readings. On the two home signs the pass
amplitudes are 1 and r = cos²(d/27). Thus the retained pair stays
pure, its weight is (1+r²)/2 and its X sign is (1−r²)/(1+r²).
Every loss is on −X. A silent opening keeps every pair balanced.
This gives the two conjugate-visit marks, about 1.88168 × 10⁻⁶
and 2.32306 × 10⁻⁸, without feeding the measured phase back as
a command. The meter acts on each offered pair even before the
source identity is known. The carrier assembly and eventual
delivery of flags to a home reader are supplied. Its unconditional
signs stay balanced.

## How the couplings work and what they cost

The chronological construction needs a local phase interaction
exp(i Aₛ Xₛ) each comparison. Aₛ sums the prescribed terms for
each open meter, using mutually commuting probe projectors and
the corresponding partner control. For a single meter completing
at t each coefficient is proportional to Wₜ₋ₛ. Work in the
interaction picture with free motion and a fixed sharp current.
The commutator [Xₛ,Xᵤ] = 18i Hₛᵤ is scalar. Chronological products
give exp(i Σ Aₛ Xₛ) times the extra phase

    exp(−9i Σ_{s>u} Aₛ Aᵤ Hₛᵤ).

Undo each new contribution on the local registers. Terms involving
a meter that already finished sum to zero because its full weighted
field operator is scalar. The completed meter therefore factors
out and can be read immediately, even with newer windows pending.
A control on two overlapping meters finds a nonzero cross term.
Omitting this correction would invalidate the parity test. The same
construction works for D at known release, combining its two initial
terms into one local generator at zero.

These controlled phases and register corrections are extra apparatus.
The largest integer coefficient exceeds 10³⁶. A parity phase error ε
on a completed probe alone gives error probability sin²(ε/2). No
physical precision or stability of the entire circuit is inferred
from integer arithmetic. More importantly, even a meter destined
for the first alarm has already been interacting **before** launch.
Relative to its quiet component the active parity component adds
18πWᵢ times the incident row of C to the magnetic field at each
tap. Forward propagation gives a nonzero shift at source contact
71 at release, exactly 18π times the corresponding first Lₜ.
It closes after the window. The measurement assumes that a fixed
sharp current is still issued independently of the incoming field.
It measures a freely propagated difference under a common drive.

**A reaction is forced in this class.** This conclusion applies to
any homogeneous-background-cancelling linear phase sum on the same
link that responds at the first possible age n. Denote its newest
coefficient by a. In the free histories write
$[E_{71}(0),X_k]=18i J_k$. The same exact pullback checks
$J_0=⋯=J_{n-1}=0$ and $J_n=d$ on each contact, with d the
response to the −3 transfer. The full sum commutes with every
field reading. The brackets before release therefore sum with
their coefficients to $−ad$. The corresponding phase coupling
shifts the source reading at release by $18ad$, while the
measured phase change is $ad$. Setting the relative disturbance
to zero kills this response. This excludes a quiet source for
such a first-front phase test. It says nothing about later
observations or general nonlinear instruments.

The three timing comparisons give ratios 2/3, 6/5 and 1 on the
tested preparations. None supplies the
[required ratio near 81](../../turn/README.md#the-clock-test-and-the-missing-scale)
if the same central source, reciprocal prompt legs and common
linear time calibration are assumed. The comparison of arrival
ages alone presumes aligned rates and symmetric return transport.
The actual home return and proper durations have not been measured.
The stronger detector separates local onset, source identification
and a conditioned home sign. It does not identify a proper radius
or a cosmological constant.
