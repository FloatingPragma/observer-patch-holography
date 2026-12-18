# What maximum randomness selects in Rise

**1 and 2a · Completed records.** Once the opportunities and the calibrated
mean of each kind of sharp reading are fixed, [A3](../../../docs/BASIS.md#a3--maximum-randomness)
selects the **independent binomial counts and reset signs jointly** relative
to a fair labelled-trial reference. Competitors may correlate different
homes, ages, instruments and field readings. One pooled expectation per
setting suffices. The proof also works with a different field reference
under explicit second-moment constraints. These statements concern the
joint output distribution. They leave the rolling equation, calibration
and physical interpretation supplied.

## Conditional experiment and observations

Fix the preparation, release and graph. Condition on a complete discrete
repair schedule G, comprising initial loads, priorities and edge split signs
through the stop. This fixes the services, movement triggers and stop. The
[impulse policy](candidate.py) is fixed, but the times of any replies to
noisy field reports remain variable. No spin outcome controls the schedule.
Use the active journals delivered to homes 0 and 15 and their joint copy.
Each contains all origin counts and active signs. Include a joint patch
with positive weight whenever private outcomes are also compared. Copies,
checksums and deterministic repeated corner entries carry no new trials.
All scored patches must retain the statistics constrained below. This is
a determining cover for these completed comparisons.

A block j records a number Kⱼ of plus outcomes among nⱼ trials. Group
blocks with common calibrated probability pₛ into classes s.

* **Clock probes.** At each complete service age, use separate classes for
  free X, free Y, biased X and biased Z across all 1,280 homes. Each
  block has nⱼ = 256. The [held-gap rotations](GAUGE.md#the-actual-questions-a-home-can-ask)
  prescribe the four means. Detuning changes the bias calibration.
* **Private hands.** A movement on any contact triggers one sign, even
  when the net transfer is zero. Group by parity j and both reset and read
  ages. A gap length alone loses the changing rate. Here nⱼ = 1 and
  pₛ = [1 + cos(Θ + jπ/2)]/2 with Θ the sum of admitted increments since
  reset. Idle and halted increments are zero. A missing sign is a schedule
  marker. If local seals are included, constrain their classes separately
  on the patches retaining them. [Lab delivery](../unison/candidate.py)
  sets the phase increment to zero before [sealing](../unison/versions.py),
  so the final read uses the remaining accumulated angle.
* **Additional port panel.** [The panel](panel.py) supplies 576 regular
  settings (12 ray pairs × 12 ports × four signed angles) and 48 muted
  settings. For each setting two homes contribute a fresh 256-trial count
  per repair commit. Homes 1248–1279 record −1. The imposed probability is
  the sharp analyzer probability of that prepared and driven copy. Pool
  over the two homes and all commits at that setting. This gives 18,944
  trials per setting in panel and 99,840 in reach. In reach the panel runs
  on all 195 commits, including the 158 before the rolling release. It
  never measures the retained private hand.

The service markers and [fixed-point wave columns](PROBE.md) are deterministic
given the protocol and G. They belong to the common support. This supplies
their entire rule.

## Selection without an independence constraint on competitors

Give each labelled binary trial a fair reference. After compression the
reference weight of count k is C(n,k) 2⁻ⁿ, where C is the binomial coefficient.
Use independent reference blocks and a compatible reference for the remaining
field records. For each class s impose just

    E[Σ_{j∈s} Kⱼ] = pₛ Nₛ,       Nₛ = Σ_{j∈s} nⱼ.

These are ensemble statements about recorded totals. They do not fix the
individual counts, variances or correlations. For deterministic probabilities
0 or 1 the mean constraint forces the singleton support. On the other
classes the candidate product law σ relative to the reference τ contributes

    Σₛ [ log(pₛ/(1−pₛ)) Σ_{j∈s} Kⱼ + Nₛ log(2(1−pₛ)) ]

to log(dσ/dτ). Every competitor ρ has the same expectation of this term.
First take the same field law in τ and σ. For finite cost, subtraction gives

    D(ρ‖τ) − D(σ‖τ)
      = D(ρ‖σ) + (Eρ − Eσ) log(dσ/dτ)
      = D(ρ‖σ) ≥ 0.

For protocols without spin-to-drive feedback this gives factorization
even conditional on the field readings. The two-way protocol below
requires a distinction between a raw field report and its residual. Scores on completed patches add with positive weights. Equality
fixes each determining marginal and hence the joint output law. The argument
on the labelled refinement gives independent individual trials if those
labels exist. A count alone cannot reveal correlations between hidden trial
labels that preserve its distribution. For instance, the binomial count law
admits both uniformly permuted click labels and the convention that the
first K positions are the positive ones. The [finite history projection](../../../Lean/InformationProjection/HistoryLaw.lean#L350)
uses the same exponential-tilt identity. The continuous extension below is a
direct density argument.

## A broader reference for the field

On the ideal meter journals retain the absolute split contrasts
|√s(lo−hi)/2| and stack every opening edge average, closing edge, both
pins and rate. Subtract the response to the known transfers and recorded
drives from the latter stack. The [linear strokes](../unison/round_screen/FIELD.md#the-two-instruments)
give the residual M X + ε, with opening covariance 1.5 I and independent
noise covariance K including recoil. Positive imprecision makes K positive
definite. The subtraction is invertible in time order. Past reconstructed
readings determine any reply before the next stroke. Conditioning on the
resulting trigger times instead could truncate the residual distribution.

In these coordinates the target law is a Gaussian restricted to positive
split magnitudes, with covariance before restriction

    V = I ⊕ (1.5 M Mᵀ + K).

The split coordinates are independent half normals after restriction.
Each has second moment one. Their cross moments need not vanish. The
full eigenspace of V at eigenvalue one contains the entire split block,
so its expected squared projection is unchanged. Take a white Gaussian
reference of variance L greater than the largest eigenvalue of V, restricted
to the same orthant, then restore drives by the same causal rule. For each
eigenspace Π of V with eigenvalue λ, require the observed coordinate vector
z to satisfy E‖Πz‖² ≤ λ rank Π. The extra log density ratio is a constant
minus

    ½ Σ_Π (1/λ − 1/L) ‖Πz‖².

Consequently its competitor expectation is at least the candidate's, giving
the same uniqueness inequality with ≥ in the last step. The reference now
allows distinct noise shapes. The constraints supply the spectral budgets
and axes of the complete calibrated covariance. This is stronger input than
the [hotter opening argument](../unison/round_screen/ENTROPY.md#two-precise-a3-statements).
The proof selects the Gaussian shape under those budgets. It cannot derive
the calibrated response or recoil from entropy. For binned or cutoff fields
the first, same-field proof still applies if the same sharp probes and
exogenous schedule are retained. The Gaussian density proof needs its own
replacement there.

## When the signs themselves trigger signals

On [Pair and Duplex](BALL.md) the parity of a local X count chooses a
drive sign. The *raw* later field reports can carry that bit. At fixed G
retain the sharp blocks and let z be the vector of field residuals after
subtracting all registered drive responses in chronological order. In
the ideal linear instrument the change (reports, counts) ↔ (z, counts)
is invertible. The next drive depends only on the already reconstructed
history and the new sign at the preceding commit. At each step the
subtraction is a translation given earlier data. The sharp trials and
z factorize under the candidate, since the perturbations are classical
displacements, independent of the meter noise and unable to affect
the ideal comparison splits or the reference. Use the same causal
restoration map in the reference and in the candidate. Relative entropy
is invariant under this common bijection, so the two proofs above apply
in the residual coordinates. In particular no conditioning on the observed
sequence of transmissions is allowed. For a finite apparatus one may
instead keep the entire conditional law of the field given the sharp
blocks the same in both distributions. Its kernel cancels in the
likelihood ratio. This weaker statement requires no Gaussian translation
identity and leaves that kernel supplied.

## Selection of schedules and controls

Releasing G changes the question. On a finite horizon with explicit timeout,
let the reference draw independent uniform three-valued opening loads and
otherwise use the same priorities and fair splits as Rise. The candidate's
[opening log ratio](../unison/PREMISES.md#a3-and-the-choice-of-reference)
is N log(15/7) − C log 5 for N homes and C opening nonsingles. Restricting
both laws to a common positive-probability event of G adds a constant.
At fixed G the conditional minimum cost is

    d(G) = D(fieldσ‖fieldτ | G) + Σₛ Nₛ D(Bernoulli(pₛ)‖Bernoulli(1/2)).

With the conditional constraints above, the full projection therefore
follows if Eρ C ≤ Eσ C and Eρ d(G) ≥ Eσ d(G). For example, keep the
duration distribution and expected opportunity counts in each calibrated
class fixed. The residual field cost depends only on duration at fixed
chart. Apply the inequalities on each scored patch. The unselected
opening expectation 2N/7 need not survive duration selection. Indeed the
chain rule splits the excess cost into the schedule divergence against
the intended schedule, the opening-budget term, the change in expected
d(G), and the nonnegative conditional excess from the proof above. Without
opportunity constraints, at fixed openings a reference schedule tilted by
exp(−d(G)) lowers cost whenever the intended conditional schedule is the
untilted reference and d varies. Shorter exposure or fewer resolved signs
can save entropy cost. An opening constraint alone generally fails.

[The duration search and follow-ups](PLAN.md) reuse selected allocations.
The conditional proof applies separately to each fixed preparation.
[Matching](panel.json) verifies identical common readings between panel
and quiet, and between reach and horizon. It supplies no extra independent
draw of those readings. Selection on outputs, correlated random streams
across controls or pooling over preparations requires the joint protocol.
A fixed pseudorandom seed itself has no ensemble entropy to maximize.

## A reference choice the records distinguish

The muted analyzer has probability 1/2 by the overlap of the prepared and
analyzed rays. A reference uniform on the **257 possible counts** would
already satisfy the same mean. Its maximizer leaves each muted count uniform.
In [panel](records/panel/lab.npz) and [reach](records/reach/lab.npz) there
are respectively 3,552 and 18,720 muted blocks. Every count lies from 97
through 159. Under independent uniform counts this event has probability
(63/257) raised to the number of blocks. Under the fair labelled reference
the one-block outside probability is twice the sum of C(256,k) / 2²⁵⁶ over k = 0,…,96. The
probabilities of no outside counts are 0.763 and 0.241. The paired homes
also disagree in 1,709 of 1,776 and 9,062 of 9,360 comparisons, excluding
one duplicated count per pair. This is a descriptive control chosen while
examining panel. Replay from each [received](receive.py) laboratory array
with `lab[:, :1248, 14].reshape(-1, 2, 624)[:, :, 576:]`.

[The private-sign comparison](PHASE.md) separately tests the transfer of
the time-dependent spin calibration. Neither comparison establishes exact
ensemble means or uniqueness of the reference. Without the means, fair
signs win. A3 here selects neither the sharp probabilities, the port algebra,
the zero-energy preparation nor a physical spacetime.
