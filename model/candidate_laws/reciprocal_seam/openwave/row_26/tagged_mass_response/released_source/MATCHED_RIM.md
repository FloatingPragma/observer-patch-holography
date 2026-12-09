# Two stationary sources with identical readings at each holder

On the 52–40 aperture, the six source owners can change their mean interior energy by **0.388583939844 contact units** while matching every instantaneous single-leaf stock and incident-flux measurement. Holding the same clamped outside preparation in both arms, the differential work of reconnecting **each of the six exterior contacts is exactly zero**. An independent simulated measurement of interior electric and exchange energies gives **0.38833741**, with a 99% interval of **[0.38497488, 0.39169995]**. The original pair of stationary preparations on these very contacts gave a resolved nonzero reconnection cost. [Matched selectors and counts](matched-rim.json) · [Original source and control](README.md)

## How to make the comparison

Use the five enrolled contacts on the tree with owners 52 and 40 at its centre and leaves 55, 20, 228 and 43. Their registered charge, flux and enrollment records come from the radius-7,904 cut of release `20261203-electric-seams-v1`. The source is the same charged formation as the earlier boundary-work experiment. Keep the exterior contacts and the face-field evolution parked during preparation. Fix all four initially unresolved colours to colour 1. The detector receives fresh arms with the same exterior preparation. Its access comprises the contemporary leaf stock and incident signed fluxes. A record of the controller's source-selection history is outside this detector.

Start with two distinguishable weak stocks and four colour-1 singles. Any of their 30 ordered placements can be prepared with full adjacent dressed exchanges on the connected tree. The flux on each tree edge is then fixed by the total charge change on one side. These swaps preserve Gauss balance. The first selector is uniform over permutations of the two left leaves and the two right leaves within its selected group. This gives 14 distinct initial mixtures, with representative stocks listed in the receipt in owner order 52, 40, 55, 20, 228, 43. The outer selector uses positive entries of the recorded rational vector in one arm and absolute values of negative entries in the other. Each arm's probabilities sum to one. A classical randomizer can sample the rational choices. Field data accessed during preparation need not be available to the later rim instrument.

Keep all five interior contacts active and apply the same spectral dephasing to each selected input. The full 30-word Hamiltonian has simple spectrum. For each of its 435 pairs of distinct energies, independently choose with equal probabilities between waiting zero contact action and waiting π divided by that energy gap. Averaging kills the off-diagonal entry of that pair. The product of all 435 channels is exact dephasing. The longest individual prescribed wait is below 548 contact-action units. Midpoints of the certified gap intervals make each surviving off-diagonal multiplier less than 10⁻⁸ in magnitude, bounding the trace-norm preparation error per arm by √30 × 10⁻⁸. A physical error δs at a prescribed wait adds at most |gap × δs|/2 to the matched multiplier. Neither the selection nor the wait assumes a global clock. The physical calibration of these source-local action settings is an additional requirement for a physical implementation.

For a stationary mixture dephased under H the mean energy equals its original diagonal mean. In a separate virtual run on the final mixtures, the source owners recorded the odd-swap counts and squared-flux counts on each of the five contacts, using 2²² copies per bank. The reported interval uses a weighted Hoeffding bound for all terms in the energy difference and includes the dephasing allowance. The energy is in the native contact unit. [Portable verification and count model](matched_rim.py)

## Why every single-contact holder agrees

For each leaf the two parked-cut fluxes, where present, are fixed. Its stock fixes its flux on its sole interior edge. If two chamber words have different stocks at the leaf, they differ somewhere in the other five stocks because the conserved stock multiset is fixed. Tracing out those five stocks therefore kills every off-diagonal element of its local stock/flux density matrix. Any single-leaf observable, including a coherent test, has its response determined by three stock probabilities. These probabilities include a normalization constraint. Both source preparations are symmetric under either same-side leaf interchange. Four probabilities suffice to match all four leaf density matrices.

| Leaf | Probability of the neutral weak stock in either arm | Probability of the charged weak stock in either arm |
| --- | ---: | ---: |
| 55 or 20 | 0.270617106826 | 0.127040849656 |
| 228 or 43 | 0.074446161549 | 0.147803060044 |

For a fixed exterior uncorrelated with the newly prepared chamber, partial tracing a one-contact holder observable over that exterior leaves a single-leaf operator. Its expectation is identical in both arms. This settles all six additive switch work terms including the dressed exchange, for any common exterior completion and any common coefficients. It also settles the difference of a physical traction moment **if** that moment is a sum of such one-contact operators with the same geometric weights. The statement concerns the instantaneous boundary at reconnection. Subsequent dynamics on the reopened twelve-owner apparatus, history-dependent instruments and joint coherent holder operators have different supports.

The two original sharp openings after dephasing change the largest of the four recorded stock probabilities by 0.136138924404. The earlier actual work test on these same preparations resolved the switch correction −0.0175579152 in the specified exterior completion. The matched zero is therefore a property of the new source.

## Minimality and an independent check

Form the matrix L with one row of ones and four rows for the single-leaf probabilities in each of the 14 dephased inputs. For M = 18H and the all-word diagonal matrix Q of an initial mixture, project Q onto the commutant of M. Its basis is I, M, …, M²⁹ because M has simple spectrum. The Gram matrix has entries tr(Mⁱ⁺ʲ), and the right-hand side consists of tr(MⁱQ). Solving this system over the rationals gives every entry of L exactly. An independent floating spectral decomposition checks the computed probabilities to 10⁻¹¹. Reduction modulo each of two primes, 1,000,003 and 1,000,033, gives 2,002 nonzero five-column minors out of 2,002. Thus five different groups cannot support a nonzero signed change preserving normalization and rim readings. The six specified groups give one exact null vector. Their mean energy differs. This minimum applies to the number of distinct input groups used across both arms in this preparation class.

The receipt also supplies a ten-group comparison with an energy contrast of **0.295213977912** contact units for which the full *joint sharp stock distribution* of all four leaves agrees. Its stationary energy is checked with its own simulated count banks. Measurements that retain coherent correlations across leaves require a separate comparison.

## The one remaining source identification

Write Π for the spatial trace of the independently normalized physical stress integrated over the source in its weak-field rest frame, in energy units. Suppose that, on the booked chamber, its operator has the form

$$
\Pi=i[H,D]+B+cI+R ,
$$

where D is any time-independent chamber observable and B is a sum of common single-contact holder observables. The two preparations are stationary, have equal trace and have the same single-leaf density matrices. Consequently Δ⟨Π⟩ = Δ⟨R⟩. The identification R = 0 suffices for the integrated active mass difference in units with c_light = 1 to equal the measured interior energy difference, provided the source accounts for the complete changed energy. A uniform bound ‖R‖ ≤ ε gives |Δ⟨Π⟩| ≤ 2ε. The statement uses only the duration-independent stationary readings and the boundary cancellation. It requires no separate measurement of D, an axis-by-axis momentum norm, or each individual traction if the finite decomposition is proved.

This criterion has an exact converse for the class of **all** stationary density pairs on the fixed finite chamber that agree on a specified linear space of holder observables. Traceless differences are orthogonal in the trace pairing to I, the holder observables and every i[H,D]. Any Hermitian element of this orthogonal space commutes with H and, after scaling, is the difference of two stationary densities obtained by perturbing the maximally mixed preparation. Thus an operator has zero contrast for every such pair precisely when it is a scalar plus a holder observable plus an internal commutator. This converse concerns identifiability on the specified algebra. It does not assert native accessibility of every abstract stationary density. The two positive-energy examples above were explicitly constructed by accessible selectors.

The native source controls alone still allow H(λ) = exp(aλ)H at logarithmic proper strain λ. Every unstrained preparation and every rim result above agrees for a = 0, 1 and 2. Their candidate pressures Π = −∂H/∂λ give positive, zero and negative active mass **differences**, respectively. The source-side open premise for the new preparation is therefore the identification of the physical strain response modulo the stationary and boundary terms, or a direct bound on its one remaining contrast. OW-26 additionally needs the normalized weak-field relation from this source to an exterior probe's inward range acceleration at independently surveyed radii and the law's strength in these units. A finite identity would predict that motion below direct range sensitivity. [Finite static mass and flux theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) · [GEM acceptance criterion and apparatus](../../NEWTON_GEM_AUDIT.md)

Run the following command from the RER repository root. The optional `--run PATH` verifies the twelve bounded input rows against the mounted archive as well as checking its manifest SHA-256.

~~~
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response.released_source.matched_rim --verify
~~~
