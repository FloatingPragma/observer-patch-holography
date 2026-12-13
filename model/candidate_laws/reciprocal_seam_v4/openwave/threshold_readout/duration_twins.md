# Do local duration responses fix the delayed charge signal?

**No, even with the first arrival and its signed amplitude.** Two stationary preparations agree on every unpulsed joint charge histogram and all fifteen first derivatives for the five cuts over three visits. Holder 53 first detects a signed change of +.003 at count 9 for either preparation. Three counts later the changes are +.003 and −.003. Exchanging sender and receiver gives the same comparison.

[Source and readings](duration_twins.json) · [Calculation](duration_twins.py) · [Checks](test_duration_twins.py) · [Charge-only comparison](twins.md) · [Conserved duration response](../consensus/lapse.md)

## An independent timing comparison

Use [the six holders and stationary modes](twins.md#what-the-holders-compare) of Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Two lowers and four colours move on 14–32–35–34–73–53. Hold two balancing colours and the exterior. Contacts and order come from the archive. These are simulated follow-ups with supplied stationary mixtures. Each holder counts continuing records from release, including waits. Read each stop on fresh copies.

The layers A, B, C visit cuts (3), (2,4), (1,5) in that order. At 14 apply a first-count circulation ±q on cut 1 with its [return](dressing.md#a-source-and-a-receiver-on-the-same-guide). Undo it before count 2. At 53 compare the probabilities of a lower, minus arm minus plus arm, calling the difference D. To reverse direction supply ∓q on cut 5 and read at 14. The change of orientation preserves the phase convention. No response is sent back within a trial.

The circulation acts as exp(iβP) on the plus arm up to a common phase, where P projects onto a lower at the sender, β = 8χq and χ = 1/108. Until the first visit to cut 1 this mark stays local. In order, the earliest contacts that can carry it over the five cuts occur at counts **3, 5, 7, 8, 9**. This follows by commuting the mark past disjoint contacts and the idle electric terms in the local matter and link representation. The reverse order from the other end gives the same five counts. Every earlier receiver difference is zero. The nonzero signals below attain that bound. This measures five enrolled links in nine matched counts for this protocol. It supplies neither a proper radius nor an invariant velocity.

For receiver projector R pulled back to launch as Rₜ, the exact identity from [the two pulse signs](twins.md) is

    Dₜ(q) = 4 sin β Im ⟨Rₜ P⟩
          = −2 sin β · d⟨exp(−iαP) Rₜ exp(iαP)⟩/dα at α = 0.

Thus opposite integer settings extract a causal linear response with no small-pulse approximation. A sum of disconnected single-holder means cancels. The derivative is with respect to a local phase. It is distinct from the derivative with respect to a duration.

## Which first derivatives are held fixed?

On unpulsed copies record the probabilities of all 15 pairs of lower positions at counts 0, 1 and 2. Stationarity repeats these histograms. Also test the odd sign of the whole exchange, including its reciprocal electric write, immediately **before each active contact** on separate copies. These are five more binary probabilities. The unpulsed records for the two preparations are

| Reading | Either preparation |
|---|---:|
| Probability of each pair at each stop | 1/15 |
| Odd probability at each active contact | 4/15 |
| Mean electric square on cuts 1 through 5 | 32/3, 112/15, 32/5, 112/15, 32/3 |
| Mean generator for A, B, C, radians per count | .81394075, 1.23281977, 1.23281977 |
| Mean over the three counts | 1.09319343 |

Let U be a complete sweep. Formally lengthen the contribution of cut j in layer r by a factor τᵣⱼ. Its generator is hᵣⱼ = χEⱼ² plus g(I−Sⱼ) on active cuts, g = π/4. The five terms commute within a layer because a swap writes only its own link and active contacts are disjoint. In the supplied action convention,

    i ⟨U† ∂U/∂τᵣⱼ⟩ = ⟨hᵣⱼ⟩ just before layer r
                    = χ ⟨Eⱼ²⟩ + 2g Pr(odd) on an active cut.

The second term vanishes on an idle cut. The squared fields follow from the two positions with the fixed exterior. Parked exterior costs are common and omitted. This gives all fifteen derivatives at τ = 1, including every linear combination of them. The [test](test_duration_twins.py) checks each by changing one duration inside the corresponding exponential. A mean obtained by averaging the whole sweep over any distribution of starting sweeps is unchanged here by stationarity.

## Why the static frequencies have rank at most thirteen

The 50 probability rows act on 15 populations in a supplied basis of stationary modes. Use a reflection basis as in [the earlier dimension argument](twins.md#why-unperturbed-charges-leave-information-out). One more exact symmetry reduces the rank.

Write A, B, C also for the three layer unitaries. Let D₁, D₂, D₃ denote the diagonal electric phases on just the cuts belonging to each matching. Write A = A₀ D₂ D₃ and C = C₀ D₁ D₂, so that A₀ and C₀ retain their own active electric prices. All the layer generators are real symmetric. The central and outer active factors act on disjoint contacts. For the diagonal rephasing Q = D₁^(1/2) D₃^(−1/2), B commutes with Q, and

    Z = Q A C Q⁻¹
      = (D₁^(1/2) A₀ D₁^(1/2)) (D₃^(1/2) C₀ D₃^(1/2)) D₂²

is symmetric because the displayed factors are symmetric and commute. The sweep viewed just before B is AC B. After rephasing it is ZB. At the halfway point of B, with its symmetric half turn T, this becomes T Z T. The real and imaginary parts of a symmetric unitary are real symmetric matrices and commute. Here both commute with reflection. Choose common real orthonormal eigenvectors y. For each such mode the rephased inputs and outputs of B are T⁻¹y and Ty, complex conjugates. Rephasing does not affect probabilities. The entire histogram is therefore unchanged by B. The halfway point is a mathematical factorization and requires no intermediate record.

The initial histogram has nine reflection orbits. The changes under A and C must be opposites. Their respective spaces of reflected exchange differences have dimensions 2 and 4 and their span has dimension 5 by [rational elimination](test_duration_twins.py). Their intersection therefore contributes at most one further dimension. Reflection identifies the two outer active signs and likewise the two inner signs. In total the rank is at most 9 + 1 + 3 = 13, including normalization.

## A positive preparation certificate

Append the two signed rows D₉(21), D₁₂(21) to the static matrix. The [receipt](duration_twins.json) stores probabilities per mode on a grid of 10⁻⁸. Rows are the three histograms in the registered sector's word order, five odd frequencies in cut order and both arms at 9 and 12, minus arm first. The smallest singular value of the augmented matrix exceeds .01405 by integer principal minors of its shifted Gram matrix. Suppose every probability including rounding is within 10⁻⁶ of the corresponding exact calibration. The operator error is at most √(15 × (50 + 8)) × 10⁻⁶ < .00003. Hence the true lower bound exceeds .014.

Consequently the static part has rank exactly 13, and on its two-dimensional kernel the two signed readings cover the plane. Start with equal populations, whose signed readings vanish. For either target (+.003, ±.003) there is a unique population change x keeping the static record fixed. The [integer checks](duration_twins.py) give a vector z per target in units of 10⁻⁸, with norm below .06 after conversion and residual below 10⁻⁶ on the rounded matrix. Thus

    ‖x − z‖ ≤ (10⁻⁶ + .00003 × .06)/.014 ≤ .0002

in converted units. Each new population exceeds 1/15 − .0602, and normalization follows from any complete histogram. This existence proof assumes the indicated mode preparation and symmetry. The required probability accuracy is an allowance, with no claim of achieved counting precision or a formal error enclosure of the numerical propagation.

## Held pulse and a more informative receiver

The size-21 contrasts at 9 and 12 **select** the examples. For the separate size-7 pulse the [calibrated price](dressing.md) predicts a factor sin(56χ)/sin(168χ) = .49565150 for every contrast. The third delay is also outside the two constraints. Direct evolution gives

| Pulse | Count | Preparation 1 | Preparation 2 |
|---|---:|---:|---:|
| 21 | 9 | +.00300000 | +.00300000 |
| 21 | 12 | +.00300000 | −.00300000 |
| 21 | 15 | +.00359616 | −.02234454 |
| 7 | 9 | +.00148695 | +.00148695 |
| 7 | 12 | +.00148695 | −.00148695 |
| 7 | 15 | +.00178244 | −.01107511 |

Keeping the two raw arm frequencies at count 9 already distinguishes the preparations. For q = 21 the minus arm alone reads .33570071 versus .33777369. Both arms together with the static data give a smallest singular value above .0137 on the rounded bank. Only the signed difference was held fixed at that count.

## A minimal reader for unknown stationary weights

**Fourteen independent scalar probabilities suffice by count 9.** This counts linear readings on fresh copies of any mixture of the same 15 calibrated modes. It assumes a fixed guide, clock, mode basis and pulse protocol. Number locations 0 through 5 along the path. Read

* at launch, the four lower pairs (0,3), (0,2), (0,1), (1,2),
* after one count, the five pairs (0,5), (0,4), (1,4), (1,3), (2,3),
* each odd frequency on cuts 1, 2, 3 just before its active visit,
* both raw size-21 pulse arms at count 9.

Append normalization. These are zero-based rows 3, 6, 10, 11, 15, 16, 19, 22, 27, 45, 46, 47, 50, 51 of the calibration with a row of ones prepended to form M. Its smallest singular value exceeds .0082 on the rounded bank. Given readings y, recover p = M⁻¹y. For any later stop the calibrated pure-mode responses form a row d. Predict d M⁻¹y. The same decoder works for new mixtures and any pulse with known pure-mode responses. Predicting beyond the calibrated stops requires the sweep model or another calibration of d.

**Why fourteen are necessary.** The [earlier bank](twins.json) of 14 size-7 signed responses at sweeps 3 through 16 plus normalization has smallest singular value above .0045 after rounding to the same grid. Both rank tests tolerate the stated 10⁻⁶ allowance, since the operator errors are below .00003. Even discarding sweep 3, the entire later sequence separates all mixtures. A difference sequence is a finite sum of powers of nonzero sweep multiplier ratios. If it vanishes at every later sweep it vanishes backwards by the associated recurrence. Thus predicting all future contrasts on this family requires distinguishing every population vector. Fewer than fourteen scalar linear readings leave a nonzero direction about the equal mixture. For a reader already holding the full static data, exactly two additional independent scalars suffice and are necessary.

The [check](test_duration_twins.py) reuses the two deposited banks. With the weights withheld it predicts both size-21 count-12 contrasts to within 3 × 10⁻⁹ and all six listed size-7 contrasts to within 2 × 10⁻⁸. For the 14 earlier size-7 targets the sum of absolute coefficients of d M⁻¹ excluding normalization stays below 111. With each calibration and input probability accurate to ε, a signed prediction then has error at most (2 × 111 + 2)ε against the true mean. This uses positivity and unit sum of the true weights. Longer times require their own error bound.

**Consequence for an effective action.** These local first variations, even augmented by the common arrival time and first signed response, cannot determine the later charge susceptibility. A reconstruction using only those inputs and one speed or lapse would give the same prediction twice. Additional material data can distinguish the preparations. The argument does not equate the charge response to a metric response, establish the local spacetime stress tensor or exclude a common geometry with different material correlations. It also does not identify a running coupling or a rest mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.duration_twins"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_duration_twins" "$p.test_twins"
~~~
