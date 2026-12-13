# Can a terminal comparison detect an earlier separation?

**On every trial, compare the released ten with one independently prepared reference.** The predicted even frequency is 7/12 for the free launch. It is below .5512 if, at any one of the first 77 counts including release, the two colour teams were independent or a mixture of independent teams, followed by the same free motion. The comparison needs neither a selected return layout nor a record of when the rival separated.

[Calculation](history_sign.py) · [Predicted frequencies](history_sign.json) · [Integer checks](test_history_sign.py) · [Why selecting one layout can hide the difference](recapture_cost.md)

## What the observers do

Use the [six signed preparations](escape.md#one-launch-and-one-release) from holder 1557806156 to 1557806862 on Level 202, radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies wiring and priorities. These are simulated follow-ups. Keep the companion and two vacancies mobile, the exterior fixed at zero and faces parked. Holders align continuing counts since release including waits.

* The unknown launch can use any mixture or coherent combination of the six inputs. Independently prepare a second guide, choosing one of the six columns uniformly at random. Keep this reference free of intermediate measurements.
* At a common count, for example 76, compare the two **complete** guides for even exchange. Include every stock and link write. One implementation measures exchange at each corresponding register and multiplies the signs. Retain both outcomes, independent of every layout and earlier answer. Two copies, matched clocks and a coherent comparison on the physical register space are supplied.
* Write Fₜ for the isometry from the six inputs to a freely evolved guide at count t, Πₜ = Fₜ Fₜ†. The reference mixture is Πₜ/6. The swap identity gives the even probability on a test ensemble ρ as

      p₊ = 1/2 + tr(Πₜ ρ)/12.

For the free launch the trace is one. Exchange commutes with identical subsequent evolution on the two copies. Thus the same formula can be evaluated at any earlier count t from which both guides follow that same unitary. This includes any amount of coherent reassembly. An unknown t may vary **classically** across attempts, independently of the reference draw. The bounds apply when t is between 0 and 76 inclusive and no later than the detector. They do not require the terminal count itself to be at most 76 if subsequent motion stays identical.

## Independent teams, even with coherent layouts

At count t resolve a layout in the mathematical comparison by specifying each position as vacancy, upper, lower or positive slot, with its electric writes. Take the first and last three positive slots in path order as the two teams. Assume that conditional on each such layout the six colours are separable across teams. Within a team allow arbitrary correlations. Allow all coherences between layouts. No intermediate layout measurement is required.

Let D project on the product of the two alternating triples. Let O project on the four shared octet directions of the [five-dimensional colour space](octet.md#where-the-three-bits-come-from). Both projectors include every layout. The free input stays in D+O. The rival need not. On any product of the two teams let a,b be their local determinant probabilities. The probability of D is ab. The local octet amplitudes uᵢ and vⱼ are vectors of length eight, with two possible octet copies per team. Each joint octet comparison pairs the eight labels with amplitude 1/√8. Thus eight times the total O probability is bounded by

    Σᵢⱼ ‖uᵢ‖² ‖vⱼ‖² ≤ (1−a)(1−b).

Consequently tr[(D+8O)ρ] ≤ 1 by convexity on each layout. This sum depends only on the diagonal layout blocks. To cover all off-diagonal terms as well put W = D+8O. Its inverse on the free colour space is D+O/8. For every vector y,

    ‖Fₜ† y‖² = ‖Fₜ† W⁻¹ᐟ² W¹ᐟ² y‖²
              ≤ ‖Fₜ†(D+O/8)Fₜ‖ ⟨y|W|y⟩.

The coefficient is (1+7λ)/8, where λ is the greatest eigenvalue of Fₜ†D Fₜ. The calibrated upper bound λ < .559 at **every count 0…76** gives tr(Πₜρ) < .614125 and p₊ < .5512. This argument uses the entire guide even if the two teams themselves could compare only sharp positions.

## Can the observers also ask about neutral order?

**Yes, with one binary question at the end.** On each guide ask whether the four neutral ranks lie outside the uniform sum of their six orders. This is the projector P for [K ≠ 1](../row_15/companion_shift.md#what-the-holders-compare). Supply a coherent comparison that leaves the two passing sectors K = 0 and 1/3 unresolved, without recording the layout or which neutral seat is vacant. Record Y, the frequency that both guides pass, and E, the frequency that both pass and the complete exchange is even. Count both per original attempt.

Every launch term starts with the same neutral order. Thus Fₜ†PFₜ = pI with p = 5/6. The identity holds at every count because moving past a charge preserves neutral order and a neutral permutation fixes the uniform ray. The same six-dimensional signal survives on the passing guide, with normalized map G = PFₜ/√p. In the free comparison Y = 25/36 and E = 175/432. **The statistic 12E − 6.8684Y exceeds .0913 for the free launch and is below .0604 for the independent-team rival at any of the same 77 earlier counts.** Absolute errors of .0005 on each joint frequency still separate the predictions.

Indeed at the rival count put s = tr(Pρ) and m = tr(GG†ρ). Commuting P back through the common free motion gives Y = ps and E = Y/2 + pm/12 by the exchange identity. P commutes with D and O because they act on the positive ranks. Hence ‖G†DG‖ ≤ .559/p < .671. A coherent question on neutral orders can entangle the colours selected by its answer, so we impose separability only **before** selection. It gives tr(POρ) ≤ tr(Oρ) ≤ 1/8. Weighted Cauchy as above with W = P(D+5O/3) now gives

    m ≤ ‖G†(D+3O/5)G‖ tr(Wρ)
      ≤ (.671 + .329 × 3/5)(s + 1/12) = .8684(s + 1/12).

Multiply by p and subtract .8684Y to obtain the ceiling. The guide can show this difference even after excluding the uniform neutral motion. It requires the additional supplied measurement and gives a smaller margin on the original attempts.

**Finer records change the comparison.** If the test guide records K = 0 versus 1/3 on passing and ignores the answer, Y stays fixed but E drops to 163/432. In the exchange term the squared weight (5/6)² becomes (1/3)² + (1/2)². This changes the blind exchange reading even though each sector alone on the complete free guide still carries all six launch directions. Restricting the [compact report at count 20](../row_15/neutral_escape.md#how-much-identity-does-a-sector-record-cost) is different. There the uniform sector alone leaves only four directions, whereas the coherent nonuniform part retains all six. The history bound uses the complete guides. It does not transfer to that compact filter, an earlier vacancy record or a permanent record of each neutral order.

## What a definite answer would change

For a yes/no question S, set C = Fₜ† S Fₜ. Any ensemble supported on yes has tr(Πₜρ) ≤ λmax(C), because SΠₜS and C have the same nonzero eigenvalues. For no the bound is 1−λmin(C). Take the larger bound if an observer recorded the answer and kept both outcomes. This requires a repeatable question whose outcomes remain in their respective subspaces at t. The test guide alone has no coherence between them. In particular either definite answer to D gives p₊ < .5602 at any of the 77 counts, even if a no answer retained shared octet correlations.

| Question | Counts | Uniform interval for C | Even probability with either answer |
|---|---|---|---:|
| Two colour determinants D | 0…76 | (.278, .559) | < .5602 |
| [Electric gap](rank_gap.md#what-the-twelve-holders-compare) | 16…76 | (.313, .492) | < .5573 |
| [Higher split](rank_gap.md#two-local-determinants-then-one-more-chance-to-meet) | 16…76 | (.014, .130) | < .5822 |

The electric question requires a zero between the fourth and fifth nonzero charges. A higher split requires neutral sides, a vacancy there, both determinants and squared cut sum above 12. Even including earlier counts, a **yes** on either question bounds the trace by .545 or .164 respectively. These bounds allow arbitrary coherent vectors inside the individual result, including all higher split directions. Recording only one particular split word is a different no question. Projecting onto just the two [specified split words with D](retention_sign.md#a-split-that-can-imitate-the-sign) at 36 has rank at most two on six inputs. Some free launch then never gives yes and an unread binary question can have no effect.

## A control with real losses of interference

At 36 copy the higher-split answer into an unread register. Continue to 40. No attempt is discarded. For a unit input x the overlap with the reference span is ‖Cx‖² + ‖(I−C)x‖². Reversing the phase on yes without copying the answer instead gives ‖(I−2C)x‖². The detector can therefore respond even when all sharp split frequencies at 36 agree.

| Operations on the test guide | Predicted p₊ at 40 |
|---|---:|
| None | 7/12 |
| Copy the higher-split answer | .5753 to .5805 |
| Copy it, then also record which of the two [recapture layouts](recapture_cost.md) or neither at 40 | .5753 to .5805 |
| Reverse the higher-split phase | < .5776 |
| Same phase reversal on both guides | 7/12 |

The three-outcome layout check includes failures and the earlier no branch. The [calculation](history_sign.py) propagates the two amplitudes separately and sums probabilities across distinct records. The last control deliberately spoils the reference. Indeed any unitary confined to the six-dimensional free range also escapes this comparison.

## Resolution and scope

For each stop and question the receipt stores [36 binary probabilities](escape.md#how-36-binary-frequencies-suffice) in billionths, including misses. Integer leading minors on the real form certify the bounds. The first table allows 10⁻⁵ total error per calibration frequency, costing less than .00016 per matrix by row sums. The second table gives nominal intervals. The same error per control frequency would widen its numerical intervals by .00016. A separate terminal even-frequency estimate would require its own precision. For example absolute error .001 still separates the free prediction from the independent-team ceiling. No sampling precision or propagation enclosure is assumed.

The comparison excludes the stated rival preparations statistically. An unmeasured flight can still have a nonzero split amplitude. Coherent sums across putative split times, later interventions, incomplete guide comparisons and a failed reference can evade the argument. It establishes neither a unique unobserved history nor a bound body below a measured separation energy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.history_sign"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_history_sign" "$p.test_octet"
~~~
