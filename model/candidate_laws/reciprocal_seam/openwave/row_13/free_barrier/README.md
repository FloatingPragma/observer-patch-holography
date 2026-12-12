# Can ordinary exchanges pay for a zero-cost separation?

**The middle group can finish apart at exactly its starting field work, yet every order of the exchanges on this patch incurs an intermediate cost.** For the 27 eligible charge patterns across the two [uniform launches](../uniform_source/README.md), the peak exceeds 0.0122797 even allowing arbitrarily many free field steps. With the field parked, one programme for all these patterns needs a peak between 0.35375 and 0.35575.

Impose the stronger condition of exact energy conservation on each disjoint set of contacts, including its power supply. Then **no charge can move from either launch**, for any size of supply, if all other seam fluxes remain untouched during that operation. A second layout genuinely moves a whole triple with a store of 2/9. A negative control on the original positive launch separates all three triples using only neutral moves. These distinctions matter for binding.

[Design](DESIGN.md) · [Search](barrier.py) · [Contacts](gates.py) · [Receipt](receipt.json) · [Checks](test_check.py)

## What is followed

Start with the nine holders whose signed coincidences and [exchange contrasts](../uniform_source/README.md) identify three triples. Outward sums in thirds are +1 for each colour and either 0 or −3 for the weak member. An occupancy report distinguishes an upper from a vacancy. N has group totals +2,−1,−1 in some order. P has +2,+2,−1. The compensating probe stays fixed and does not count toward connectivity. In a sharp trial we may track these members by their booked transpositions. Such disclosure can destroy the joint interference. Retaining three connected signed triples after a split is a weaker comparison.

Ordinary release means only quiet services on singles and vacancies, and [c2/c3 field steps](../../../SPEC.md#electric-seams) on continuing local records. All 36 material columns keep their charge and occupancy. The joint comparisons survive these waits. So does an already disconnected placement. This supplies a baseline without a moving alternative. The following interventions are commissioned.

## An actual route and a lower bound for every ordering on the patch

On 18 of 81 N assignments and 9 of 81 P assignments the lower is at 10 in the middle triple (10,11,36). Test the translation to (33,35,74) from [the six-seam alternative](../local_exit/README.md). Use the entire induced patch on these six owners plus 13, including 36–74. Every booked operation is a full exchange on an enrolled seam, or a set on disjoint endpoints. No other matter moves. Check the total field work on all 105 seams after every operation. A free wait can precede any next booking. The terminal stocks are a separate connected triple apart from the other two connected groups.

Use the [c4/c5 field ledger](../work_record/energy_reference/README.md), above vacuum and divided by 18. Compare **mean** field work on each sharp assignment separately. The initial gradient E₀ is fixed by divergence. It is orthogonal to all circulations. Write R for the bound on the starting transverse displacement in the conserved quadratic norm. The [source receipt](../unconditional_breakup/receipt.json) gives R below 0.00175.

1. At any appointment the gradient price G of the current charge pattern is a lower bound on the total field price. Minimize the largest G minus initial G over all routes on the 105 possible placements of two colours and one lower among seven holders. Subtract R²/18 for the launch. This bound allows unlimited waits, arbitrary residual rotation and free choice of either permutation of the colours. It even lets each assignment choose its route.
2. Between field steps the cumulative signed current f is an integer on each of the seven edges. For a stationary launch the work increase is exactly (‖f‖² + 2 E₀·f)/18. Track the seven currents as well as the labels, including circulation round the cycle. Require the final current to be the gradient of the potential +1 at 10 and −1 at 33, zero elsewhere. This is the net shift of the six-seam gate. Its price change is zero even with the actual residual, since that residual is transverse. The endpoint condition is stronger here than in step 1.
3. At either resolution extend a route by each of the 22 nonempty matchings, dropping equal-charge moves that leave the search variables fixed. Visit in increasing order of the maximum price so far. First arrival gives the least peak by the monotonicity of a maximum. Only finitely many integer currents have price below a finite candidate since the quadratic is coercive. For a common programme take the largest price over all 27 patterns at every extension, with each increase referred to its own release.

| Preparation | Least relaxed barrier across eligible words, before R correction | Range of optimized peaks, stationary start and no waits |
| --- | ---: | ---: |
| N | 0.01227998 | 0.19788510 to 0.25429982 |
| P | 0.02557357 | 0.19788510 to 0.20823888 |

The optimum **common** peak is 0.354747680 rounded. Fifteen serial swaps attain it, with no branch-specific ordering. The [receipt](receipt.json) numbers the seven links from zero. Replaying its schedule on [registered currents](../../../electric.py) carries 10→33, 11→35 and 36→74. All other occupied stocks stay put. The optimum allows both colour orders, so this specific one attains the same lower bound.

For the delivered launch, each prefix changes the nominal increase by at most 2R‖f transverse‖/18. At any peak below 0.4, nominal or actual, the total displacement norm is below √(18 × 1.43) since the initial gradient costs less than 1.03. The transverse part of f has norm at most this plus R, below 5.1. The error is below 0.000992. Thus the common optimum lies between **0.35375 and 0.35575** with the real residual. The receipt prices the field contribution. It gives no guarantee of a finite controller implementing the bookings at that cost.

## Exact energy conservation at each operation is more restrictive

Let U be any operation commuting with the isolated energy H + Hₑ. H is the [quantized c5 quadratic](../free_threshold/README.md), including its gradient. Hₑ accounts for every changing auxiliary energy, on separate degrees of freedom. U can affect only the fluxes on one fixed matching during the operation. In particular it commutes with every untouched electric observable. Demand these conditions on the operation, not just equality of the initial and final expectation. This is an extra hypothesis on alternatives, **not** a rule the specification places on booked exchanges.

An untouched flux's gradient component must also commute with U. To see this, conjugate that flux by the energy operator's unitary group. Its stationary part is the gradient on this complete sphere. The other terms are linear oscillator coordinates at the 26 positive frequencies 2ω. The external part commutes with the flux. For each frequency average the identity conjugation with the conjugation at parameter π/(2ω). The product of these averages kills all moving terms exactly. Each term of the average commutes with U. Equivalently average the scalar matrix elements on finite-energy vectors. This algebraic projection requires no intermediate measurement, no empty modes, no radiation tail estimate and no identification of the conjugation parameter with physical time.

Consequently any two charge patterns joined by U must have equal gradients off the matching. Divergence fixes the gradient difference on an affected contact (i,j) to qⱼ−qᵢ for a swap. On disjoint pairs these are the only nontrivial possibilities for singles and vacancies with each pair's sum fixed. The required gradient is integral on every edge. Grounding at owner 0 makes every voltage drop from there integral too. For the grounded inverse A/d a necessary test is

    Σ (qⱼ−qᵢ)(Aᵢ₁−Aⱼ₁) ≡ 0   modulo d.

All 42,471 nonempty charge-changing matching choices on N and 82,531 on P, counted over the 81 assignments each, fail. [A separate check](test_check.py) tests circulation on a complete cycle basis. Equal-charge and neutral swaps cannot create a new charge pattern. Thus no first charged move exists, even with an arbitrary battery, arbitrary previous free steps or coherent mixtures of allowed transitions within a matching. No such restriction follows for a controller that also acts on other links or groups overlapping moves into one conserving operation.

## A moving comparison and the loophole

Move the same 81 assignments to (3,0,16), (1,18,28), (25,27,66), keeping the same companion and using the corresponding stationary gradients. These nine are initially connected. Use the same three instructions on both layouts. On the original layout they find vacancies. On this altered layout the two charging contacts are bridges with no moving component. Prepare a store at owner 16 at its upper level. Its levels in units of 1/18 are 4, 3, 0.

* Exchange a colour at 16 with vacancy 12 when the outward reading 16→12 is zero. It becomes −1. Lower the store from 4 to 3.
* Exchange a colour at 0 with vacancy 16 when the outward reading 0→16 is −1. It becomes −2. Lower the store from 3 to 0.
* Exchange a neutral upper at 3 with vacancy 0, costing zero.

Each specified transition includes its reverse on the image, with identity elsewhere. The controller and routing schedule are supplied, with no other changing energies. Every active branch preserves the **exact** sum of store and field energy for any transverse occupations. In each class 27 words pay zero, 27 pay 1/18 and 27 pay 4/18. On 9/81 N and 18/81 P the transported first triple is now (0,16,12), apart from the other two. For this prescribed input and output on stationary copies the gradient difference alone demands 4/18. The store meets it exactly. This is a threshold for that transfer on that layout.

On P words 24, 51 and 78 use ordinary exchanges of an upper with vacancies along 36–74–33–13 and 78–79–77–38. Both moves cost exactly zero and leave the electric readings unchanged. The three original triples now occupy (6,20,7), (10,11,13), (37,39,38), mutually disconnected on the nine. All three retain their own signed sums. The probe at 9 can still join two of them. A restriction on charged motion alone fails as a binding test. These controls establish no spontaneous motion or physical dissociation energy of the released candidates. OW13 remains Partial.

## Replay

The [receipt](receipt.json) pins the source, spectral calibration and manifest SHA-256 for release `20261203-electric-seams-v1`, Level 1 seed 2026120113. The archive supplies the enrollment. The trials are calculated follow-ups. Run from the repository root in the model environment. Add `--archive` to check the mounted release.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.free_barrier
python -B -m "$m.check"
python -B -m unittest "$m.test_check"
```
