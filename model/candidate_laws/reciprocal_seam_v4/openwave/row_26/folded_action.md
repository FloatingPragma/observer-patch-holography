# Six calibration launches determine one conserved action derivative

**The seven relative weights are forced.** They reproduce the total inferred independently from nine tag experiments, including a moving launch. A seventh calibration shows why identifying the result with an adjustable clock fails. No other nearby choice of seven angles commutes with this sweep.

[Colour repeats](folded_action.json) · [Calculation](folded_action.py) · [Exact checks](test_folded_action.py) · [Local balance](stress_balance.md) · [Positive action bound](return_cost.md)

## 2a · What to compare

Use the same prepared Level 4 guide 291–290–481–483–480. The receipt pins the chart and manifest. Count waits. After removing the common electric phase the sweep F is A on links 1,3 followed by B on 2,4. A link with odd projector P has turn exp(−iπP/2). Order the disjoint contacts within each visit as shown below. The three idle slots are identities in the registered sweep.

| Slot in order | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Link from left | 4 | 3 | 2 | 1 | 2 | 3 | 4 |
| Turn | idle | A | idle | A | B | idle | B |
| Inferred weight w | 2 | 1 | 2 | 3 | 1 | 2 | 2 |

Stop a fresh copy at release or two records later. Run the prefix before the chosen slot as a terminal analyser. At that slot read the left participant's [four-basis colour repeat](live_source.md) across an analyser turn. Retain all trials. This gives the odd probability 3−4 Pr(repeat). Isolated turns in a prefix are supplied analysis operations. A slot is not an extra tick.

Number holders from zero and write j for a single colour 2 at j among four of colour 1. Supply the four launches 0, 1, 2, 3 and normalized sums 0+1 and 0+2. Use 0+3 as the held launch. In each row record the seven odd rates after a sweep less those at release. Call the resulting matrix G.

Let Oⱼ be the slot projector pulled back through its prefix. For an infinitesimal change of the seven angles with rates v, the negative phase derivative iF†∂F is exactly Σ vⱼ Oⱼ by the product rule. It is conserved only if Gv=0. The first six rows and columns of 64G have determinant −46137344. Thus one overall scale remains. Set the last weight to two for comparison. The first six equations give precisely the table, including the third idle slot. Removing one unit of the last weight changes the delayed score by −3/8 on the 481 launch.

**Two independent checks.** On all 243 colour columns the resulting operator equals the sum Q of the [local balance readings](stress_balance.md) and commutes with F. The numerical receipt recovers 0, 13/3, 17/3, 5, 13/2 and 2 on the [six trials](outer_mass.md) without using any entropy or spatial weights. The comparison to the nine tag settings tests an identity on known data. It is not a blind prediction of new data.

The rank conclusion uses exact dyadic probabilities. For an error ε per repeat, G changes by at most 8ε per entry. The inverse of its first block has maximum absolute row sum below 26. Thus 26·48ε < 1 suffices to preserve that minor. Exact conservation uses the source formula.

## Can the same slots supply a variable commuting clock?

Allow arbitrary extra angles αⱼ on the seven slots, holding their order and generators fixed. This is a mathematical variation. The registered law uses α=0. Let F(α) be the varied sweep and M=F†F(α). In M the factors exp(−iαⱼOⱼ) appear with the last slot on the left. If F(α) commutes with F, so does Y=i(M−M†)/2. The common-colour word is fixed, so allowing a scalar commutation phase gives the same test.

Define D(X) as the seven launch means of F†XF−X. Expansion gives

    D(Y) = Gα + D(H(α))/2 + O(‖α‖³),
    H(α) = i Σ_{k<j} αₖαⱼ [Oₖ,Oⱼ].

The exact test gives lG=0 and l D(H(w)) = 11/2 with l = (−9,−6,−4,−7,6,16,22). No second angle derivative can remove this difference. Cancel the first six second derivatives with angles α = t w + t²(−2,−3,−2,−4,−2,−2,0)/2. The seventh still has second derivative 1/4.

In fact, suppose a sequence of distinct commuting settings approached zero. Normalize each α to length one and take a converging subsequence. The first-order condition puts its limit in the kernel of G, hence at ±w/‖w‖. Applying l and dividing by ‖α‖² now gives the impossible equality 0=11/(4‖w‖²). The [two-position comparison](folded_positions.md) gives a direct observable version.

This rules out only the indicated ordered product near the registered angles. An effective action can have a conserved first derivative without supplying a family of interchangeable time steps. Further operations, a different order or a time-dependent generator require separate tests. The conversion of Q to gravitational energy remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.folded_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_folded_action"
~~~
