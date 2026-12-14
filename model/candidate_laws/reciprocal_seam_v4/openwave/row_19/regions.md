# Can pooling six observer records imitate a spatial source?

**Yes. A common launch creates a positive entropy response in the joint record of four receivers while every one-contact and two-contact experiment stays unchanged.** Keeping the launch as a setting removes the first-order effect. A test that needs no calibrated radius excludes the pooled reading as the modular profile of a single compact stress under the assumptions below.

[Raw predictions](regions.json) · [Simulation](regions.py) · [Independent checks](test_regions.py) · [Peak inequality in Lean](../row_26/Readings.lean) · [Work of a stock record](shared.md)

## A control for a regional source experiment

Use the six separately simulated pairs of the [screening comparison](../row_26/screening.md), from release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to 919→917, 948→936, 1048→1051, 913→1042, 918→1049, 927→926. Use this order. Each receiver reports the presence or absence of colour after two matched continuing counts. These are experiments on isolated contacts with the exterior fixed. Joining the answers is a controlled analysis choice. It supplies no simultaneous six-pair release or physical radius.

For one row of six trials draw low or high once with equal chances. At count one an optional record of stock leaves a distinguishable mark outside the terminal register. Count both results in their actual proportions. Each pair has a one-quarter chance of taking that record. Let h be 1/3 for no mark and −1 for a mark. At the reference the six choices are independent. For order j = 2, 3 or 4, multiply the probability of each choice vector by

    1 + t h₁ … hⱼ,    −1 ≤ t ≤ 1.

These are normalized, nonnegative laws because each h is centred and bounded by one. The distribution of every subset missing any of the j contacts is unchanged, even with the settings retained. The mean of each individual electric, odd and duration reading is fixed. A controller arranging correlated choices could itself carry stress. Its work and correlations are outside the reading.

## Predict the joint answer from a single contact

Write xᵢ = +1 for colour present and −1 for absent. For a low launch, the [measured rates](shared.json) are p = .999965253829 without a mark and q = .499999999972 with it. High gives the complements. Define

    v = (3p+q)/2 − 1,        u = (p−q)/2.

Given the launch sign σ = ±1, the individual mean is σv. The signed derivative multiplies the first j factors by replacing 1+σv xᵢ with σu xᵢ. Explicitly for a prefix of length n ≥ j,

    P₀(x) = 2^(−n−1) Σσ ∏ᵢ (1+σv xᵢ),
    P′ⱼ(x) = 2^(−n−1) Σσ ∏ᵢ≤ⱼ (σu xᵢ) ∏ᵢ>ⱼ (1+σv xᵢ).

For n < j the derivative vanishes. The terminal register includes every one of the 2ⁿ words, including no colour anywhere. With b = atanh v, the score −log P₀ is a constant minus log cosh(b Σᵢ xᵢ). A single unreported launch sign accounts for the interaction terms in this score. For order three the derivative of the four-sign product x₁x₂x₃x₄ is u³v ≈ .01171549. All products on the first three alone have zero derivative after averaging σ. The fourth receiver reveals a correlation despite receiving no intervention.

The first derivative of the entropy of the register is the expectation of the fixed score against P′. Because the probabilities are affine in t, half the difference of mean scores at ±1 measures it exactly. The following calculated derivatives are in nats per unit t.

| Pooled receivers | Order two | Order three | Order four |
|---:|---:|---:|---:|
| 3 | −.02835581 | 0 | 0 |
| 4 | −.01667208 | +.00277120 | +.00092373 |
| 5 | −.01064720 | +.00247084 | +.00041181 |
| 6 | −.00652113 | +.00173603 | −.00003787 |

Conditioning on σ instead makes the reference score a sum of single-contact scores. All these slopes then vanish. With a separate fair launch at each pair every word is uniform even conditional on all mark choices. A histogram of the count k of positive answers can implement the pooled score by weighting each count with −log[P₀(k)/binomial(n,k)]. Taking the entropy of the count itself omits the multiplicity.

## Two ways to test the compact source claim

Assume that the selected regions are concentric proper balls of the same observer. Each encloses the full variation and uses the same preparation, perturbation, reference and calibration. The [first-order compact kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2553-L2569) requires S(R) = aR + b/R, allowing both coefficients to be signed.

* **One variation and three increasing radii.** If the third, fourth and fifth readings enclose the order-three variation, the fourth cannot exceed zero and both other readings. Indeed R S is affine in R². Interpolation gives the middle S as a positive combination of the endpoint values with weights summing to less than one. The observed peak exceeds its neighbours by more than .000300 nats. A uniform error below .000150 per slope cannot erase it.
* **Three variations and three unknown radii.** Use just the last three rows. Every changed mark is within the first four. Each column must be a combination of the same radius and inverse-radius vectors. Even common row gains preserve rank at most two. The deposited three by three matrix M has full rank. With the [integer matrix D](regions.json) the maximum row sum satisfies ‖I−DM‖∞ + 3 × .000035 ‖D‖∞ < 1. Multiplication by D therefore remains invertible for entry errors through .000035. This also excludes arbitrary two common radial weights.

The [interval checks](test_regions.py) propagate ±10⁻⁶ on each common p,q with exact complementary arms. Each slope changes by less than .000020. This bound assumes the registered setting probabilities, identical calibrations and independent runs conditional on labels. Extra readout and preparation errors must fit within the remaining margin.

These tests reject a proposed identification of this pooled table. They do not reject a physical region with correlated matter, independently measured support work or another justified register. In particular an observer must distinguish the gravity of an overlap from the effect of withholding a common setting before inferring an active mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
python -B -W error -m "$p.regions"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_regions"
~~~
