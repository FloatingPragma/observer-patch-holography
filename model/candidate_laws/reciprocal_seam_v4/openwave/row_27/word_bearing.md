# A clock comparison that survives changing the colour axis

**The spatial test transfers conditionally to three preparations. A single colour phase cannot supply its missing clock reading.** At a fixed wait, changing which colour is repeated in a preparation reverses the signed phase signal. Every measured spatial entropy slope stays the same.

[Replay and checks](word_bearing.py) · [Stationary reference](../row_26/contact_clock.py) · [Three directional settings](../row_26/contact_tensor.json) · [Survey](clock_survey.md)

## 2a · A control on the actual guide

Use the [Level 4 release](../row_26/shared_relays.md) on 291–290–481–483–480, with the same fixed exterior and both contacts live at each count. Mix a fraction t of each trial into the correlated reference without retaining the label. The three trials are a uniform odd pair at a random one of the ten possible pairs with the rest independently uniform, and the [X and Y preparations](../row_26/score_clock.md). All are stationary over a sweep. Use fresh copies for each trial. No colour record precedes the phase test.

Repeat the [three-visit loop](wait_loops.md). At launch 290 sends a signed π/6 phase. At count two 291 scans by jπ/6 just after waiting. At three 290 tests the same transported ray. Let Rⱼ be the negative minus positive launch hit rate. Resolve the constant, cosine and sine terms independently,

    C = [R₀ − (R₊+R₋)/2] / [1−cos(π/6)],     S = R₋−R₊.

In this convention the contrast is constant plus C cos φ − S sin φ. The reference gives C=1/360, S=0. Keep the apparatus fixed and cyclically permute the three prepared colours together at all five holders. At t=1 the results are

| Launch | S, repeated colour aligned with the pulse | S, either other placement | C, twelve placements pooled | S, pooled |
|---|---:|---:|---:|---:|
| X | −1/20 | +1/40 | −1/60 | 0 |
| Y | +1/20 | −1/40 | −1/15 | 0 |

The pool averages the three placements in each of the four supplied bases. The measurements use a common colour frame. At t=.01 even the smaller absolute S is .00025. Four hit errors of .000010001 preserve its sign. A common colour rotation commutes with every swap, including every transported odd test, so none of these changes affect the [first entropy variations](../row_26/contact_tensor.py) averaged over settings. This breaks an interpretation of the uncalibrated quadrature as a common geometric phase. Pooling removes this bias on both trials. Even then X and the odd trial have identical C and S for every t and different regional responses. An independent phase standard and proper-frequency calibration would still be needed.

## 2b · One sufficient sign on the same preparations

Use the [directional tickets](../row_26/stress_balance.md) at rest and the two signed settings. For radius index i=1,2,3 multiply each conditional entropy slope by 2400i/ln 2. Denote the rest value by Eᵢ. Denote 16/9 times the excess of the signed average over rest, less Eᵢ, by Pᵢ. These are guide comparisons. The code checks rest against the eight odd readings and all slopes against the negative [receiver entropy slopes](../row_26/word_survey.md).

| Launch | E₁, E₂, E₃ | P₁, P₂, P₃ | Lower contribution A |
|---|---|---|---:|
| Odd pair | 1.2, 12, 38 | .4, 4, 14 | .4825058 |
| X | 2.4, 31.2, 111.2 | 1.6, 16, 56 | .7760400 |
| Y | 3.6, 28.8, 78.8 | .4, 4, 14 | 1.6364892 |

Test the following **additional** correspondences. Identify the three instruments with concentric proper balls of fixed volumes about 481 at flat reference radii iL. Require ηδArea = −δH at each radius with one η>0. The receiver responses have the required sign and magnitude. Their identification with geometric area and the volume match remain open. Assume a differentiable static spherical response, an independently calibrated radial ruler and proper clocks. For light hold 290 and 291 at fixed area radii L and 2L, respectively, even if the entropy boundaries move. Use the direct outward branch at launch sine 1/2 and a surveyed outer ring. These placements and the light law have yet to be established on the guide.

Let x=r/L, h=δ(dℓ/dr), n=δlog[N(x)/N(1)] for lapse N. Slopes here are per unit t, **without** division by a source amplitude. The fixed-volume relation gives

    ∫₀ⁱ x² h dx = κ Eᵢ,     κ = ln 2 / (2400 × 8πηL²).

Indeed the variation of the boundary area at fixed volume is −8πL² times this integral divided by i. Assume m=xh nondecreasing from zero to 2. Then m(1) ≥ 2κE₁ and the x-weighted mean of m from 1 to 2 is 2κ(E₂−E₁)/3. Set w(x)=1/√(x²−1/4). On [1,2] the [bearing formula](clock_null.md) gives

    δB ≥ κ A + Z,
    A = [w(1)−w(2)] E₁ − (E₂−E₁)/3 ∫ w³/(4x²) dx,
    Z = ½ ∫ [−w′] [n+h−h(1)] dx + n(2)/√15.

To see this, the sweep integrand is xw³(h+n)/2 − w³m/(8x²). The positive part proportional to h(1) uses the lower bound for m(1). In the subtracted integral w³/x³ decreases, so replacing m by its x-weighted mean gives an upper bound. The last term in Z comes from the local arrival angle. The calculation needs no assumption on Pᵢ. If each odd reading in both preparations costs .000010001, the uncertainty on A is below .0005 with the ticket calibration fixed.

Thus **Z ≥ 0 suffices for positive bend on all three directions**, without knowing the size of ηL². Test that sign from the [paired radial survey](clock_survey.md) plus a proper interval comparison at 2. The survey error bound applies with regularity and resolution established in these units, adding the terminal error divided by √15. No such survey or independent intermediate stations occur in this release. The result predicts a slope under the stated premises. It gives neither a measured bend nor a finite shift without a remainder bound.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27.word_bearing
.venv/bin/python -B -m "$m"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
~~~
