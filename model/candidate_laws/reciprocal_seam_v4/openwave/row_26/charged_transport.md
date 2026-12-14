# Can a local conserved reading survive the charge write?

**Yes for a vacancy among four identical colours. A single different colour breaks the extension.** On the same wiring, a comparison of at most three consecutive holders gives conserved totals **3.64751 and 2.88920** on the two vacancy launches. On the tagged sector any sum of readings on proper subintervals conserved on all inputs is constant. Keeping the contrast in such a conserved expectation requires sensitivity to joint coherence at both ends. This leaves open a reconstruction from correlations between separate local instruments.

[Replay](charged_transport.py) · [Receiver records](charged_transport.json) · [Interval checks](test_charged_transport.py) · [Earlier action and its failed transfer](source_transport.md#transfer-control-and-scope)

## 2a · What the five observers measure

Use the same Level 4 path 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are prepared simulations. Starting at the [registered colour setting](shared_relays.md), put a vacancy at 483 with the balancing colour at 482. The bridge 483→482 reads 5 instead of 6. Hold that exterior fixed. Number sites from zero and links by their left site. At vacancy position j the four oriented fields are

    E_k(j) = (2,3,4,−1)_k − 1{j≤k} + 1{3≤k}.

This follows from the signed charge difference on each cut. The base square sums at j=0,…,4 are 15,18,23,30,29. Pay every link at every visit. A visits links 0,2 then B visits 1,3. Count continuing records including waits. Keep the vacancy coherent with its matching field writes. Launch

    (−2|290⟩ + (1−i)|483⟩ ± 2|480⟩)/√10

with all other path sites colour 1. On fresh copies record vacancy position, or hits on the joint ray (|j⟩+w|k⟩)/√2 with w=1,−1,i,−i. Count all misses. Use neighbours followed by distance-two pairs, in path order. Outside this interval the two words and fields coincide. The rays need a supplied phase reference and coherent comparison including the intervening writes.

For the plus ray w=1 on 483–480 the initial hit rates are .1 and .5 on the minus and plus launches. Sharp position and field measurements alone agree. At count four observer 290 finds the vacancy with probabilities .417589 and .059314. An unread sharp record at launch would erase the initial difference.

## A local reader and current

Let A,B denote the two [registered turns](../../SPEC.md#the-local-comparison) on the five alternatives. Remove the same phase per count given by the minimum internal electric price 15/108, multiplying each turn by exp(i 15/108). The subtraction is a chosen, reproducible zero. Hold it fixed for every input. At an A origin set

    U = BA,        K = 2I − (1−i) U − (1+i) U†.
    z_j = conjugate[(B†v)_j] (Av)_j,
    k_j = 2 |v_j|² − 2 Re[(1−i) z_j].

Exchange A and B at the next stop. The means extend linearly to mixtures. Each turn acts only in one- and two-site blocks. Thus each k_j uses at most three consecutive holders. The coefficients use the fixed field calibration. No remote charge is queried at readout. Subtract the two real-ray hit rates and the two imaginary-ray hit rates to get twice the real and minus twice the imaginary part of ρ_jk. Together with the diagonal these readings give each local mean. The check reconstructs them at five successive stops.

The sum is the expectation of K. Under the A visit the probability term redistributes only within A pairs. At the next origin z′_j = conjugate(v_j)(BAv)_j. The sum of z′ on **each B block** is its previous sum, by moving that block's B to the bra. This gives an explicit signed current. Across an A link take twice the loss of left-site probability. Across a B link take −2 Re[(1−i)(z_left−z′_left)]. The latter uses at most four neighbouring holders. These transfers give every local change and zero total drift at every visit.

Individual k_j can be negative. The **total** is positive semidefinite. Each shifted generator has spectrum in [0,h] with h=π/2+15/108. At most one disjoint exchange can be odd in this sector. For Uv=exp(−iθ)v, the equality Av=exp(−iθ)B†v puts θ in [0,2h] modulo a turn, by comparing the two nonzero expectations in sectors of angle h<π. Hence 2(1−cos θ+sin θ)≥0 since 2h<3π/2. In the equal-charge control, remove the common 30/108 instead. The check recovers the [earlier five-visit observable](source_transport.md) on every single-marker input. The [bandwidth theorem](../rest_reference/reach.md#a-range-theorem-on-any-alternating-open-path) places all three- or four-holder conserved means in the span of I, Re U and Im U on this sector. The choice of phase function here is a continuation of that neutral score. It does not establish the charged action derivative.

A raw rate error ε contributes at most ε on a diagonal and √2 ε on each off-diagonal density entry. The five diagonal errors sum to at most 5ε. The entries of K have modulus below 5. With seven unordered pairs the total error per mean is below 125ε. Even at ε=.0001 the difference exceeds .73 with exact calibration.

## Why one colour tag matters

Change one remaining colour 1 to colour 3. All charges and the field formula stay the same. The 20 words now distinguish both the vacancy and tag positions. Demand conservation for every input in this sector at each complete sweep, at one fixed origin. The two ends may even share all diagonal information. Any sum of operators supported on proper intervals must have zero entries between words that differ at **both endpoint stocks**. Access to the electric flags cannot remove their orthogonality. A coherent interrogation spanning both ends, including one spread over several visits, falls outside this class.

Use the nineteen ordered word pairs in the receipt, each changing both ends. Evaluate those entries of U, U³,…,U³⁷ as a 19 by 19 matrix M with powers as rows. The [independent rotation test](test_charged_transport.py) encloses |det M| above 2 × 10⁻¹⁰. It uses 40-place directed intervals, the cut fields above, the two-by-two sine and cosine turns including idle prices, and [interval elimination](../transfer/price_test.py). Floating point chooses pivots and candidate entries only. Identity vanishes on all these entries. Thus the twenty matrices including identity are independent. A unitary in dimension twenty then has simple spectrum, and every commuting observable expands in this basis. Vanishing on the nineteen pairs leaves just the constant.

**Test a purported transfer on the same signal.** For each vacancy position put the tag uniformly and coherently on the other four sites, amplitude 1/2 apiece. This isometry intertwines both visits. Swapping occupied colours fixes the uniform tag, and a vacancy hop maps its four placements bijectively. The original conserved contrast survives in the encoded subspace. A detector required to conserve on the full tagged sector and retain this contrast cannot be local. In particular a detector invariant under common colour rotations must give the same compression on the uniform one-tag copy as on the all-identical copy, by commuting with collective colour lowering.

For any conserved mean subtract the encoded plus expectation from the encoded minus expectation. For each power above put this difference in a column d. Identity contributes zero. The interval solve M c = d gives Σ|c| < 29.22. Thus a contrast above .758 requires at least one forbidden entry of magnitude above .0259. On that pair of complete words the two opposite real or imaginary superpositions then differ in mean by more than .0366. These are selectable coherent comparisons. The estimate assumes exact conservation.

## Scope

This is a conserved correlation with local continuity on one moving charge sector. It uses the swept phase and a chosen zero. It supplies no additive work or calibrated stress tensor. The differing-colour result limits this route to G3 and transfer to labelled particles. It leaves open larger detectors, approximate conservation, other inventories and independent breakup measurements. The five-holder theorem gives no obstruction for every composite or every realization of gravity.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.charged_transport"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_transport"
~~~
