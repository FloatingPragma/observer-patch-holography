# Can one material action match the entropy slopes at all three holders?

**A third register tests what the two neighbouring comparisons miss.** At the [19-draw reference](overlap_rank.md) both adjacent registers stay unchanged along an entire family of preparations. The entropy of the central three-holder register has slope **−1.112893 nats** along it. Holder 16 distinguishes the two signs of the change using one question asked twice.

Even changing that reference cannot reconcile all three slopes with a reflection-symmetric stress response on each link under the radius and clock hypotheses below. The result tests one proposed identification of the source in [G2 and G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253).

[Calculation](volume_test.py) · [Frequencies](volume_test.json) · [Checks](test_volume_test.py) · [Material action](../../research/observer_clock/ACTION.md)

## Two frequencies and an independent prediction

Use the simulated Level 1 follow-up on 0–16–12. Each holds one colour, with a balancing lower at 3 and fixed exterior. A visits 16–12, then B visits 0–16. Each holder counts continuing records, including waits, from the agreed launch. Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3 supplies the wiring. Preparation and the terminal colour apparatus are supplied. The frequencies are calculated on the [registered contacts](../../SPEC.md#the-local-comparison).

Use positive weights w = (S,L,H) summing to one on the [three admitted sweep branches](duration_source.md), uniform within ranks (10,8,8). Discard the preparation draw. Their respective odd probabilities are

    q = (0,a,b),    a = (1−1/√7)/2,    b = 1−a.

Both neighbouring pairs have odd weight p = aL+bH at every undisturbed count, including between the visits. A visit preserves its own sign, and the following visit preserves the other sign up to a stationary sweep boundary. Common colour symmetry fixes each complete nine-channel pair table from p.

Holder 16 measures the [one-visit colour repeat r and two-visit binary agreement h](local_duration.md) on separate copies, leaving both alternatives in the negative answer coherent. Put m = L+H. The sum of the three pair odd operators has eigenvalues 0 on the symmetric branch and 3/2 on both mixed branches, by the permutation identity for the three swaps. Hence the outer odd probability z = 3m/2−2p. Substitution into the agreement identity 24h = 16−6p+7z gives

    p = 3−4r,    m = 2(24h−16+20p)/21,
    H = √7(p−am),    L = m−H,    S = 1−m.

Independently, at launch 0 and 12 compare colours in a common random basis. Their match rate must be (1−z)/2. No matched outcome entered the reconstruction.

Fix w₀ = (190,8,8)/206 and use w(t) = w₀+t(b−a,−b,a). These inputs preserve p = 4/103 exactly. They also preserve the action response on each visit, including its common electric part 5/108.

| t | Repeat at 16 | Agreement at 16 | Match of 0 and 12 |
|---:|---:|---:|---:|
| −.05 | .740291 | .676553 | .466409 |
| 0 | .740291 | .668285 | .480583 |
| +.05 | .740291 | .660017 | .494756 |

## Fixed volume on an explicit path

Assign each end its [nine neighbouring pair outcomes](area_action.md), and the central observer a complete joint readout in an orthonormal basis refining the three sweep branches. The excluded alternating outcome has probability zero throughout. The centre's 26 admitted probabilities are S/10, L/8 and H/8 repeated by rank. This is a specified joint register inferred under the preparation hypotheses. Its entropy differs from the entropy of the two binary answers. A regional implementation needs the corresponding joint comparison or an equivalent reconstruction.

In nats, the centre slopes for transferring probability from S to L or H are cᵢ = ln[(S/10)/(wᵢ/8)]. At w₀ both equal ln 19. Thus the centre slope along t is −ln(19)/√7. At absolute frequency error 10⁻⁵ on r and h including apparatus, the errors on S and each mixed weight are below .00010 and .00029 respectively. The two log slopes at the reference, hence also their combination along t, each have error below .0077 with the stated branch calibration. This is a target resolution.

If the centre's volume and area use only undisturbed neighbouring pair marginals at any ages, both are constant on this two-sided path. Such a reader fails [stationarity at a saturated reference](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) for that register. If just volume is fixed, the required calibrated area slope is +ln(19)/√7. Histories like h, or the outer comparison, escape the restriction.

## Changing the reference cannot rescue a symmetric link assignment

Consider this separate test of the [ball modular kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1128).

* Assume the three centres are collinear in one rest frame. The two equal segments have length ℓ, also the radius of each ball. Assign the registers above including the rim sites. Identify ℓ with one count duration τ at unit speed, extending the [corrected return](reciprocal_radar.md) to both links.
* Use the mean [duration response](lapse.md) as the entire varying integrated energy. One active visit gives 2g p in relative phase units with g = π/4. Each link is visited once per **two** counts, hence contributes g δp/τ. This averages the two visits, in contrast to weighing one active visit in isolation. Allow both independent weight transfers with the same reference, regions and clock.
* Assign each link's response to a fixed nonnegative normalized measure on its segment, symmetric under exchanging its ends. Assume the kernel applies to that distribution. The two measures may differ. There is no additional varying work, stress or redistribution.

For fractional distance x from the end, symmetry gives a common mean μ of 1−x² and 1−(1−x)² on that segment, between 1/2 and 3/4. Thus the two end coefficients per unit p are πg μ₁ and πg μ₂. The centre coefficient β is their sum, at least π²/4. The entropy slope of each end per unit p is s = ln[(1−p)/(2p)].

**At least one end slope per unit p or centre slope per unit weight transfer misses by more than .03 nats.** Suppose all errors were at most δ = .03. Then |s−β/2| ≤ δ and cᵢ = βqᵢ+eᵢ with |eᵢ| ≤ δ. Consequently the weights must be proportional to

    (10, 8 exp(−βa−e_L), 8 exp(−βb−e_H)).

Write Z for their unnormalized sum. Since s ≥ β/2−δ, we require 2pZ exp(β/2−δ) ≤ (1−p)Z. But the arithmetic-geometric mean inequality, a+b = 1 and ab = 3/14 give

    2pZ exp(β/2−δ) ≥ 32√(ab) exp(−2δ) > 13.94,
    (1−p)Z ≤ 10+8 exp(δ−aπ²/4) < 13.83.

The [test](test_volume_test.py) also verifies the strict separation using weaker rational bounds. The result allows every positive branch mixture on this support. It concerns the stated slope coordinates, with exact contact calibration.

**Control.** Drop reflection symmetry. Choose weights proportional to rank times exp(−3q). Equal loads at fractions .115395 and .959745 from each outer end give end slope 1.314599 and combined centre coefficient 3. The receipt solves these two moments and verifies the slopes. These positions were selected to match, with no independent stress survey. This control shows why a directional response, a different clock or another regional register needs its own test.

The experiments constrain the material term and fixed-volume comparison for one proposed reconstruction. They establish neither the geometry, independently conserved Hilbert stress, area calibration nor the [ten regional estimates](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159) required for an Einstein action.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.volume_test"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_volume_test"
~~~
