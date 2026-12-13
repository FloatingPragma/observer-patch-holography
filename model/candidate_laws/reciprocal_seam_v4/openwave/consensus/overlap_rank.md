# Can two overlapping regions vary independently on the same preparation?

**Yes at first order on the tested colour records.** Both pair registers together admit all 152 independent small variations compatible with agreement at their shared holder. The original reference still fails the [round-trip normalization test](reciprocal_radar.md). A different supplied reference passes the necessary range test with exactly the same visiting rule and timing. Consequently matching the two slopes by selecting a reference cannot determine a physical spacetime action.

[Simulated readings](overlap_rank.json) · [Calculation](overlap_rank.py) · [Exact rank check](test_overlap_rank.py) · [Regional hypotheses G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L278) · [Stationarity implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40)

## What the three holders can compare

Keep the [Level 1 experiment](area_action.md#which-comparison-is-stationary) on 0–16–12 with a lower held at 3. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` supplies the wiring. Each holder counts its local records after release, including waits. A visits 16–12, then B visits 0–16. Use fresh copies for all settings.

The [81 local product comparisons per pair](area_action.md) reconstruct two Hermitian tables of pair probabilities and coherences. A normalized table has 80 real coordinates. The reductions on holder 16 must agree on eight independent quantities. Thus at most 152 joint changes are possible. The earlier rank argument addressed either pair separately.

Let P remove the alternating three-colour ray. For an arbitrary trace-free variation supported on P, the two reduced tables have as their dual tests the compressions

    P(I ⊗ X + Y ⊗ I)P,     X and Y arbitrary 9 by 9 matrices.

There are 162 matrix units in the two lists. The nine ways of placing a shared comparison at 16 cancel between them. The [integer calculation](test_overlap_rank.py) clears the denominators with 6P and finds rank 153 modulo 101. This is a lower bound over the rationals and matches the upper bound. Complexifying the Hermitian tests gives the same matrix span, so the Hermitian rank is 153 over the reals. Removing the common trace leaves 152. The reduction map is onto that tangent space. Strict positivity on P permits sufficiently small changes of either sign. This argument only concerns nearby compatible tables. It does not extend to arbitrary pairs of positive finite marginals.

**A direct proof of the same rank.** Suppose PTP = 0 with T = I ⊗ X + Y ⊗ I. Each basis word with a repeated label lies in P. Its image must be alternating. Yet every term in its image keeps the first or the last label. At least one of the six alternating words keeps neither, so the image is zero. In particular apply T to bbc. The Y term preserves c, so X on bc must preserve c. Applying T to abb similarly forces Y to preserve a on ab. Write X_c and Y_a for the remaining middle-label operators. Then (X_c+Y_b)|b⟩ = 0 on bbc, for all b,c. Hence every X_c is the same operator. The words abb now give Y_a equal to its negative for every a. This leaves exactly the nine shared directions.

## A reference test with a control

The [duration comparison](duration_source.md#why-three-readings-suffice) separates four sweep phases. The fully symmetric projector S has rank 10, the two mixed projectors L and H have rank 8 each, and the alternating projector has rank 1. Write p for the pair odd probability of a uniform branch. It equals 0, (1−1/√7)/2, (1+1/√7)/2 and 1 respectively on both pairs. In that order the sweep multipliers relative to the common hold are 1, (√7−3i)/4, (−√7−3i)/4 and −1. The gate strength g = π/4 uses the earlier contact calibration.

Consider only preparations made by drawing one of n equally probable settings on the uniform 27 words, then accepting a union of whole sweep phases on that setting. Pool accepted trials, including the relative success rates. Use the resulting full support for small coherent variations. The reference itself is stationary. An independent coherent preparation is required for a general variation. This is a comparison class for testing selection effects.

Let X,Y be the two odd projectors. **Both mixed branches are necessary** even to vary their difference. X−Y annihilates the symmetric and alternating triples. Within either mixed branch it compresses to zero. Indeed each mixed permutation doublet has one ray per phase. The two swaps have equal expectations there since a complete sweep preserves the ray, each visit preserves its own sign and [the sign sequence](timed_entropy.md#match-the-first-and-second-variations) has no period-two component. Swaps act identically on every copy of this doublet. Removing either mixed branch therefore forces equal odd probabilities on the whole remaining support. The tests also verify the compression directly.

The lowest possible p with both branches present is 8/(10n+16). Keep S on every draw, admit L and H together on just one draw and exclude the alternating ray. Adding any other nonsymmetric acceptance raises p since even (1−1/√7)/2 exceeds 4/13. The maximal nine-channel entropy derivative in this class is therefore

    s = ln[(1−p)/(2p)] = ln[(10n+8)/16].

The maximizing reference is (10n times the uniform symmetric preparation plus 16 times the uniform mixed preparation) divided by 10n+16. Its support is P for all n. The same formula follows by comparing the [weighted completions](area_action.md#a-separate-test-with-an-outside-holder) for a sharp even and odd pair with a random exterior colour. Their acceptance probabilities are (10n+8)/(18n) and 8/(9n). Conditioning on the draw, admitting parts of a phase or assigning nonuniform weights changes the comparison. No physical preference for these weights has been established.

## The necessary range and the measured contrast

Keep the [two ball assumptions](reciprocal_radar.md#a-sharp-conditional-test-of-the-regional-material-normalization). Assign the entire contact action change 2g per unit odd probability to a common nonnegative stress variation distributed on the segment. Identify the corrected half-return with the radius at unit speed. The two endpoint kernels then require a symmetric first moment and

    ⟨ξ⟩ = 1/2,    s = πg (1 + 2⟨ξ(1−ξ)⟩),    π²/4 ≤ s ≤ 3π²/8,

where ξ ranges from zero to one along the link. These are conditions on a proposed normalized source, independent of any gravitational coupling.

| Equally probable draws | Acceptance | p | s | Sender contrast on return |
|---:|---:|---:|---:|---:|
| 1 | 26/27 | 4/13 | .117783 | −.006410 |
| 18 | 196/486 | 2/49 | 2.463853 | −.073129 |
| 19 | 206/513 | 4/103 | 2.515678 | −.073625 |

**Nineteen is the first compatible draw count in this class.** At eighteen even the largest slope falls short by .003548. At nineteen the required mean of ξ(1−ξ) is .009783. Equal endpoint loads give zero and uniform stress along the segment gives 1/6. Both fail. A symmetric measure on the segment could meet the two moments. Its independent measurement is still missing. The selection was made after calculating the required range.

The simulation uses [the unchanged two-way protocol](reciprocal_radar.md#a-recorded-round-trip-on-the-same-preparation). Both senders recover p as 1/3 plus four times the marked minus silent match rate at count three. The earlier keys give no contrast. The responder spends one count on turnaround. Thus both corrected half-returns are one count. At absolute error 10⁻⁶ per returned probability, the adverse endpoints p ± 8·10⁻⁶ preserve both sides of the 18 versus 19 distinction at the stated contact calibration. This is a sensitivity test on calculated probabilities.

For each reference the code also applies the [two independent variations](volume_response.md) at ±1/412. The repeat rate at 16 and the reciprocal echoes track A. Endpoint pulse comparisons on separate copies recover both A and B. One pair changes while the other stays fixed. Arbitrary directions use the full comparison bank in the rank proof.

The measured range is in observer counts. Neither the proper radius nor the proposed segment stress follows from the timing experiment. The weighted completion response cancels the entropy slope for the selected register. Identifying a fixed-volume area, stress conservation, the proper clock and the tensor directions still requires separate premises. The choice of reference can change the normalization test even when the full joint linear response space stays fixed.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -m "$p.overlap_rank" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_overlap_rank"
~~~
