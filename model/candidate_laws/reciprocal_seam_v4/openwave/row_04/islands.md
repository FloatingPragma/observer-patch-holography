# What can one holder remember about a freely moving signal?

On every complete Level 8 enrolled tree with one single and at least one vacancy, **any one member can distinguish where the signal started, even after an arbitrarily long wait**. The member counts how often it is occupied on fresh copies stopped at several neighbouring ages. All attempts enter this comparison. The member needs neither a private colour question nor a coherent comparison of whole guides.

The starting reports come from the [settled sphere](islands.json). The later probabilities are predictions of the [registered v4 release](../../SPEC.md#the-local-comparison). The experiment supplies a release, copies, continuing local counts including waits, alignment and the repeated calendar. It does not extend a sealed journal or show that primary settlement starts this motion spontaneously.

## Three tests that one occupied seat alone cannot pass

For example, 517305 and 517310 compare first, then 517310 and 517298. The neutral signal starts at 517298. Each counts continuing records since release. One complete pass over all enrolled links takes two matched counts here and one on a pair such as 37966 and 37967 or the charged 1094 and 1095. Keep the calendar phase fixed. On separate trials compare the following occupancy probabilities.

| Tested difference | One fixed holder, all 68 | Whole distribution, 55 charged | Whole distribution, 13 neutral |
| --- | ---: | ---: | ---: |
| Any two sharp starting seats | .148 | .310 | .425 |
| One sweep older, same start | .113 | .237 | .301 |
| Unread position record after the first sweep, same start and age | .074 | .155 | .212 |

Each number is a **strict lower bound on the largest gap in every 16 consecutive matched terminal counts**, after the intervention where applicable. Eight complete-sweep stops suffice. The distinguishing stop may depend on the alternatives and receiver. The last two columns use total variation (TV). These are ensemble tests. No claim of a certain answer in one trial, a common distinguishing stop, continuous localization, or a private clock inside the signal follows.

For the first two tests make no intervening measurement. For the third compare untouched release with an extra unread sharp position copy, preserving the signal's other labels. At count 1024 the occupancy probabilities for the three settings at 517298 are .758310290 untouched, .438080761 with the mark, .563605544 one sweep older. Which path was recorded makes a detectable difference even though all trials still carry exactly one single.

The bounds allow absolute error up to 0.00001 per early **and** terminal probability, conditional on the same repeated finite unitary and calibrated sharp measurements. No sampling precision is presumed. A time-dependent error in the law or unobserved extra memory lies outside this calibration.

## Which settings were chosen?

The [census and simulator](islands.py) use release `20261203-electric-seams-v1`, Level 8, seed 2026120113, shot 0, manifest SHA-256 `9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce`. The receipt lists file hashes, neighbourhoods, reciprocal votes, priorities, occupancy and electric reports. Checking all 1,310,720 participants gives 2,844 connected components, including 468 nontrivial trees. Take **all** such trees with total final load one. No participating link is cut and no interior flux is retuned.

| Holders | Lower (−3) | Neutral (0) | Colour (+1) |
| --- | ---: | ---: | ---: |
| 2 | 14 | 12 | 35 |
| 3 | 3 | 1 | 3 |

All 68 had quiet primary service and zero enrolled flux. For alternative sharp launches on each same component keep the archived exterior fixed. Moving charge to another start requires its compensating writes along the unique intervening path. These are supplied calibration preparations. The release counts every link's electric term at every visit. Positive labels yield equal amplitudes for all three colour choices.

The tree and single restrictions select the domain of this study with the [row criterion](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4) already known. The archive independently fixes the actual contacts, priorities, fluxes and originating seats. The [rate and release](../../SPEC.md#which-clock-and-which-order) are registered choices. No favourable rate or placement is needed for the qualitative origin theorem below. The numerical margins and window are exploratory. This checks persistence and motion on a specified domain. There is no second load, breakup channel, binding claim or extension to open contacts, cycles or all primary births.

## Motion and memory on any registered one-single tree

Fix the exterior and the single's label on a finite connected tree of n ≥ 2 holders. The position fixes all interior electric readings by leaf elimination. A sweep visits each link once. For a sharp occupied seat i, a path that leaves and returns during one sweep would use a link twice. Thus the exact probability of staying at i after a sweep is the product over incident links of their stay probabilities. This works at any calendar offset. The [two-seat formula](../../SPEC.md#the-local-comparison) gives transfer

    p = (g sin(w)/w)²,    w² = g² + ((F'² − F²)/216)²,    g = π/4.

Here F and F' are integer readings before and after exchanging the single with a vacancy. Hence 0 < p ≤ 1/2. A zero would make a rational number equal to (k² − 1/16)π² for integer k ≥ 1. For the upper bound use decreasing sin(w)/w up to π and its absolute bound 1/w thereafter. Every occupied seat therefore gives at least two distinct possible positions a sweep later. On the 68 components the squared field difference on a possible hop has magnitude q², including after displacement. The probability of changing holder exceeds .4996.

This last assertion also applies after **each** sharp location record in a separately monitored history. At k sweeps of such records the probability of never changing seats is below .5004ᵏ. For the 38 positive cases a supplied private colour answer survives even in these histories. Every local amplitude is identical for the three labels, so the operation on position and colour factors as the position operation times identity. Location measurements with no colour information preserve this factor. The occupied receiver can answer either of two calibrated colour questions, including one on a superposition. No such question was asked of the archive. The unmonitored origin theorem has a different protocol.

For that theorem let U be a repeated sweep and D the difference between two preparations. At the original holder i the occupancy gap with sign after t sweeps is

    f(t) = tr(Pᵢ Uᵗ D U⁻ᵗ) = Σ cⱼ zⱼᵗ,

where Pᵢ is the sharp occupancy projector and the r distinct unit phases zⱼ are sweep eigenvalue ratios, r ≤ n(n−1)+1. Different origins give f(0) = 1 for the first origin. Comparing one sweep older gives f(0) = 1 − pᵢᵢ > 0, with pᵢⱼ the one-sweep transition probability. For the mark comparison start the formula just after one sweep. Its mathematical value at t = −1 is 1 − Σⱼ pᵢⱼ² > 0 by reversing the untouched and marked alternatives. The observer need never implement the inverse.

The Vandermonde matrix V of powers 0 through r−1 is invertible. A shift of the window changes only the phases of the coefficients. Hence every r successive sweeps have maximum absolute gap at least σ_min(V)|f(t₀)|/r for the nonzero reference value at t₀. This is uniform over elapsed time on the specified guide. Origin retention needs only finite repeated unitarity. The age and mark tests use the actual split. Freezing the gate loses the age test. A whole swap on the neutral pair loses the mark test. Marking that pair after its registered first half exchange leaves both origins with identical future probabilities. An arbitrarily slow positive transfer can miss the quoted 16-count margins.

## Certifying the numerical bounds from occupancies

[Integer replay](island_proof.py) takes early sharp transition tables at sweep lags 0 to 8. On Hermitian operators with the trace inner product let T X = U†XU. The eight-sweep report map R has rows TᵃPᵢ, a = 0,…,7. Its Gram G = RRᵀ has entries directly measured by launching at i and reading j after b−a sweeps for b ≥ a, with the opposite triangle given by symmetry. Extend to a,b ≤ 8 where needed. A late window reads R T⁻ᵏD. Up to a sign and an overall sweep shift the three differences are

    Pᵢ − Pⱼ,     Pᵢ − TPᵢ,     Pᵢ − Σⱼ pᵢⱼ TPⱼ.

Let C subtract the temporal mean at each holder. CR kills the space fixed by T, of dimension at least n. Thus its rank is at most n(n−1). On the deposited tables the signed elimination in `centered_guarantees` counts exactly n(n−1) eigenvalues of CGC above .916. Restricting to the eight rows and columns of **any single holder** gives the same count above .1051. The integer calculation uses 8C on both sides. Entry error ε = 10⁻⁵ before centring gives operator error at most 8nε, or 8ε for one holder. So both ranks saturate, and the true positive eigenvalues exceed .915 and .105 respectively.

Consequently, for every delay the squared norm of the reports is at least that eigenvalue floor times the squared norm of D perpendicular to the fixed space. The latter is bounded below by

    L = ‖D‖² − ‖Σₐ₌₀⁷ Tᵃ D / 8‖²,

since averaging retains the fixed part exactly. Both squares use the extended Gram. Each coefficient vector has absolute sum at most 2 with error at most 3ε in that sum norm. For each square the error is bounded by 2ε(2+3ε)² + 3ε(4+3ε), so subtracting 41ε from L covers both. The three lower bounds are 1.685, .985 and .421. Divide the resulting squared report bounds by 8 for one bit or 16 for TV, since a zero-sum vector has squared norm at most twice TV². Take square roots and allow 2ε for the last pair of reports. Here n ≤ 3 so TV equals the largest absolute bin difference.

**Random starting seats also work.** For two distinct probability mixtures of sharp starts, let d be the vector of their weight differences. Substituting D = Σ dᵢ Pᵢ makes L a quadratic form. On the basis eᵢ − e_last, the replay checks L > .807‖d‖² on the nominal tables. The first square is exactly ‖d‖² and the averaged square has error at most nε‖d‖². Thus the true maximum gap exceeds .100‖d‖ for one fixed holder and .214‖d‖ for TV before the terminal 2ε allowance. This covers arbitrary classical mixtures in the same exterior sector. Coherent inputs differing by an operator fixed by T have no such guarantee from the centred data.

### Sharper neutral estimate and withheld delays

On neutral paths the nominal G has rank n²−1 and positive eigenvalues above 1.454. The centred Gram has rank n(n−1) with positive eigenvalues above 1.45. Exact elimination checks both G and G²−λG for equal rank and positivity at each claimed floor λ. Perturbation by at most δ = 24ε leaves at most one weak unit direction K of RᵀR with eigenvalue ≤ δ. Take its smallest eigenvector. Since ‖CRK‖ ≤ ‖RK‖, the component of K perpendicular to the fixed space has norm at most √(δ/(1.45−δ)) < .013. Thus ‖TᵏK − K‖ < .026 uniformly, even if the observed rank rises.

Each D combines rows of R with coefficient norm ≤ √2. So |⟨K,D⟩| ≤ √(2δ). The three squared norms of D are bounded below by 2, 1−2ε and .5−2ε−3ε² using the first sweep. After any shift the fractional projection on K is bounded by √(2δ)/‖D‖ + .026, below .042, .048 and .057 respectively. The remaining squared norm receives at least 1.454−δ in the report sum. This gives the last column.

For **exact** early neutral data only, adding sweep 8 preserves the rank, so the measured span is invariant. Solve for T on that basis and project each within-sweep detector at sweep 7 onto it using nonnegative lags. This predicts counts 1024–1039 for all three alternatives to within one billionth of the [simulator receipt](islands.json). Neutral initial rows have denominator 2 to the count, other probabilities use billionths. Charged tables are input-major and their keys give size, archived start and charge. The [independent tests](test_islands.py) compare charged probabilities at eight late sweep stops with direct local rotations, and include a perturbed neutral gate whose Gram rank changes. A finite calibration error gives the gap guarantees above, without an exact late-phase prediction.

## Replay from the repository root

```sh
python3 -I -B model/candidate_laws/reciprocal_seam_v4/openwave/row_04/island_proof.py
python3 -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_04.islands
python3 -B -m pytest -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_04.test_islands
```

The first command uses the standard library. The others use the research environment. Add `--mounted` to the second command to check the [complete archive](../slice202/complete.py) and repeat the census. The offline copy verifies the included components and predictions. The claim of exhaustiveness requires that mounted check.
