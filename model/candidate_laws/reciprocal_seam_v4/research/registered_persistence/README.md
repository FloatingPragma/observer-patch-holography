# Can a moving signal keep a private answer?

**Yes for a single colour excitation on every finite tree allowed by [registered v4](../../SPEC.md).** One receiver can recover the private answer at any separately chosen stopping count, including when the source receives nothing. The receiver does not have to know the route or how long the signal travelled. A separate comparison distinguishes a coherent moving packet from a frozen one. [Keeping a quartet together](SIZE.md) is a stronger question.

[Row 04 assessment](../../openwave/row_04/README.md) · [Selection record](PLAN.md) · [Receiver](read.py) · [Packet comparison](ages.py) · [Checks](test_persistence.py) · [Lean](Persistence.lean)

## What the observers do

Use the existing [range experiment](../../SPEC.md#three-terminal-comparisons) on 0–16–12. The first contact joins 16 and 12. The next joins 0 and 16. Repeat those contacts. Each participant counts its own continuing records from release, including waits. All counts in this study refer to matched records with enough horizon supplied. At a chosen count stop a fresh copy. No observer checks the location during the waiting period.

Owners 12 and 16 start with colour 1. Observer 0 privately prepares either colour 2 or 3, or the equal sum or difference of those two. Use equal frequencies. All four inputs have the same electric readings. The oriented internal links are −1 from 16 to 12 and −2 from 0 to 16 in thirds. The fixed exterior at 0 carries +3 outward, which can end on a held lower. This is a new preparation on the deposited Level 1 wiring. The [receipt](read.json) gives both archive and manifest digests.

Every receiver checks for membership in the pair without distinguishing the two alternatives. On a positive result it measures the sign in the announced basis. Use the original two labels for Z or their sum and difference for X. Keep the sign private until all reports are committed. The basis is unavailable to any relay until delivery ends. Count silence everywhere, multiple replies and wrong answers as failures. Supply a common calibrated colour chart, coherent sign measurements and complete collection. No absolute colour name across independently rotated charts is observable here.

| Matched count | Reports at 0 | At 12 | At 16 | Correct Z | Correct X |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 1 | 1 |
| 3 | .50000 | .25000 | .25000 | 1 | 1 |
| 4 | .12500 | .25000 | .62500 | 1 | 1 |
| 22 | .01090 | .86379 | .12531 | 1 | 1 |
| 37 | .08403 | .68101 | .23496 | 1 | 1 |
| 1,024 | .75831 | .12384 | .11785 | 1 | 1 |

These are calculated probabilities including every attempt. The last two columns sum correct replies over **all** holders. One holder alone can miss the signal. An all-1 launch gives no report. Copying 2 versus 3 to an unread record preserves every address fraction and every Z answer. It leaves half the X answers right. Flipping the relative sign instead makes every X answer wrong.

## Why the private answer survives every wait

Use any eligible tree and exterior. Allow vacancies and singles 1, 4 and 5 elsewhere. Require exactly one member of the pair 2, 3. A basis record splits uniquely into the address of that member with all remaining labels and links, and a two-dimensional answer. For either answer all links are identical since the charges agree. Every full exchange moves or leaves the distinguished address in exactly the same way for both answers. The electric phase is identical on both. Hence each registered generator has the form B ⊗ I₂ in this decomposition. Exponentiation and multiplication preserve the factor. This works for all priorities, any common exchange rate and any sequence of these layers.

On a sharp launch with private input u the amplitude for each remaining record r is aᵣ u. Summing |aᵣ|² gives one. Conditional on **any** detected address of positive probability the answer is u, even when correlated with an untouched reference. Linearity also preserves pre-existing entanglement between address and answer, though conditioning can then reveal a pre-existing correlation. No trajectory or conserved address is required.

### How much is forced by symmetry?

The same conclusion holds for any closed complex-linear unitary on the specified vacancy and single alphabet that preserves load N and commutes with the common colour rotations and central current Y. External registers must carry none of the tested representation. Write C for total colour count, W for weak count and T for the sum of the traceless colour reading (−2,1,1). Then N = C+W, Y = 2C−3W, and

    15 × number in the test pair = 2(Y+3N) + 5T.

The subspace with one answer is therefore invariant. The common SU(2) subgroup mixing 2 and 3 acts on just that answer. Each matrix block between two remaining records must commute with iZ and iX. The first kills its off-diagonal entries and the second equates the diagonals. Hence every block is scalar. [Lean](Persistence.lean) checks the count and the scalar calculation. Any two of the three equal-charge colours can be used with the corresponding unused colour as background.

The [booked currents](../../CHARTS.md) identify these generators. Their existence alone does not imply that a release commutes with them. For registered v4 the common colour turns commute with each exchange because they act identically at both ends and preserve charge. The central turn counts the same labels before and after an exchange. This proof uses no new response, matter code or work register. Covariance of a noisy channel alone is insufficient. A channel replacing the answer by an unbiased mixture is covariant and loses the private sign.

### How a relay fails

For an intercepting measurement write an effect as w(I + r·σ) with |r| ≤ 1. The weights sum to one. Replace the answer by a qubit with vector s, |s| ≤ 1. On the four equiprobable inputs this outcome contributes

    w [1/2 + (rₓsₓ + r_zs_z)/4] ≤ 3w/4

to success. The [scalar inequality](Persistence.lean) follows by adding two squared differences. Copying Z reaches this ceiling. A fixed replacement scores one half. The test assumes trusted single-answer receivers, no advance disclosure of the basis and no side channel carrying the input. A quantum memory with access to the signal can pass. The comparison identifies retained information and cannot prove a unique microscopic history.

## Is the whole packet still changing?

Freezing every address passes the private test. On fresh copies compare the odd sign of the [whole exchange](../../SPEC.md#the-local-comparison) at 0–16 after count three. For input 2 the three amplitudes in order 0, 16, 12 are (1−i)/2, 1/2, i/2 up to a common phase. The minus probability is 1/8. Mark the location just before the comparison and it becomes 3/8. The ordinary position probabilities agree.

For an age-independent test prepare two **independent** identical launches. Compare matched copies at the same count or one whole sweep apart. Supply a coherent comparison of all corresponding variable stocks and links. The minus probability of interchanging the two copies is (1−tr(ρσ))/2, by expanding the swap in matrix units. For pure packets this uses the squared overlap. The analyser compares the copies directly, with no inverse evolution, fitted wave or per-wait setting. This joint instrument is an assumption. Cross-copy interference is stronger than comparing two lists of measured addresses.

| Input | Equal ages | One sweep apart | Equal ages with location copied at count two |
|---|---:|---:|---:|
| Either test colour on the range path | 0 | 1/4 | 1/4 |
| Original lower on the range path | 0 | 1/4 | 1/4 |
| [Central star on eight holders](SIZE.md#what-the-small-detector-sees) | 0 | .49608804 | Unmeasured |
| Frozen pure launch | 0 | 0 | Unmeasured |

The copied column starts at count two. At that count the two locations have equal probability. The resulting mixture keeps purity 1/2 at all later waits. The original lower has exterior −1 at 0 and the same internal links as the range control. Its first appearance at 12 has probability .249880716 at count three. The two charge sectors are separate launches. See [all ages and controls](ages.json).

**Proof for every wait.** Write P for a sweep and Vₙ for the first n layers. Periodicity gives Vₙ₊ₗ = Vₙ P for sweep length l. The common Vₙ cancels in the overlap. [Lean](Persistence.lean) proves the induction for any comparison preserved by the steps. Even if the receivers see the packet spread, they see the same unequal-age contrast.

There is a local formula for this contrast on **every sharp word on every registered tree**. Removing a given edge separates two components. During one sweep that edge has just one chance to change the label counts on either side. To return to the initial word it must preserve them. Every exchange of distinct labels would violate that condition on its own cut. Only the stay terms contribute. Thus the squared return is the product of 1−pₑ on all initially distinct neighbouring pairs, using the [isolated transfer probability](../../SPEC.md#the-local-comparison) on the initial readings. Identical endpoints contribute one. A single colour change at a holder of degree d in a uniform colour background has squared return 2⁻ᵈ. More generally its return is (cos² g)ᵈ at any common rate g. For every rate with nonzero equal-charge transfer the unequal-age comparison therefore differs from the frozen one. The numerical contrast depends on g and can be arbitrarily small. For the original lower the first possible transfer takes the link from −2 to +2 at equal price, again giving 1/2.

On the central star every active edge joins different **types** at launch, where the types are vacancy, lower and colour. Type counts across each cut force the same stay history to return to the starting type pattern. All six colour orders then acquire the same factor. The product gives .007823922 for squared return in one sweep. Whole transfers give zero. Neither comparison detects binding by itself. A different input, a time-dependent schedule or an unobserved link can change the interpretation.

## Reproduce

From the research repository root, omit `--mounted` to use the deposited evidence. The numerical checks use absolute tolerance 2 × 10⁻¹¹. Roundoff of order 10⁻¹³ in a probability near one has no physical significance.

    m=model.candidate_laws.reciprocal_seam_v4.research.registered_persistence
    for test in read quartet bounds ages; do python -B -m "$m.$test" --mounted; done
    python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/registered_persistence
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/registered_persistence/Persistence.lean)
