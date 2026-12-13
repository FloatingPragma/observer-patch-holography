# How far back can one guide detect a split?

**One terminal colour comparison detects loss of coherence one sweep back.** On every full sweep ending at counts 36, 40, …, 76 the free launch gives an answer frequency above .5011. A definite answer about the two colour determinants at the preceding sweep boundary gives exactly .5. The [recapture that fooled the three signs](retention_sign.md#a-split-that-can-imitate-the-sign) also gives .5 at 44. An earlier split can still pass.

[Calculation](middle_sign.py) · [Frequencies](middle_sign.json) · [Exact checks and bounds](test_middle_sign.py) · [Longer comparison using an independent guide](history_sign.md)

## A single-guide comparison

Use the [signed ten](escape.md#one-launch-and-one-release) on holders 1557806156 through 1557806862 including both vacancies, the mobile companion and the matching link writes. The wiring and priorities come from Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use a fixed zero exterior, parked faces and four matched continuing counts per sweep, including waits. These are simulated follow-ups.

At a terminal sweep boundary take a fair random sign s. Use one fresh launch per trial.

1. Ask whether sites 5 and 6 (holders 1557804864 and 1557804352) carry the third and fourth positives in path order, with **site 7 outside the positives**. Keep their colour names unread.
2. On these layouts write d for the product of the two alternating triples in rank order, S for the middle colour swap and T = (I+iS)/(1+i) for the turn just completed. Multiply the direction Td by sα with α = (3+4i)/5, leaving its orthogonal complement alone. Ask whether S is odd. This terminal operation requires coherent access to all six positive slots, including a phase on the joint determinant after undoing T. Restoring T leaves the odd comparison unchanged.
3. Count a hit for a qualifying layout and odd sign together. Answer yes on a hit for s = +1 and on a miss for s = −1. Every attempt gives an answer. If A and B are hit rates with the two settings, the yes rate is (1+A−B)/2.

## Why the previous sweep matters

On qualifying layouts the last visit brought ranks 3 and 4 together at link 5. No earlier meeting of those ranks can contribute in that sweep. After a meeting at any other link exactly three positives remain on each side because that link never acts again. A later meeting to one side would require four there. Thus on the contributing amplitudes all previous colour turns in the sweep are internal to one triple. Each preserves D = |d⟩⟨d|. Moving across other charges preserves positive rank order.

Consequently any ensemble block diagonal between D and its complement at the preceding sweep boundary gives identical A and B. This includes copying that binary answer to a record and keeping both outcomes. A more restrictive question that sometimes leaves the D alternative coherent with other colours is outside this implication. No measurement of earlier positions is assumed.

For each qualifying layout let y be the unnormalized colour amplitude just before the last visit. The common electric phase cancels. Expanding the odd comparison gives

    z = ⟨y|D S (I−D)|y⟩,      (A−B)/2 = −Re(α* Σ z).

The sum includes every qualifying layout. This is a linear comparison on mixtures. The measurement detects coherence at the start of one sweep, without determining a trajectory.

## Why this phase and the check on site 7?

After the [two specified records at 36 and 40](recapture_cost.md), either layout has positives at 3,4,5,6,8,9 and colour Td. On every contribution to the terminal comparison at 44, the first three visits turn rank pairs 56, 23, 12 in that order. The resulting normalized colour gives

    odd on the middle pair without the phase test = 5/6,
    z = (−8+6i)/27,     Re(α* z) = 0.

The phase was chosen to cancel this particular recapture. Resetting the colours to d also gives zero contrast. The [test](test_middle_sign.py) verifies these identities on integer tensors and enumerates all 924 positive layouts with every possible unlike move. Allowing site 7 to be positive adds a possible turn on ranks 4 and 5, with z = (−13−9i)/54. Removing just that site check raises the recapture answer above .638 for either layout.

## Where the comparison fails

For the free sample use arbitrary coherent combinations and mixtures of the six signed inputs. The [36 binary rates](escape.md#how-36-binary-frequencies-suffice) per setting are rounded to billionths. Integer minors give .50114 < yes rate < .50680 for every stated late stop. Error of 10⁻⁶ per final answer probability costs less than .000016. This is an assumed numerical and detector budget. The window is exploratory. At count 20 the first N input gives less than .4997.

There is a stronger control. Prepare the **same** sharp determinant split `051110141145` at 36 or 40 and release it freely until 48. The answer rates are .508328 after three sweeps and .495019 after two. A classical mixture of the two preparation times can match any free mean at 48 for this single question. Both preparations can also arise by recording that specific split on the actual six columns. The receipt gives these separate simulated success probabilities. One is about 9.07 × 10⁻⁸, below the assumed absolute error for the final yes frequency. Resolving that preparation rate requires a separate sensitivity budget. The quoted control rates are per prepared split, including all later misses. They are not rates per original attempt to make the split. Thus a longer history requires more evidence. The comparison gives no breakup energy or identification of a persistent body.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.middle_sign"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_middle_sign"
~~~
