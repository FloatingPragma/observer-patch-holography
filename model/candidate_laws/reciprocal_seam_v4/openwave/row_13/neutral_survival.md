# Can the holders test the cheap channel at release?

**Yes, by comparing exchange signs of neutral seats.** If a singlet split across the vacancy succeeds on at least 99.9% of launches and a random neutral pair reports odd on at most .1%, the four-stop peak costs more than every free reading. This includes the loss of a colourless fragment. Both tests are terminal, on separate copies at release.

[Simulated records](neutral_survival.json) · [Calculation](neutral_survival.py) · [Checks](test_neutral_survival.py) · [Alternative using only two gap checks](paid_survival.md)

## 2a · A single release boundary

Keep the [paid four-stop experiment](paid_survival.md#2a--what-the-holders-measure) from 1557806147 through 1557806862. The path is from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Hold the inventory, exterior, electric writes, parked companion and schedules fixed within each guide.

Use the [neutral exchange comparison](../row_02/charged_pair/charge_order.md) on this inventory. Here the detector can measure a swap sign directly. Locate all zero-charge seats on the active path without resolving vacancy from upper. Choose a pair uniformly. Compare the two orders coherently, scoring the odd projector (I−swap)/2. Whole transpositions with their reciprocal writes may bring the seats together for the comparison. Keep the phases aligned and return the intervening labels. All charge layouts count. This terminal apparatus is supplied. The detector on the charged-pair guide, its two-visit price and its numerical calibration are separate.

Keep the gap test on a second ensemble. The two end groups must each be nonempty colour singlets. On separate copies measure only the four active price means, including the switch due at each stop. Use one repeatable preparation in all ensembles. The measured rate conditions include preparation, detector and statistical uncertainties.

| Guide | Neutral seats m | Free peak ceiling | Required peak | Peak mean supply above incoming |
|---|---:|---:|---:|---:|
| N | 2 | .986 | > 1.010 | > .024 |
| P | 3 | 1.263 | > 1.272 | > .009 |

Units are radians per continuing record, with the common parked term removed. The same [conserving preparation, fresh switch supply and independent stops](paid_breakup.md#2a--pay-the-pulse-and-the-switches) apply. Costs of preparing and resetting these instruments are outside the comparison.

## 1 · The two tests constrain the same release

Fix the charged layout. Exactly one of m neutral seats is vacant. Write aⱼ for the vector of all remaining amplitudes when seat j is vacant, retaining colour and any reference. Swapping j and k has odd probability ‖aⱼ−aₖ‖²/2. Summing these over pairs gives m/2 times the squared distance from equal amplitudes. Thus the mean odd rate times m−1 equals the total weight ℓ outside the uniform neutral subspace S. Every free visit preserves S. Electric writes treat both neutral labels equally. A charged hop permutes the available neutral positions and a neutral exchange fixes their equal sum. A supplied pulse can change ℓ.

Inside S the [gap effect](singlet_cuts.md) is the average over all m possible vacancies. At each candidate site it is zero, identity or the same alternating triple projector. The tests commute on this fixed layout. Every direction outside their common certain subspace has miss probability at least 1/m. Enumerating that common space gives 158 columns on N and 24 on P. Write V for the corresponding isometry into all 12,600 directions.

For a purified launch x with gap miss probability e, the uniform component has unnormalized miss amplitude at most √e + √ℓ. The squared norm outside V is therefore at most

    δ = ℓ + m(√e + √ℓ)².

Use H from the [four-visit comparison](paid_survival.md#1--why-the-extra-comparison), weighting the pulled-back active prices by (3A+5B+2C)/10 and retaining D. For every start the calculation checks

    V†HV ≥ d I,       ‖(I−VV†)HV‖ ≤ .78,
    d = 1.169 on N or 1.520 on P.

For each inequality factor the positive difference after subtracting another .0002 I, using the squared norm matrix for the second. The residual absolute row sums are below 10⁻⁹. Assume total assembly and numerical error below .0001 in operator norm. Keep the interference term between the components in V and outside it. Positivity on the latter gives

    peak ≥ ⟨H⟩ ≥ d(1−δ) − 2(.78)√δ

for ideal switches. Take e ≤ .001 and ℓ ≤ .001(m−1), then subtract .00012 for the price reading and 10⁻⁸ for the switch bank to obtain the table. If uniformity follows exactly from the preparation, even e ≤ .005 suffices, giving peaks above 1.001 and 1.306 respectively.

## 2a · A control with identical charge readings

Start before B. Place the six positives in alternating triples on the last six seats. Use lower, neutral, neutral, lower on the first four for N and lower followed by three neutral seats on P. Spread the vacancy equally among the neutral seats. Both launches pass the gap test with certainty and have zero odd rate. Their peaks are 5.01958 and 5.76958. The two supplied pulses of the [paid preparation](paid_breakup.md) can reach these targets from known pure free inputs. Their vector error below .000035 leaves the nominally zero failure rates below 10⁻⁸.

Reverse only the sign of the alternative with the vacancy at position 1 counting from zero. Every sharp label frequency at release stays the same. The odd rates become 1 on N and 4/9 on P. The [cheap P launch](paid_survival.md#2a--controls-that-distinguish-the-extra-record) passes the gap test yet gives mean odd rate 1/3. The receipt lists each pair separately in order (1,0), then (2,0), (2,1) if present, followed in the launch controls by the [four-stop price records](paid_breakup.md#controls-and-scope), all in billionths.

This comparison prices a specified split with a measured neutral symmetry. It leaves open escape through touching groups, late separation, constituent identity and rest energy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.neutral_survival"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_neutral_survival"
~~~
