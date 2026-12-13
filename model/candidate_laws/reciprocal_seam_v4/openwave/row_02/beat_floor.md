# Can two stationary lines hide a much slower transition?

**The slowest two-line beat in the specified three-holder releases reaches receiver B.** The original scan used an amplitude threshold of .1. The slower signal is about .0945. Testing it directly at the predicted frequency, B can distinguish it from two controls in both windows.

Using one nominal Planck time per continuing record and ΔE = ħΔω, the smallest possible absolute energy differences exceed the following values. Compare lines only **within** one setting.

| Simulated release | Matched counts per sweep | Minimum spacing after errors, radians per sweep, rounded down | Conditional lower limit in eV |
|---|---:|---:|---:|
| [Three holders](../rest_reference/README.md), all 12 supplied settings | 2 | .0203354583 | 1.241 × 10²⁶ |
| [25 holders](TOMOGRAPHY.md), references −1, −2 | 6 | .0091076600 | 1.853 × 10²⁵ |
| Same 25, references 0, −3 | 6 | .0032713756 | 6.65 × 10²⁴ |

A rest energy cannot be inferred from these lower limits. A constant price for every copy of the same stock shifts both lines together. The test would exclude identifying the electron rest energy with one of these differences on this clock.

[Reader](beat_floor.py) · [Digest and measurements](beat_floor.json) · [Independent replay](test_beat_floor.py) · [Conversion](planck.py)

## Which part did the observers record naturally?

Take [footprint 79044327023612](../slice202/long_13952.json), witness 4435141–4435150/3. The original strict partners A and H are 1442341204 and 1442341236. B is 1442341207. On the radius 13,952 Level 202 slice observer 0 heard their initial loads 0, 2 and 0 at its updates 6785, 6784 and 6786. The local records identify a lower at A, an upper at H and a vacancy at B. The A–B and A–H priorities are 33 and 34. These are separate records from the arrivals.

For the [follow-up](../rest_reference/eligible.md#what-the-assignment-predicts) release isolated fresh copies on those two contacts in that order, with the exterior fixed. Use panel 00, whose outward readings from A at release are −3 towards H and 0 towards B in thirds. The incoming reference fields, isolation, clock alignment and continuing record program are supplied. The archive contains no spontaneous oscillation or trace of the later flights. The twelve settings cover the six selected sharp preparations at two fields each.

## Can B distinguish the smallest gap?

Read at the end of each sweep on fresh copies including all misses. From the charge and occupancy probabilities form

    X = P(vacancy) − P(upper) = 1 + P(lower) − 2P(occupied).

The [six-line calculation](../rest_reference/beat.json) separates the even and odd orders of the two neutral labels. The second even phase minus the first odd phase and the third even phase minus the second odd phase both give .02033545852 radians per sweep here. The [earlier comparison](../rest_reference/README.md#did-the-line-reach-b) targeted a different line at .86217157. This follow-up chooses the slowest frequency after reading the spectrum.

Use 1,024 successive terminal sweep numbers, weight offset j by sin²(πj/1024), and take twice the modulus of the weighted mean of X times exp(−iωt). Here t is the local sweep number. Test the predicted ω, copy every location at each visit on separate trials, and detune the analysis by +.02 radians per sweep.

| Starting sweep | Target | Copied locations | Detuned |
|---:|---:|---:|---:|
| 0 | .094514 | < 6 × 10⁻⁸ | .000698 |
| 5,953 | .094528 | < 6 × 10⁻⁸ | .000696 |

At fixed timing and frequency, error ε in each of the two terminal probabilities costs at most 6ε in the amplitude. A .05 threshold tolerates ε = .007 in these comparisons. This is required detector accuracy. Resolving the contrast at the supplied frequency does not measure that frequency to ten decimal places.

## Why a whole turn cannot lower the bound

For phases θⱼ defined by sweep multipliers exp(−iθⱼ), minimize the circular distance between every pair of distinct lines. Subtract twice the individual angular uncertainty and 10⁻¹³ for arithmetic. If the resulting lower bound is b, every real lift obeys

    |θⱼ − θₖ + 2πm| ≥ b,        |ΔE| ≥ ħ b / (counts per sweep × tick duration).

For the six lines the radius 10⁻¹⁰ is a [numerical enclosure of each calculated phase](../rest_reference/beat_test.py) at the registered parameters. For the 25 lines the [two-stop reconstruction](TOMOGRAPHY.md#finite-precision) uses simultaneous 99% sampling bounds under its closed-unitary and calibrated-launch assumptions. Each line lies within its angular radius after one common rotation. That rotation cancels before the two radii are added. The two experiments have different error models.

The [clock declaration](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L3474) and [matched continuing records](../../SPEC.md) supply the conditional conversion at the nominal tick of 5.391247 × 10⁻⁴⁴ seconds. The table fixes that value. Tick uncertainty and any change of physical clock scale rescale all entries inversely. No physical frequency standard was measured here. These calculations do not bound differences between backgrounds, combinations of several transitions, larger systems, or the rest energy of an isolated excitation.

Release `20261203-electric-seams-v1`. The Level 202 manifest has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The Level 1 manifest has SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -W error -m "$p.row_02.beat_floor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.row_02.test_beat_floor" "$p.row_02.test_tomography" "$p.rest_reference.beat_test"
~~~
