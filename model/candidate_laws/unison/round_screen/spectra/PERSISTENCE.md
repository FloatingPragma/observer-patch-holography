# How long do the driven Arc lines persist?

**2a · Home 0 can follow a single driven angular response through 43 cycles.** On the 20 full settlements, 25 of 26 angular profiles long enough for a multiple-period comparison retained their frequency and amplitude within the tests below. Seven settlements stopped too soon for even the first fit. Only one settlement supports every input to the five conditional bulk families over this duration test. These results concern a response to an opening pulse. They leave spontaneous production, a stable particle identity and an intrinsic lifetime open.

[Reader](persistence.py) · [Checks](test_persistence.py) · [Acquisition](campaign.py) · [Record replay](verify.py) · [Frequency controls](controls.py)

## What is measured

Home 0 and the last home agree on the active commitment. Count each source's active writes, starting with the recorded impulse of 2¹⁸ in opening one. Later delivery versions and seals add no signal samples. Each delivered profile is the [zonal sum](../READINGS.md) for one of the five degrees ℓ = 0 through 4 over all corners. The two columns are the intermediate rate and closing position pin on the same trial. The chart, area factors, launch and detector timing are supplied. No stored wave frequency, expected power, simulated trajectory or depth assignment enters the persistence fit.

Of 20 runs, 13 support the campaign training and holdout windows. For each detector use the original training length. Fit a signed gain and phase increment θ in (0, π), using a cosine at ages j−½ for rate and a sine at j for the pin. Freeze this prediction. Split the remaining H writes into two consecutive halves. Require at least 16 writes and two fitted cycles between the first and last write of the shorter half. Of 65 profiles, 39 fall short.

Independently estimate frequency, amplitude and phase in each half with free sine and cosine coefficients. Find the largest Fourier amplitude, search the least-squares residual within one ordinary Fourier bin on either side and refine its minimum. Use the first half's fit unchanged to predict the second. An initial version searched only one **padded** grid step either way. It missed three usable fits through sensitivity to the negative-frequency image. The larger search and [two-cycle test](test_persistence.py) address this numerical issue. These are exploratory checks.

* Require positive launch amplitude. Require relative Euclidean errors at most 5% on training, all held values, each held endpoint quarter, each separate half fit and the prediction from first half to second. Require the two fitted amplitudes to agree within 5% relative to the first.
* Require each held frequency to lie within 2% of its training estimate. Require rate and pin to agree within 2% of the pin frequency at each stage. Check both detectors even if one fails.
* The only failure among the 26 was level 2, seed 3803, ℓ = 4. The rate launch forecast missed by 5.44% on held values. The first-half forecasts missed by 7.69% on rate and 6.30% on pin.

Among the 25 passes, the largest change of fitted frequency between halves was 0.062%, of amplitude 0.366%, of frequency between detectors 0.093%. The worst held-half forecast error was 2.531%. These are rounded upper summaries, conditional on passing the tests. They are neither sampling uncertainties nor linewidth measurements. The monitors keep disturbing the signal. The other load transfers can drive it.

## A finite bound on damping in one response

Test any proposed reading of the form

    y(t) = A exp(−γt) sin(ωt + φ) + e(t),     γ ≥ 0.

Allow arbitrary constant A and φ. Require ω within 2% of θ and residual norm at most ε = 0.05 times the measured norm **on each of the first and last q = floor(H/4) held samples separately**. The undamped frozen training prediction must satisfy these endpoint tolerances too. Let E and L be the two measured norms. Write G = H−2q+1 for the smallest time difference between these windows. For u equal to the reciprocal of the minimum sine over the frequency band, require q > u. On any q consecutive samples, summing the doubled-angle cosine by a geometric progression gives

    (q−u)/2 ≤ Σ sin²(ωt+φ) ≤ (q+u)/2.

The latest allowed early envelope is at least exp(γG) times the earliest late envelope. Thus the late-to-early norm ratio of the noiseless model is at most exp(−γG)√[(q+u)/(q−u)]. The triangle inequality bounds the same ratio below by (1−ε)L/[(1+ε)E]. Every compatible exponential therefore satisfies

    γ ≤ log[ (1+ε)/(1−ε) · E/L · √((q+u)/(q−u)) ] / G.

This deterministic exclusion allows correlated errors within the stated tolerance. It gives a lower bound on **amplitude** e-folding time 1/γ under a single sinusoid with constant readout gain. Continuing excitation, unresolved beats, drifting gain or larger errors can invalidate that interpretation. The calculation gives no independent bound on these effects. Zero damping remains allowed.

## Conditional continuation to 3+1 dimensions

On level 4 seed 3805 the two homes compare 2,025 active writes including 64 for training. The shorter held half spans 980 samples with ordinary Fourier spacing 0.0064114 radians per write. At one Planck time per active write the entire 1,961-sample holdout occupies about 1.06 × 10⁻⁴⁰ seconds. Fitting a sinusoid can estimate its frequency more finely than that spacing under its model. This does not resolve two close lines independently.

Assume the [ordered Gaussian transfer](../LATITUDE.md) and that the envelope of each inferred positive-frequency constituent follows the transfer response. Multiply two elementary factors for α and four for β. The phases add, the late-to-early amplitude ratios multiply and the damping rates add. For each unordered tuple use degree n = sum of input degrees for α and one plus that sum for β. Repeated appearances of a mode reuse one observation. Count each tuple once even when it contributes at several angular projections. Apply both detectors and report the more conservative bound. This tests the factors of the continuation. It gives no bound on interference in a sum at a chosen depth.

| Bulk degree n | Tuples | Minimum inferred cycles | Maximum frequency change | Maximum product amplitude change | Minimum e-fold time in writes |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 9.58 | 0.00321% | 0.0158% | 1,753 |
| 1 | 2 | 19.16 | 0.00321% | 0.0315% | 876 |
| 2 | 3 | 28.74 | 0.00281% | 0.0360% | 1,017 |
| 3 | 4 | 38.29 | 0.00262% | 0.0266% | 1,014 |
| 4 | 6 | 47.82 | 0.00250% | 0.0832% | 1,012 |

Only 3805 supplies a complete set for each row. The other runs remain in the output with partial coverage and reasons for exclusions. A repeated response at a fixed optical size cannot determine a rest mass. The [level comparison](controls.py) separately tests how those lines change with optical size. Distinguishing a long-lived particle would require an independently identifiable excitation on other preparations, its subsequent propagation and a dispersion relation beyond these forced finite-size resonances.

## Reproduce

From the repository root use the 20 campaign summaries in a directory named by the environment variable ARC_SUMMARIES. The reader checks matching receipt digests. Use [the full replay](verify.py) to verify the supplied summaries against both inboxes.

```sh
.venv/bin/python -B - <<'PY'
import json, os
from pathlib import Path
from model.candidate_laws.unison.round_screen.spectra.persistence import audit
rows = [json.loads(p.read_text()) for p in Path(os.environ["ARC_SUMMARIES"]).glob("L*.json")]
assert len(rows) == 20
print(json.dumps(audit(rows), allow_nan=False, indent=2))
PY
```
