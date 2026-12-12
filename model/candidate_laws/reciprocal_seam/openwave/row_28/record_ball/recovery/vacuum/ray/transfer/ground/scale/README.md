# Can a blank calibrate the pulse and the hand?

A [receiver command](../step/README.md) applies the measured phase to a fresh home comparison. A separate [reply experiment](../../../reply/README.md) detects the return on the sending contact.

**Yes. Leaving one spectator at home calibrates the phase per charge
third.** With that calibration both receivers recover the signed pulse
shift and independently count their local hand exposures. The answers
agree at 2 and 3. The calibration uses no sharp field reading, vacuum
width or numerical action unit. It requires repeated matched trials,
a known charge difference and a specified phase branch.

[Replay](read.py) · [Rates and errors](record.json) · [Controls](test_scale.py) ·
[Ground test](../README.md) · [Sharp recurrence](../../../recurrence/README.md)

## Three preparations

Use the passive [terminal assay](../../README.md) on the closed
27-face Level 202 aperture, release `20261203-electric-seams-v1`,
run `level202-r3000`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The survey, sharp arrivals and charges are the archive inputs. The
new routes, c5 frequencies and clock comparisons are simulations.
The wave travels freely until each terminal appointment.

Use the standard two settings on each preparation. The lower-address
end u of the receiving seam reports the two weak arrival rates r₀,r₁
per original trial. Each pair of rates gives z = 1 − 6r₀ + i(6r₁ − 1).

* **Blank B.** Omit only the transfer on 71. Bring b and j across the
  receiving link. Each carries +1. The two orders at the splitter
  see E+2 and E−2.
* **Blank D.** Keep the identical field preparation. Omit the
  transposition of b, leaving the spectator at home. Only j crosses.
  The orders now see E+1 and E−3. The replay reconstructs the
  original route digest and checks the shorter route for all seven
  possible incoming labels. All formed partners remain protected.
* **Live L.** Use the ordinary B route and restore the −3 transfer on
  71 from 1597173417 toward 1597173422. Keep the other five opening
  transfers matched. No echo is applied.

In the [electric factor](../../../../../../../../../SPEC.md#declared-construction)
write α = h/(4κ), so the phase on E is −2αE². The order difference
is 16αE on B and 16α(E−1) on D. Put k = 16α. Free propagation of a
sharp transfer translates the incoming field distribution by d. Thus

    z_D = exp(−ik) z_B,             z_L = exp(ikd) z_B
    k = arg(z_B / z_D),            d = arg(z_L / z_B) / k.

The common background cancels, including its phase. This requires
nonzero contrast and no change of the background or analyser between
the three settings. Choose 0 < k < π. The signed recurrence gives
|d| < 1 at both contacts throughout the stated horizon. Without a
branch restriction the phase alone gives k modulo 2π.

## Two answers at each appointment

Both stations give k = 0.0740740740741 and α = 0.00462962963. With
the declared field step h = 1/3 this recovers κ = 18 to the displayed
precision. It measures the ratio h/κ in the simulated apparatus.
On matched copies the [bridge hand](../../README.md#what-dates-the-two-tests)
reads P(nα) with P(x) = [3 sin²(16x) + sin²(9x)]/5. It uses all
five input labels, zero longitudinal field on its link, a common
release and the same c4 setting on links without faces. Close the
hand before the terminal bookings.

| Contact | Clock owner | Signed shift at u | Field age | Hand count | Closest other field age | Closest other hand count |
|---|---:|---:|---:|---:|---:|---:|
| Near 51 | 1597173411 | −0.037037037037 | 2 | 2 | 2,652 | 1,737 |
| Far 1 | 1597173328 | +0.004115226337 | 3 | 3 | 2,024 | 1,953 |

Near's clock owner holds the reciprocal positive sign. The two
receivers compare each decoded shift with the exact free response
to switching 71 alone. The other five transfers cancel in this
comparison. This explains why the nearest alternatives differ from
the unsigned full-opening test. The two decoders each test every
integer from 0 to 3,000, including the later returns of the hand.
Neither gets an appointment number.

## Resolution and failures

Allow absolute error ε = 5 × 10⁻¹⁰ per weak rate and 10⁻⁵ on the
hand probability. At observed |z| ≥ 0.98 the complex error is at most
6√2 ε. The angle error of one vector is at most
asin(6√2 ε / 0.98) < 9ε. The replay uses γ = 18ε + 10⁻¹² per phase
difference. The extra term covers the rational arctangent evaluation
and displayed input rounding.

For a candidate shift d keep the age only if the measured motion
phase differs from the measured gain times d by at most γ(1+|d|).
The resulting absolute shift errors are below 1.27 × 10⁻⁷ and
1.23 × 10⁻⁷ respectively. For a candidate n allow an additional
11.4nγ/16 in the hand probability since |P′| ≤ 11.4. The
[bounded cosine calculation](../../../recurrence/read.py) contributes
less than 3 × 10⁻¹⁴. Each separate answer stays unique even at twice
these decision widths about the calculated centres.

The precision is demanding. A conservative independent-trial estimate
using Hoeffding's inequality gives a combined failure probability below
0.0024 for 2⁶⁴ trials per weak setting and 2³⁶ per hand setting across
both stations. No such samples were taken. A single weak arrival
cannot identify the age on the displaced ground.

A common unknown phase or a changed exposure passes at its true
setting. Omitting the spectator difference or erasing visibility
fails calibration. Changing only the live background can reproduce
the nearest false age with a change below 10⁻⁶ in each rate. The hand
rejects that age. Moving just the hand by one exposure also breaks
agreement. A coordinated change of both instruments is outside the
comparison.

The result checks agreement of two procedures under the supplied
preparations and phase conventions. It does not time the bookings,
supply missing c6 journal commits, establish a proper-time unit or
identify a physical distance.

From RER run the following. The optional `--mounted` argument takes
the release observations directory for the parent archive checks.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.transfer.ground.scale
python3 -B -m "$p.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/ray/transfer/ground/scale
~~~
