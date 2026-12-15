# Can a charged port supply its own spatial response?

**The lowest charged line has two spatial modes.** Each simulated
receiver measures .1576672170 to .1576672186 phase units above
parked storage. A separate motion test on each side gives intervals
inside .1339 to .1784 containing the clock line. On separate
copies an ordering sign follows from the port occupations.

The [earlier exchange](../pair_guide/READINGS.md) uses an attached
frame. An ordinary unit vector u reproduces all 720 probabilities
with overlap (1 + u·Ru)/2 for spatial rotation R. Aligning axes
on two vertex turns gives a [maximum difference](controls.py) below
10⁻¹². Opposite lifts remain tied. This motivates an experiment
with two coherent orders of measurements on the charge itself.

## Which records distinguish the rules?

**A second receiver can weigh a selected output.** A
[finite preparation and transfer](HANDOVER.md) uses 128
two-count comparisons in place of the ideal port selector.
After emission, 1.49% to 2.95% of attempts reach a separate
bank with different electric settings. There the clocks read
.15766687 to .15766745 and the work meters give intervals
inside .15759 to .15774. The increased selectivity costs
many refusals. The receiver can also repeat the two orders
on the transferred input.

The [common-port transfer](COMMON_PORT.md) relaxes the
shared phase setting. Six charged transfers and a coherent
address register preserve the readings for arbitrary local
phase conventions with matching face phases. A permanent
copy of the route changes the mean to .82447.

* **1 · Substrate.** The [coupled source](../pair_guide/SOURCE.md)
  emits a lower and its conjugate on two occupied guides. After
  eleven counts each side opens [twelve paths](BANK.md) from
  its near contact. A home can exchange with five neighbouring
  tips. The phase on an exchange uses the native weak port
  overlap once per third of electric charge. This proposed
  contact replaces the direct tip exchange on both arms.
* **2a · Observer measurements.** L and R read the two
  [delay and motion banks](METERS.md) separately. Their
  [direction filters](ORDER.md) act on actual occupied ports.
  Each side accepts the chosen angular channel with probability
  1/6 after emission. The comparison of two orders succeeds in
  1/81 of these trials. Both orders give the same amplitude
  on a repeated axis and opposite amplitudes on perpendicular
  axes. Reversing the sign of the link phase reverses a
  three-axis result while preserving both prices.
* **2b · Shared records.** C reports the source setting and
  emission flag. L, R and their middle and far receivers
  match those records, the two ends of each paid link, the
  filter flags and counts since release. On separate copies
  the two sides agree with all 288 directional order forecasts,
  72 two-source comparisons and 288 individual far-port
  differences. The common domain is these preparations and
  matched counters. The bearings come from one cell service.

| Battery drop | Emission | L work above parking | L far excess at 140 | L colour per excess | R colour per excess |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .857364 | .164885 to .165156 | .990019 to .997858 | −3.030 to −2.973 | 2.971 to 3.027 |
| 18 | .946532 | .177453 to .177725 | .983376 to .991214 | −3.028 to −2.971 | 2.973 to 3.030 |
| 162 | .649048 | .823980 to .824252 | .634314 to .642152 | −3.038 to −2.963 | 2.958 to 3.032 |

The emissions are rounded source probabilities. The intervals
enclose the simulated readings, with the [family risks](METERS.md)
given separately. One phase unit costs six v4 work units per
matched count. The higher mode accounts for the variation in
mean work. No electron mass or mass ratio sets a parameter.

The [signed switch receiver](SWITCH.md) uses replicas of the
old direct contact. The measured work of changing the wiring
predicts .15754 to .15779 at zero battery drop without a new
clock input. The uncorrected receiver loss fails on all six
preparations.

## How far does the identification go?

The energy belongs to the declared comparison. Removing the
port phases gives a single lowest mode at .0405622. Using the
weak overlap only once gives four lowest modes at .3418312.
The [phase rule](ports.py), graded exchanges, conjugate source,
electric supplies, coherent filters and matched clocks are
construction choices. The two ordered paths exhibit a relative
sign. The choice of phase law followed an exploratory comparison
of port spectra. The tests hold out receiver records, including
the resolved port arrivals. Establishing that free physical
rotations implement these paths and generate the exchange rule
remains open.

The spatial filter alone keeps both orbital energies. The
finite preparation bounds contamination on the three tested
inputs. Its coherent controls and resets are supplied.
An offset proportional to conserved charge cancels in the
transfer and in neutral creation. These readings establish
neither an absolute electron mass nor a laboratory calibration.
The [baseline check](test_release.py) recovers the original
two- and three-stock generators when each home uses its own
tip. The tests give no transfer of the v4 scorecard, wider
prediction set or OpenWave grade to the changed release.

## Replay

From the repository root with the model dependencies, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.port_motion
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.port_motion
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/port_motion/Reading.lean
```

The [JSON replay](__main__.py) includes the forecasts, sample
sizes, seeds, flags, counts and changed laws. [Lean](Reading.lean)
checks scalar identities. The graph argument and detector
assumptions are given here with separate [port](test_ports.py)
and [release](test_release.py) checks.
