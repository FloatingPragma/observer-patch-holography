# How far can a surface field predict its own readings?

**Homes 0 and 319 forecast the readings of the same field on
settled Unison Spindle spheres.** The receivers fit 24 reports,
then hide every subsequent reading until grading. A charge
transfer after that cut never enters the blind forecast.
The final law has not been found.

[Endpoints](DESIGN.md) · [Second meter](ELECTRIC.md) ·
[Rotation](ROTATION.md) · [Radial theorem](RADIAL.md) ·
[Direction test](AXES.md) · [Reflected readings](MIRROR.md) ·
[Meter timing](OFFSET.md) · [Return](RETURN.md) ·
[First openings](OPENING.md) · [Replay](#replay)

## 1 · What is shared?

The initial forecast and rotation tests use two disjoint
Level 2 panels of the standalone Collider. The reflection,
return and first opening tests each use a fresh panel.
Both receivers verify the deliveries. Spindle and Loom at each
booking agree byte for byte on the repairs and the field.
Their hands can differ. Count each common history once.
All cuts are in the order of the active reports, read from
the delivery after settlement. No observer uses the random
seed, future stopping length or private links to predict a value.
The durations in these tests count reports. Their conversion
to proper time remains open.

## 2a · A gain can depend on the first withheld answer

On [Universes L2-41003](https://github.com/muellerberndt/universes/blob/edfb4e71782fc635ce5c522ee50b3e1c3c0300b3/records/spindle/L2-41003.json)
the [early gain](https://github.com/muellerberndt/universes/blob/edfb4e71782fc635ce5c522ee50b3e1c3c0300b3/tools/excitations.py#L197-L232)
includes a difference between the last early and the first late
loop reports. Zeroing only that late loop reading changes the
gain from 1.122182 to 1.123080. Removing the crossing comparison
gives 1.129688 either way. On the original detector values,
group 36 then scores 2.933736 for memory in place of 3.004418.
The threshold is log 20, about 2.995732. The [independent
calculation](boundary.py) integrates the joint Gaussian law of
each segment directly.

This isolates one dependence. The centred smoother and the
period derived from the entire record retain their original
retrospective definitions in both versions. Neither version
constitutes a blind forecast of the last reading. The blind
test freezes the gain, smoothing and period within the prefix
and chooses the cutoff before settlement.

## Does the prefix predict a later measurement?

Use a [two-component filter](forecast.py) for each surface mode.
It estimates the loop component and the electric component.
With $u=k s$, frozen coefficient $s$, damping $r$ and report
step $h=1/3$, the predicted loop is $u X$. After that prediction
propagate $P'=r(P-h k u X)$ and $X'=r X+h P'$. During calibration
the filter also uses the transfer and a disturbance shared
between the loop and the electric change. The [frozen design](DESIGN.md)
uses the same group fit for every comparison.

**First 64 starts.** Eight settlements stop short of the cut.
All 56 remaining prefixes yield a fit. The table gives the
reduction in total squared error, positive in favour of the
blind forecast. Each ± is a simultaneous 99% detector bound
within its meter family. The last column compares carrying the
field with clearing it when both forecasts receive the later
transfers. Those transfers supply an extra input.

| Loop meter | Readings obtained / scheduled | Against zero | Against fixed value | Against reversed electric component | With transfers |
| --- | ---: | ---: | ---: | ---: | ---: |
| Half period | 7,526 / 8,545 | 89 ± 227 | 3,058 ± 555 | 193 ± 166 | 62 ± 227 |
| Full period | 7,127 / 8,545 | −71 ± 169 | 657 ± 230 | 148 ± 127 | −119 ± 169 |
| Slow damping, half | 2,414 / 2,656 | −14 ± 201 | 1,503 ± 443 | 179 ± 145 | −42 ± 201 |
| Slow damping, full | 2,299 / 2,656 | −101 ± 161 | 270 ± 124 | 142 ± 121 | −150 ± 161 |

**The first test fails its joint criterion.** The frozen value
loses on both instruments. Predicting zero remains competitive
at both horizons. The [electric reader](ELECTRIC.md) leaves
the comparison with reversal unresolved. The differences
between the two instruments are within their bounds.
[All tests and single-start omissions](results.json)
include every incomplete window.

## Do the signs reverse and return on a separate panel?

**Both instruments resolve all four predicted signs in the
pooled response.** On the next 96 starts, nine records are too
short for calibration and eleven have no complete turn. The
other 76 contribute 10,899 out of 13,052 eligible mode instances.
Each instance contributes the same four targets, giving 43,596
readings on each instrument. The fitted period is between 8 and
24 reports. These are measurements of a collective surface
response. They do not follow an individual particle.

Let $L$ be the first predicted loop reading and $P$ the electric
estimate at that opening. At each quarter use the signed predictor
shown and remove its linear projection on the other component.
The slope is its inner product with the held measurements divided
by its squared norm. We use both meters on the same modes.
The loop instrument reads the projected loop directly. The
second reads the electric change corrected for transactions,
pairing each closing with the next opening. Its error variance
is $3/(h k)^2$. Targets are separated by at least two reports.

| Part of period | Predictor | Loop slope | 99% lower limit | Electric slope | 99% lower limit |
| --- | --- | ---: | ---: | ---: | ---: |
| First quarter | $P$ | 0.549 | 0.485 | 0.579 | 0.463 |
| Half | $-L$ | 0.417 | 0.331 | 0.354 | 0.199 |
| Third quarter | $-P$ | 0.245 | 0.181 | 0.271 | 0.155 |
| Full | $L$ | 0.153 | 0.067 | 0.163 | 0.008 |

These one-sided limits cover the eight comparisons together.
The last electric comparison clears zero narrowly. Dropping
any one preparation leaves all point estimates positive.
[Full estimates](rotation.json) · [Reader](rotation.py)

**Predicting the size is harder.** The first panel suggested
attenuation. Fix a factor of $\exp(-j/4)$ for quarter $j$
before the second panel. Across the four targets this improves
on zero by 1,394 ± 311 on the loop meter and 1,361 ± 556
on the electric meter. Holding the value fixed and reversing
the electric component also lose. At the final target alone
the gains over zero are 19 ± 75 and 30 ± 137. The sign of a
component can be predictable even if the forecast of its size
leaves zero competitive.

**Uncertainty.** For two forecasts $a,b$ the advantage of $a$
is $(a-b)\cdot(2y-a-b)$. Its variance is four times the noise
variance along $a-b$. Sum weights on the same corner at the
same report before squaring. For the slope use the same
covariance on the residual predictor divided by its squared
norm. The Gaussian law makes the opening sum independent of
the difference driving the transfers. The loop errors and
closing errors do not set the stop. These bounds condition
on the realized paths, available endpoints and measured prefixes.
They describe detector noise under the model. They give no
population interval for a different preparation or sphere.
All reported families use their own Bonferroni correction.

## 2b · Does the third direction depend on choosing a clock?

**On 50 of these 96 starts, the regular flat reconstruction
needs all three spatial directions for every increasing choice
of clock labels.** The [radial calculation](RADIAL.md) removes
the unknown shape between reports. A missing fixed direction
would require a single orientation along which every true
dipole impulse is nonnegative. The [loop test](axes.py) uses
all 7,860 active reports, including the histories too short
for a turn. It rejects that condition at a family error limit
of 1%. The other 46 starts remain unresolved.

Across the entire panel the separate electric readings confirm
the signed response along each sphere's selected weakest
direction in aggregate, 8.01 standard deviations above zero.
The channel cancelling the signal gives −0.21. This check
uses one direction per sphere. The all-direction result comes
from the loop instrument. [Results by preparation](axes.json)

Forty-eight of the 50 starts also contribute to the pooled
rotation test. A [control using the transfers alone](RADIAL.md#can-the-transfers-alone-span-the-directions)
also exceeds the numerical cutoff on 49 of the 50.
**The two tests use disjoint angular bands.**
The [dipole comparison](DIPOLE.md) finds periods of 44 to 58
reports, outside the rotation test. Across 576 other paired
preparations the first-quarter loop response repeats. The
slower dipole never clears the full rotation criterion on
either panel.
The direction test keeps a fixed sky and the existing regular
ball interpretation of the impulses. A surface field still
predicts these same reports. Independent ranging must decide
between interpretations. A gravity claim also needs an
independently measured effect of a source on those paths.
The [beam prediction](RADIAL.md#from-all-directions-to-a-test-of-gravity)
gives a lower bound for each of the 50 starts that is unchanged
by an affine rescaling on each ray. It requires a source
calibration and null balance. Beam areas remain unmeasured.

## Can an erased transfer still be distinguished?

On 96 further paired starts, homes 0 and 319 identify the sign
of a compensated transfer from [distant reflected differences](MIRROR.md)
after the loads rejoin. They get 81 of 93 ring decisions and
78 of 92 electric decisions right with later transfers disclosed.
Neither meter succeeds with the drive cut after the return.
The [relative timing check](OFFSET.md) exposes a failed
unit-gain comparison on the new recordings. A separate audit
accounts for the miss with the measured apparatus errors.
The earlier 576 starts pass the same check.

On [128 further starts](RETURN.md) the two receivers forecast
up to four openings outside all sending homes, with transfers
known only through the return. The correct pattern wins 267
of 523 comparisons. The threshold is 293. Holding the drives
fixed and drawing fresh ring errors would reach that threshold
about 16% of the time under the calibrated equation. These
records leave an independent depth unresolved. A [uniform
bound](RETURN.md#a-bound-for-any-background) limits single-contact
decoding from the first outside reading to 51.652% even with
perfect knowledge of the background.

A [different source](OPENING.md) changes three opening signs
together while preserving the charge history. With only the
first report disclosed, the receivers distinguish the signs
on 109 of 128 new starts outside the sending homes and 87 of
128 at least two steps away. Three steps remain unresolved.
The comparison supplies no travel time.

## Replay

The first panel follows [the frozen cut](DESIGN.md) at commit
`6ac6aeae2`. The [rotation comparison](ROTATION.md) at
`9f5783291` precedes generation of the second panel. The
[direction test](AXES.md) was fixed at `e463f260d` during
generation and before grading those readings. The reflection
plan at `03370c6c4` precedes generation of the third panel.
The timing plan at `751a0f092` precedes grading that panel.

Use a clean detached checkout of the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at `5e1371f8276a9b01989c3dbc855c178da660f31d`.
From the OPH root, point LDC at that checkout. Each generation
requires an absent output directory. Omit the generation option
to read a saved archive. Both manifests in each pair are checked
against the digests in [results.json](results.json),
[rotation.json](rotation.json) and [reflections.json](reflections.json).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.unison_spindle.surface_memory
python -B -m "$p.score" temp/surface-first --generate "$LDC"
python -B -m "$p.rotation" temp/surface-first --calibrate
python -B -m "$p.rotation" temp/surface-second --generate "$LDC"
python -B -m "$p.axes" temp/surface-second
python -B -m "$p.axes" temp/surface-second --controls
python -B -m "$p.reflections" temp/surface-mirror --generate "$LDC"
python -B -m "$p.offset" temp/surface-mirror
python -B -m "$p.audit_offset" temp/surface-mirror
python -B -m pytest -q model/candidate_laws/unison_spindle/surface_memory
cd Lean && lake env lean ../model/candidate_laws/unison_spindle/surface_memory/RadialCancellation.lean
~~~

For the earlier calibration check place the [public manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/spindle/manifest.json)
and the L2-41003 folder from the [Level 2 archive](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/spindle/zips/spindle-L2.zip)
in one directory. Its manifest SHA-256 is
`92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9`.
These are the original NumPy settlement records. From the OPH root
run `python -B -m "$p.boundary" PATH_TO_DIRECTORY`.
