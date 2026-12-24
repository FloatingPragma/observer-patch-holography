# Does the dipole turn too?

The [rotation comparison](ROTATION.md) restricts periods to
8 through 24 reports. The [direction test](AXES.md) uses the
first three angular components. Compare their fitted periods
directly to check whether the two tests share any modes.

**2a · Retrospective extension.** Use the same frozen calibration,
24 reports and directional slopes. Include each dipole for which
the fitted period p is at least eight and all four windows are
available. Centre window j on lag j p / 4. Average the measurements
with integer lags in ((2j−1)p/8, (2j+1)p/8]. The first hidden
opening has lag one. Require the opening following the last
reading. Use the electric check that pairs adjacent measurements.
Within a window the differences telescope. Project off the other
predictor over complete starts. Retain the original rotation
comparison alongside the extension.

The [96 starts](rotation.json) informed this question. Check
the two earlier sets of 288 starts used for the [clock
measurements](../reunion_clocks/FIELD.md) separately, with the
same rule on both. These recordings have served other comparisons.
Report signed estimates and conditional detector standard errors.
Compare to simultaneous two-sided 99% limits over the 16
comparisons on those two sets. Do not select a different period,
threshold or clock from the results.

**2b · Scope.** Require the same four positive directed responses
at both instruments on both earlier sets to extend the pooled
rotation result to the dipole. If the test fails, preserve the
distinct angular domains. This comparison uses Unison Spindle and the matched Loom control.
The final law has not been found.

## Which comparison transfers?

**No dipole or quadrupole enters the short-period test.** On
the 87 fitted prefixes of the 96-start panel the fitted dipole
period spans 44.11 to 57.90 reports and the quadrupole period
25.75 to 33.83. The 24-report upper limit excludes both.
Only 28 starts supply all four longer dipole windows. None of
their eight directed slopes is more than two detector standard
errors above zero.

**The dipole does not pass the rotation criterion on the earlier
sets either.** The 288 [local clock](../registration/local_turn.json)
starts supply 247 fits and 95 complete series. The 288
[reunion](../reunion_clocks/repeat.json) starts supply 254 fits
and 92 complete series. Each series has three dipole components.
These are estimates of signed slopes in the [same
convention](README.md#do-the-signs-reverse-and-return-on-a-separate-panel).
The ± figures here are one standard error.

| Signed predictor | Local loop | Local electric | Reunion loop | Reunion electric |
| --- | ---: | ---: | ---: | ---: |
| First quarter, P | 0.201 ± 0.039 | 0.250 ± 0.089 | 0.177 ± 0.039 | 0.029 ± 0.088 |
| Half, −L | −0.063 ± 0.052 | −0.156 ± 0.117 | 0.006 ± 0.053 | −0.151 ± 0.117 |
| Third quarter, −P | −0.131 ± 0.039 | −0.135 ± 0.088 | −0.102 ± 0.039 | −0.108 ± 0.087 |
| Full, L | −0.040 ± 0.052 | 0.093 ± 0.119 | 0.009 ± 0.053 | 0.075 ± 0.118 |

Only the two first-quarter loop slopes clear the joint limit
of about 3.42 standard errors. The third-quarter estimates point
against the expected reversal. None resolves the opposite sign
at that limit. The calculation tests these periods and this
reader. It leaves a different dipole response open.

For a window of width w, averaging loop readings divides the
meter variance by w. For the electric reader the internal
differences cancel. The two endpoint measurements give variance
$3/(w h k)^2$. Adjacent windows can share an endpoint. The
Bonferroni bound requires no independence between comparisons.

## Replay

[Reader](dipole.py) · [Clock records](../registration/LOCAL_TURN.md#replay)
· [Reunion records](../reunion_clocks/FIELD.md) · [Rotation records](README.md#replay)

Run from the OPH root with the three paired archive directories.
The output includes the input manifests and the pairs of slope
and standard error, in loop and electric order.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.unison_spindle.surface_memory
python -B -m "$p.dipole" rotation "$ROTATION"
python -B -m "$p.dipole" local "$LOCAL_CLOCKS"
python -B -m "$p.dipole" reunion "$REUNION"
~~~
