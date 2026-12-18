# How long can eight modes predict the reports on their own?

**2a · Observer measurements.** A driven wave on a smooth sphere,
initialized from the first opening, improves on both frozen magnetic
response and transfer-only motion through write 4. Its errors are
detectable on some subsets already then. By write 8 the combined
readings disagree on both levels. The low modes carry useful short
forecasts without following the microscopic links, with a limited
range of accuracy.

[Reader](short_wave.py) · [All scores](short_wave.json) ·
[Checks](test_short_wave.py) · [Surface calibration](SURFACE.md)

## What the wave sees

**1 · Repair and 2b · agreement.** Use the [eight unchanged settlements](manifest.json).
Homes 0 and 79 or 319 agree on the active reports. Work retrospectively
from the originating journals. Read the first contrast on each seam
and the load transfers at each write being forecast. No new simulation.
Use the supplied angular chart, the measured-contact order and an
interval \(h=1/3\) per write. There is no conversion to proper time.

Use the two complete lowest nonconstant bands from **SURFACE**.
At opening multiply the six or five initial turns around each corner
in the recorded order. Compute \(g_0\) by projecting the oriented
\((2\Im\operatorname{tr}_3-3\Im\operatorname{tr}_2)/5\) from those
products. This uses the [declared pulse calibration](AXES.md).
It uses **none** of the reported traces. Set \(p_0=0\).
Thereafter discard the links. Only the eight projected transfer
coefficients \(J_t\) enter each update. Current at write \(t\) is
provided for its closing forecast. The wave cannot anticipate future
transfers. Unlike the [nonlinear forecast](surface_forecast.py), it
receives no recomputed magnetic drive after the opening.

Take the dipole wavenumber \(k_1\) of the received mesh, \(R=\sqrt2/k_1\)
and \(k_\ell=\sqrt{\ell(\ell+1)}/R\). Thus \(k_2=\sqrt3\,k_1\), even
when the mesh has a different ratio. Let \(a_t=g_t/k\) componentwise.
Between transfers the field built from a and the eight smooth real
harmonics satisfies the ordinary massless wave equation
\((\partial_\tau^2-\Delta_{S_R^2})a=0\). Set \(p=\partial_\tau a\).
At the start of an interval add \(J_t\) to p. The exact solution at
the next write is

\[
\binom{p_{t+1}}{g_{t+1}}=
\begin{pmatrix}\cos(hk)&-\sin(hk)\\\sin(hk)&\cos(hk)\end{pmatrix}
\binom{p_t+J_t}{g_t}.
\]

Forecast the opening electric average, magnetic report and closing
electric report by \(p_t,g_t,p_{t+1}\), in that order. This choice
initializes a from the nonlinear opening. The weak alternative
initializes it from \(x_0\), the projected first seam contrasts.
The code tests independent matrix exponentials, forbids link evolution,
blanks the detectors and later contrasts, and cuts the input prefix.

## Held measurements

Use L1 to explore the closure. A constant offset \(g-kx\) under
symplectic Euler and the exact wave gave similar scores there.
Also explored the projected derivative of the initial loop response
under central turns and its scalar trace average. Neither improved
the write 2–4 joint loss on L1. Freeze the exact continuum equation,
its controls and the six windows before scoring them on L2.
These measurements were previously studied for other questions.
No clock, frequency or gain was fitted to the reported outcomes.

Skip write 1 altogether in scoring. Include every subsequent available
write through the stated endpoint or earlier stop. Given the contrast
and load records, the two electric errors have independent variance
\(1/s\), \(s=1/3\). The magnetic variance is
\((13/25)(V^\top V)_{jj}/s\) for the projection V in **SURFACE**.
The orthogonality and noise law are instrument inputs. Report nominal
upper tails for the squared sum of errors in these noise units.

| Last write | L1 χ² / count | L2 χ² / count | L2 tail | L2 tail without 6093 |
|---:|---:|---:|---:|---:|
| 2 | 110.34 / 96 | 101.07 / 96 | .342 | .354 |
| 3 | 218.82 / 192 | 209.00 / 192 | .190 | .186 |
| 4 | 309.64 / 288 | 324.81 / 288 | .0668 | .0464 |
| 8 | 739.14 / 624 | 791.28 / 672 | .000978 | .00304 |
| 12 | 1054.29 / 840 | 1422.27 / 1056 | \(2.73\,10^{-13}\) | \(1.30\,10^{-9}\) |
| 24 | 1799.23 / 1272 | 3826.11 / 2208 | \(2.72\,10^{-90}\) | \(7.80\,10^{-64}\) |

On L2 through write 4 the opening, magnetic and closing tails are
.309, .490 and **.0193**. The quadrupole tail is .0426. L2-8093 alone
gives .00125 on the joint comparison. These checks overlap. The
combined tail cannot certify exact agreement.

For a quantitative approximation error, let \(b\) be the vector of
unknown conditional mean discrepancies in detector SD units. The loss
has noncentral chi-square distribution with \(n\) degrees of freedom
and parameter \(\|b\|^2\). Solving for the parameter giving lower
tail .05 yields a one-sided 95% upper bound on \(\|b\|/\sqrt n\).
On the fixed L2 write 2–4 panel this is **0.544 detector SD**. It is
a bound on the pooled RMS, without simultaneous coverage for subsets
or other windows. The L1 scores are exploratory.

## Which comparisons distinguish propagation?

For each change below, positive gain favours the wave. The gain is
half the alternative loss minus half the wave loss. If the wave means
are correct and d is the change in forecast in noise units, the gain
is normal with mean \(\|d\|^2/2\) and SD \(\|d\|\).

| Change | L2 gain in nats, writes 2–4 | Expected ± SD |
|---|---:|---:|
| No current | 19.25 | 17.19 ± 5.86 |
| Current only, magnetic zero | 16.21 | 25.32 ± 7.12 |
| No force, keep initial magnetic reading | 13.35 | 11.88 ± 4.87 |
| Constant magnetic force from opening | 7.52 | 4.50 ± 3.00 |
| All means zero | 23.55 | 30.32 ± 7.79 |
| Dipole frequency for both bands | 1.97 | 2.01 ± 2.01 |
| Half speed | 4.87 | 3.12 ± 2.50 |
| Double speed | 3.91 | 10.93 ± 4.67 |
| Weak initialization | −0.64 | 14.29 ± 5.35 |
| End-of-write kick | −0.11 | 1.32 ± 1.63 |
| Symplectic Euler | −0.79 | 0.20 ± 0.64 |

Weak initialization loses 63.34 nats on L1 but slightly wins on L2,
2.79 SD below the wave prediction for that contrast. Timing and the
frequency ratio remain weakly distinguished. The result supports a
bounded, driven two-band description. A unique propagation speed,
unresolved angular modes, a relativistic refinement limit, and a
nonzero quantum action each require further evidence.

~~~sh
python -B -m model.candidate_laws.unison_loom.short_wave
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_short_wave.py
~~~
