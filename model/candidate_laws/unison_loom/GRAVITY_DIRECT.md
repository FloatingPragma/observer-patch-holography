# Can the loop clock reveal a localized pull?

**2a · Observer measurements.** A changed clock response is detectable
in the pooled readings. Under the proposed identification, continuing
the unmodified height law gives **zero localized mass parameter**.
**1 · Repair.** A single load discrepancy has equal chances of ending
at either endpoint, even when their prior clocks disagree.
**2b · Agreement.** Neither result identifies a physical mass or an
independently calibrated free trajectory.

Homes 0 and 79 on L1 or 0 and 319 on L2 compare the [same eight
settlements](manifest.json). These are retrospective tests on the
originating homes' active writes, with no new simulations.
[Calculation](gravity_direct.py) · [Measurements](gravity_direct.json)
· [Independent checks](test_gravity_direct.py)

## A two-radius test

Take the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
section *What observers around a source read*. In units of a fixed
angular scale \(a\), let \(r\) be area radius divided by \(a\) and
\(m=\mu/a\). Suppose a static spherical vacuum has squared radial
gradient \(F=1-2m/r-kr^2\), with squared clock rates proportional
to \(F\). Match the angular calibration \(F(R)=1-R^2\) at \(R=3/4\).
Eliminating the common \(k\) gives

\[
 F(r)=1-r^2+mD(r),\qquad D(r)=2(r^2/R^3-1/r)>0\quad(r>R).
\]

At \(r=7/8\) the coefficient is \(254/189\). A squared outer-to-inner
clock ratio \(15/28\) therefore forces \(m=0\), by
[Exterior.comparison and absence](../../archived_laws/unison/proofs/openwave/row_26/Exterior.lean).
This result depends on the exterior and calibration hypotheses.
It does not exclude curvature of the background.

### Which part can the records test?

Keep every hexagonal offer, \(q=1\). At opening the [two contrast
paths](AXES.md) give \(w=n\cdot x\). Assign \(r=\sqrt{1-w^2}\)
about that reference. Use every offer with \(r>3/4\), with no radius
bins or exact repeat requirement. As a separate extension through
write 24 or earlier settlement use half the predicted doublet magnitude
for \(|w|\), from the [contrast and transaction replay](LAPSE.md).
The opening formulas are cross-checked. The extension needs the
nonlinear calibration and has no separate moving-station interpretation.

The measured complex report \(b\) never selects its own radius. In the
changed-response control its mean has squared magnitude \(4F(r)\).
The two Gaussian quadrature errors each have variance \(1/s=3\).
With \(N\) selected offers, \(B=\sum(1-r^2)\), \(D_*=\sum D(r)\),
the detector gives an exact conditional comparison

\[
 X=s\sum |b|^2\sim\chi'^2_{2N}\big(4s(B+mD_*)\big),\qquad
 \widehat m=\big[(X-2N)/(4s)-B\big]/D_* .
\]

This uses the [counter's intensity statistic](TICK.md) before thresholding.
Condition on the contrast and load records. Distinct ring errors are
independent and never select the stop. Invert the lower tail at 0.05
for a one-sided upper limit on \(m\ge0\). Retain negative estimates.
The last column gives the lower-tail probability under the fixed
change \(m=1/8\), keeping the same noise.

| Panel | N | Estimate | SD at zero | 95% upper | Control tail |
|---|---:|---:|---:|---:|---:|
| L1 opening | 75 | −.1185 | .1137 | .0726 | .020 |
| L2 opening | 366 | .0554 | .0519 | .1501 | .112 |
| L2 opening without 6093 | 278 | .1069 | .0607 | .2225 | .400 |
| L1 through 24 | 728 | −.0230 | .0383 | .0413 | .00013 |
| L2 through 24 | 6,395 | −.0058 | .0132 | .0161 | \(3.92\,10^{-21}\) |
| L2 through 24 without 6093 | 4,904 | −.0062 | .0149 | .0186 | \(6.01\,10^{-17}\) |

The panels overlap. Opening alone has limited resolving power. The
larger sample tests a response curve that the assigned radius already
expects. A new reference can occur on every ring. These limits apply
to that detector family only. No pair of physical stations was held
at the two radii around an independently prepared compact source.

## Can earlier ticks bias a transfer?

For each home count [ticks](TICK.md) at its least numbered incident
hexagon through the preceding active write. At each contact with one
vacancy or double and one neutral home, record which endpoint holds
the discrepancy afterwards. Include every active write through the
stop. When prior counts differ, call the endpoint with fewer ticks
slower. This is one predictable directional test, following the
[Tide comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_tide/MOTION.md).

| Panel | Writes | Solitary | Moved | Equal counts | Ended slower / unequal |
|---|---:|---:|---:|---:|---:|
| L1 | 58 | 1,201 | 592 | 857 | 169 / 344 |
| L2 | 362 | 11,326 | 5,715 | 7,000 | 2,131 / 4,326 |
| L2 without 6093 | 197 | 7,798 | 3,932 | 4,903 | 1,450 / 2,895 |

**Exact limitation.** In [Loom](law.py) both openings contain the
same directed electric signal. Subtraction cancels it. Conditional
on the history before this comparison, the remaining contrast has a
fresh fair sign. The double goes to the winning side, the vacancy to
the other. Both therefore end slower with probability \(1/2\).
Earlier transfers can affect subsequent fields and ticks. Changing
only the common signal cannot change this allocation for the same
noise draws and appointments. Conditioning on the current detector,
future survival or eventual path would not justify this argument.

On L2 the measured rate is **49.26%**. Fairness gains 28.16 nats
over a 55% slower preference and 15.32 over 45%. A 95% interval
for a common conditional probability is 46.43–52.09%. At \(k\)
slower outcomes in \(n\) eligible comparisons, the uniform mixture
of likelihood ratios against \(p\) is
\(\mathrm B(k+1,n-k+1)/(p^k(1-p)^{n-k})\). It is a nonnegative
martingale under \(p\) with skipped comparisons unchanged. Invert
at 20 to cover random settlement times. Omitting the longest
settlement is descriptive for this test. A load discrepancy has
no established geodesic calibration. The result leaves open the
motion of a separately identified excitation.

## What would suffice for a physical inference?

* In a regular static round description with zero cosmological
  term, **thm:two-exterior-balances** needs the rest balance through
  the source and exterior, plus one radial boost at each exterior
  location with no measured stress. Together they fix \(f=1-2\mu/r\)
  and the ratio of squared clock rate to \(f\). They predict inward
  acceleration \(\mu/r^2\) at release and a changing light bearing.
  The rest balance alone admits constant clocks on the same spatial
  geometry and no pull. Two radii alone do not supply the balances.
* A different sufficient test for extra static attraction is
  [shared_record_cold_pos](../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean).
  For the five directions of **thm:static-scalar**, establish the
  inventory first law, geometric area at matched volume, and full
  entropy balance with errors \(e_b,e_a,e_s\). If the omitted entropy
  is \(j_0(u^0)^2\) and \(j_0>4(e_b+\eta e_a+e_s)\), the excess
  static source is positive. With the weak round field hypotheses
  and positive enclosed contrast, **thm:record-newton-attraction**
  gives the pull. A complete implication would suffice even below
  direct detector resolution. The [inward acceleration comparison](../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean)
  assumes the mass-to-acceleration equations. It cannot supply them.

For a direct check, compare matched compact source and reference
preparations with independent energy, range and clock calibration.
In the weak pressureless exterior **prop:clock-echo-bearing** predicts
both a clock ratio and deflection \(4\mu/b_{\rm impact}\). The same
clock rates with unit optical index allow zero bending. Independent
light returns or a proved spatial balance distinguish those cases.
Loom's [entropy test](RIM.md) uses a statistical area, and the
[separate hand comparison](HAND_CLOCK.md) has little power on stationary
hands. Neither fixes this missing source-to-geometry comparison.

~~~sh
python -B -m model.candidate_laws.unison_loom.gravity_direct
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_gravity_direct.py
~~~
