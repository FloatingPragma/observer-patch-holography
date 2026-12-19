# Does the sign of curvature along every light ray decide whether the volume grows?

**Even requiring nonnegative null curvature in every direction leaves
two opposite answers.** The same four angular profiles, resting clocks
and assumed wall return can describe a growing or shrinking volume.
A single independent source reading at one radius could separate these
two descriptions.

[Derivation](PROOF.md) · [Bounds](bounds.py) · [Report](bounds.json)
· [Independent checks](test_bounds.py)

A [second pair with flat interiors through half the radar radius](CORE.md)
agrees even on every available causal path leaving and returning to
the centre within one wall delay. Their total volume changes have
opposite signs.

## 1 · Which history?

Use the [original settled Spindle deliveries](../../outside_survey/REPLAY.md)
for L3-1804, 2804, 3804 and 41004. Homes 0 and 1279 compare the
reports by their origin's active write, with the reference modular
increment $\pi/(6\log 3)$. The input here is the [angular fit](../SKY.md)
to the even labels in four windows of each history. The calculation uses
the [issued coefficients](../sampling.json). It adds no simulation or
observations. These tests leave the choice of a final law open.

## 2a · What does an observer read?

The observer has angular response estimates. The even-to-odd forecast
passes the absolute check on all four windows for L3-1804 and L3-2804.
The other two have misses. In every history the last window fails the
earlier-to-later forecast. Keep the geometric calculation conditional on
the chosen profiles.

Supply the same clock, angular calibration and one-way wall delay
$L=49.2320\ldots$ as in the [radial construction](../RADAR.md).
A write here means one active increment. Take light speed one.
The two interiors below interpolate **squared** radii between the
same cuts. These choices are model inputs. The comparison gives no
independent measurement of a radius or of the propagation speed.

## 2b · Two possible observations that would separate the interiors

In both descriptions the angular ruler stays positive away from the
centre. Every null vector $k$ satisfies $\mathrm{Ric}(k,k)\ge0$,
including oblique rays. Even the Einstein tensor gives a nonnegative
reading in every timelike frame before any vacuum term is included.
In each of the three intervals the volume
change has magnitude at least 0.00233 of $4\pi L^3/3$, with opposite
signs in the two cases. The metrics have a steep outer region. A
weak-field interpretation there would be unjustified.

* **One clock.** Retain the [proposed relay](../RELAY.md) at radar
  radius 45, with marks in directions 105 and 260 and prompt response.
  After the last cut the middle leg would take at most 6.977 writes
  in the shrinking case. A growing-case path arriving within seven
  would require at least 7.008, a contradiction. Thus only one would
  return within 97 writes. Three histories last that long after the
  proposed launch. L3-2804 ends too soon. The marks and the relay
  have no identified execution in these records.
* **One source.** At the same radius on the last cut, normalize a
  radial null vector $k$ to unit energy on the resting clock. The
  required $\kappa T(k,k)$ under exact null balance ranges from
  0.004683 to 0.004690 per write squared for growth and 0.005996
  to 0.006004 for shrinkage. These outward bounds hold at every
  angle. A common independent source estimate with total error and
  balance tolerance at most 0.000650 per write squared cannot fit
  both. This conclusion requires the same identified event, direction,
  clock and coupling. The widths here are arithmetic bounds on the
  examples, excluding physical calibration and detector uncertainty.

The [null route to gravity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2767)
requires **equality** to the same conserved source. Nine suitable
null directions recover that equality at a point for a symmetric
tensor up to the metric term. The [Lean composition](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L29)
also names the shared source with entropy, the independent scale,
the conservation identities, connected chart and vacuum reference.
A measured discrepancy on one ray would test a proposed pair of
geometry and source. Agreement on one ray alone cannot close the
full chain. Choosing the source from the metric would remove this test.

## Reproduce

After the [reader steps](../README.md#replay), run from the repository
root. The checks also work from a checkout with the saved reports.

~~~sh
d=model/candidate_laws/unison_spindle/optical_response/null_convergence
python "$d/bounds.py"
python -m pytest -q "$d"
~~~
