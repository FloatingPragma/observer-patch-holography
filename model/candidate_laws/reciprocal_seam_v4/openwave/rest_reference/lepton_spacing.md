# Can one clock reproduce the charged-lepton mass spacing?

**No assignment of the six resolved half-splitting bands works with one scale and origin.** Even using the electron and tau to set both constants, the closest assignment would put the muon at 153.14–153.27 electron masses. The laboratory value is about 206.77. This excludes a specific reading of the guide spectra. These experiments have no independent identification of any of the three species.

[All bands and nearest assignments](lepton_spacing.json) · [Calculation](lepton_spacing.py) · [Tests](test_lepton_spacing.py) · [What the archive contains](clock_coverage.md)

## 2a · Predicted reading

Use the [108 settings](mass_table.md) and the [pair at rest](pair_action.md) on Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The table names the eight holders on each path. The pair's terminal question is at 1370899719. All holders count two continuing writes per sweep. The archive supplies paths and initial reports. The interference measurements use supplied follow-up preparations.

Try m=A g+B, where g is half the angular splitting on the chosen stationary lines and the two constants are shared. This grants more freedom than a conversion from radians to eV. A common clock, one offset and even a single overall reversal of the ordering all cancel from

    F = (m_mu − m_e)/(m_tau − m_e) = (g_mu − g_e)/(g_tau − g_e).

The [NIST 2022 CODATA ratios](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) are m_mu/m_e=206.7682827(46) and m_tau/m_e=3477.23(23). Enlarge each by five quoted uncertainties in each direction. This gives the comparison interval .05917336… to .05921254… for F. The box is a sensitivity test, with no independence or coverage claim. The constants were known when choosing this test. We use the muon to check every possible assignment of the endpoints, so even a match would require a new prediction with the labels fixed.

## Exhausting the resolved measurements

The 36 four-seat crossings have opposite currents. Keep them as controls. The 72 stationary single-lower readings form four bands, each enclosing every individual port allowance over the nine paths and both conjugate field settings. The two paired readings use ±5 × 10⁻⁸ radians per sweep at the specified 10⁻⁹ rate tolerance. Group by the absolute detuning numerator |2f+3|. Pooling the two inventories assumes that both have the same reference.

| Calibrations allowed | Outcomes |
|---|---|
| One multiplicative factor only | The largest possible ratio is below 14.237. |
| Single lower, arbitrary common origin | Nearest F lies in .006577–.006597. |
| Paired only | Only two resolved bands. |
| Both inventories, either fixed detuning | All interval tests miss. |
| All six bands | Nearest F lies in .043780–.043788. |
| Reverse the entire scale | Nearest F lies in .035771–.035872. |

For each ordered triple of bands X,Y,Z, require resolvable endpoints X and Z. Include Y=X and Y=Z as conservative checks with independently varying values. This gives 20 distinct triples and 30 with a repeat in each orientation. For x<y<z the fraction increases with y and decreases with either endpoint. Use the extremes of the three intervals, clipped to ordered readings. [Exact rational tests](test_lepton_spacing.py) verify the corners. Planting the required intermediate reading yields a match. Shifting it by 1% removes that match.

For the closest positive assignment the endpoints are the weak pair and the strong two-seat line. The required middle signal is near **.009399 rad/sweep**. The nearest measured six-seat band is near .008324. The difference survives the propagated tolerances. This target depends on the chosen endpoints. It must never be used to select a particle and then claimed as its prediction.

A new inventory-dependent offset, unresolved substructure inside one band, different phase lifts, other continua or an independent rest-energy observable evade this particular comparison. Keep the eV and kg columns empty. The [moving-clock test](moving_clock.md) needs no species assignment.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.lepton_spacing"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_lepton_spacing"
~~~
