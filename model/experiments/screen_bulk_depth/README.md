# Clocked screen and bulk comparison

Compare the signed detector response between neighbouring echosahedra on 20-, 80- and 320-cell spheres. The source uses a normalized uniform stock over its three gateway ports. The receiver reads a normalized uniform profile over its nine interior ports against a held phase reference. A separate isolated blank contact supplies time through its sine and cosine port records. Equal exposure of the clock and signal is an apparatus choice. The plus and minus probabilities and their quiet complement are exact simulated expectations.

The Interval Echo arm uses its registered one-stock generator with degree compensation. The Reciprocal Seam arm sums the native blank contacts for a declared continuous test. Its [published protocol](../../candidate_laws/reciprocal_seam/SPEC.md) uses booked full transfers. For either continuous arm, the difference between the plus and minus probabilities is the real part of the phase-referenced transfer amplitude.

For the assignment of the two port profiles to fixed orthogonal radial profiles, an additive product wave has zero signed quadratic coefficient across this comparison. The native coefficient is the number of two-hop paths divided by $4\sqrt{27}$. Both laws have the same coefficient on every checked gateway. Along an asymmetric gateway the two-profile transfer block has distinct singular values, so the discrepancy persists under local changes of radial basis and a common shift of the reference energy. [Exact two-law checks and finite-wait records](results.json)

The spectral test infers the constant and first nonconstant angular profiles from the native neighbour chart. It uses the same two port profiles as preparation and detector windows. On each refinement it uses three clocked records to fit the dominant-line prediction for the fourth. The fourth detector time series and interleaved waits are held aside. Even when the dominant frequencies are close, the inferred single-line model misses the distributions of held outcomes. The separate controls test separable and branch-dependent angular operators with supplied depths and a common clock. [Native spectral and detector measurements](spectra_results.json) · [Product-wave controls](control_results.json)

## Reproduce

From the RER root, with Python, NumPy and SciPy, write fresh outputs to a scratch directory.

```sh
python -B -m model.experiments.screen_bulk_depth.check --output /tmp/screen-depth-check.json
python -B -m model.experiments.screen_bulk_depth.spectra --out /tmp/screen-depth-spectra
python -B -m model.experiments.screen_bulk_depth.controls --out /tmp/screen-depth-controls.json
```

The spectral command also writes the full clock and detector probability arrays. The conclusion concerns the tested local two-profile radial attachment. The finite Einstein implication uses separate matched area, modular and stress measurements and their consistency and refinement bounds. [Einstein tower and smooth field theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
