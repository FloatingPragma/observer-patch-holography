# Row 14 · Does a neutral centre become positive on its own?

**Registered v4 · Open locally · Expected 🚧.** [Evidence and replay](../REVIEW.md) · [Criterion](../../../../evaluation/EVIDENCE.md#ow-14)

Measure the three regional charges of the first nine by differencing the links after occupied ranks 3, 6 and 9 with zero incoming field. The compensator is still untouched through count two. Use the same preparation as [row 13](../row_13/README.md). Compare the original coherent minority amplitudes −1, 2, −1 with equal coherent amplitudes −1, 1, −1 after normalization. Then mix the three minority locations equally while retaining each placement superposition. Also copy all sharp labels between contacts on separate equal-weight trials.

| Neutral nine in units of e | Left | Centre | Right |
|---|---:|---:|---:|
| Original launch | −.166667 | +.333333 | −.166667 |
| Original after two counts | −.082633 | +.164248 | −.081616 |
| Equal starting weights | 0 | 0 | 0 |
| Equal coherent after two counts | +.000818 | −.002817 | +.001999 |
| Equal mixture after two counts | +.000163 | −.000654 | +.000491 |
| Copied equal control after two counts | +.000163 | −.000326 | +.000163 |

The [initial mean identity](../../research/group_records/Reading.lean) uses the supplied weights. The [full calculation](../../research/group_records/profile.json) keeps every trial. On the same signed input the mean central charge times the simultaneous three-pair pass indicator is +.063771 e. For the equal coherent input it is −.0010471 e. For the equal mixture it is +.0000348 e. Selecting only passes can reverse the sign of the full-ensemble answer. A calibrated absolute error below .00032 e per mean would separate the small unfiltered negative mean from zero.

Changing only the weights with all relative signs retained suffices to reverse the central mean. Removing coherence between minority branches changes the size again. A regional profile on a path still needs an identified physical radius. Derive why a particular source is selected, then recover the neutron and proton on the [same mass reference](../row_15/README.md).

## Which comparison would select the weights?

The earlier [tag comparison](../../research/colour/README.md#what-the-weak-tags-add) and [filtered preparation](../../../reciprocal_seam/openwave/row_14/camera_release/README.md) give a reason to test (−1, 2, −1). If a pure vector of minority amplitudes has zero sum **and** is even under exchanging the outer groups, it is necessarily proportional to (1, −2, 1). Reflection symmetry of the probabilities alone is weaker. The odd vector (1, 0, −1) also has symmetric probabilities and zero sum. Selection of the even channel in the earlier comparison is supplied. The registered release has yet to establish that selection for the observed source.

The first equal coherent control above has a nonzero sum. Repeat with the [two cyclic alternatives](../../../reciprocal_seam/openwave/row_13/uniform_source/DESIGN.md), proportional to (1, z, z²) and its conjugate for z = exp(2πi/3). Both have zero sum and equal probabilities. On the same v4 path at count two their central means are −.00199634 e and −.00147438 e. Their equal mixture gives −.00173536 e. An [independent calculation](../../research/group_records/test_adjacent.py) gets the mixture mean by averaging the even and odd zero-sum inputs, the same projector divided by two. This checks the source ambiguity within the zero-sum plane without assuming either cyclic phase is selected.

A useful joint test for 13 and 14 is therefore to measure the zero-sum and outer-exchange signs before reading the profile. Keep both sign outcomes and their absolute frequencies. A forced even branch would explain the source weights, with persistence and the independent mass comparison still to prove.
