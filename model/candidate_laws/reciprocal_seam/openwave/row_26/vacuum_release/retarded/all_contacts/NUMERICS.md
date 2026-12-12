# Equal work on three driven contacts

At a range of 32 face pitches the change from the two outer contacts points **inward at release 334 and outward at release 442**. The source owners can remove their isolated phase drift before each contact. Then all 15 tested changes point inward. The size of that response depends on the release time even on the plateau.

[Two-band results](results.json) · [Replay](compare.py) · [Checks](test_compare.py) · [Analytic limits](NOTE.md)

## What is compared

Use the [four-owner source](../source/NOTE.md) with the three contacts driven at equal exposure per comparison. Relative to the reference $(1,0,1)$, the central bank $(1,-1/4,1)$ changes the middle work by $F_A/16$. The outer bank $(7/8,0,7/8)$ changes each outside work by $F_A/32$. Both changes sum to 0.0600321361 exchange units. In the zero-rate derivative the product rule adds the three individual contact responses, with weights set by those local changes. This calculation keeps the remaining charge words in each contact's detuning and in the stopped receiver's calibration.

Choose each of six central edges and each of its two mirror placements on fresh copies. Owner $B$ collects the isolated one-comparison outer odd probabilities at phase settings $0$ and $\pi/2$. They are 0.00992384487 and 0.24498426737 on the first band. The angle of the two readings $1-4P_{\rm odd}$ gives $\Omega=0.02088921762$ radians per field record. The other outside edge agrees. The calibrated schedule undoes that isolated drift at every source appointment. All cross phases between the source and probe are retained. The receiver uses the [six-site release from rest](../RECOIL.md) at the stated count $T$ on its own comparison clock. Its averaged velocity is zero to numerical precision. The smallest measured inverse recoil eigenvalue exceeds 0.1629 in the exchange-hand calibration.

For a band starting at $B$, use receiver centres $(B,0)$, $(2B,0)$ and $(B,B)$ in the oblique basis of the [regular-chart calculation](../release/mesh.py). The first two release times in each band use the same two plateau conventions as that calculation. The extra $T=442$ check explores a later time inside the smaller mesh's available range. It is a follow-up to the observed timing variation. This replay samples individual releases. The seven-time filter in the analytic argument is a separate statement.

## Finite comparisons

Each entry is the inward acceleration derivative per unit opening work divided by the predicted leading $C_*/R^2$ of the corrected drive. A negative number means outward. The middle contact has zero isolated detuning, so its two schedules give the same result.

| Band | $T$ | $R$ | Middle | Outer bare | Outer corrected |
|---:|---:|---:|---:|---:|---:|
| 32 | 334 | 32 | 0.99566 | 11.90092 | 1.11230 |
| 32 | 334 | 64 | 0.99859 | 11.22557 | 1.00490 |
| 32 | 392 | 32 | 0.99570 | 4.42667 | 1.17779 |
| 32 | 442 | 32 | 0.99573 | −65.60922 | 1.24615 |
| 48 | 500 | 48 | 0.99806 | 20.01554 | 1.07732 |
| 48 | 500 | 96 | 0.99952 | 13.18803 | 1.00367 |
| 48 | 588 | 96 | 0.99957 | −26.90878 | 1.00732 |

The larger outer deviation at short range comes from the mixed phase term. Dropping that term as a diagnostic changes the 1.24615 entry to 0.99660. The physical prediction retains it. In [the complete record](results.json) each group of ratios lists middle, bare outer, corrected outer and this diagnostic, in that order. The last axis follows the three listed centres. The signed derivatives before division by $C_*/R^2$ are in face pitches per squared probe exposure, source rate and unit work.

These are simulated mean derivatives on regular charts with extrapolated initial potential and covariance, using periods $n,2n,4n$ at $n=1024,1408$. The middle results agree with the [separate stopped-probe replay](../release/recoil.json) on the shared settings. The tests also check an independent resistance formula for the isolated drift and sum the four signed orders directly on a smaller chart. These are numerical checks with no finite-count precision estimate or certified mesh error. Equality of the leading coefficients is an asymptotic claim. The finite responses can differ. Neither the isolated phase correction nor the comparison of tag recoils identifies a universal attraction of freely moving bodies.

From the repository root with the research Python environment run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.all_contacts
python -B -m "$m.compare" --verify
python -B -m pytest -p no:cacheprovider -q -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/all_contacts
~~~
