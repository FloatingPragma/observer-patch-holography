# What a local clock return changes in the Coulomb field

**OW-20 remains locally Partial.** Reading the retained marker only when an independent signed clock returns produces the inverse square root of the screen Laplacian. On the intact 20-, 80- and 320-cell boards this reduces the held far-field errors to 10.30%, 3.90% and 6.44% of the calibration voltage drop. Both simulated laboratories still resolve every deviation. The one-cell inverse-hop result belongs to the original ungated reader. [Frozen clock protocol](DESIGN.md) · [All original-start counts and numerical comparisons](results.json) · [Earlier finite Coulomb result](../comparison_green/README.md)

## What each receiver compares

One sector marker starts at home. A reference run starts the same marker at one uniformly chosen port. A uniformly booked edge matching hands on the retained marker according to the measured sharp SWAP and two outgoing sector labels. At a uniformly chosen offer age the receiver reads its existing native dark-clock or, in another bank, the local sector. At each offer, two independent opposite-sector stock pairs also supply fair SWAP signs to a local signed counter. The receiver adds half their sum. It records whether the counter has returned to zero and whether it saw the marker or dark clock. Every original trial falls into one of the four dark/other and return/away categories. The same-pure-stock control produces only positive clock signs and returns only at age zero. Off home, that control leaves a common background and zero field differences. [Comparison and detector calibration](../comparison_green/instrument.py) · [Coincidence acquisition](__main__.py)

The ages include zero. For two fair signs per round the exact return probability at age \(t\) is \(b_t={2t\choose t}/4^t\). Let \(L\) be the actual unweighted incidence Laplacian, \(K\) the number of equally likely matchings, \(\alpha=1/(2K)\), and \(P=I-\alpha L\). Each matching averages the marker at disjoint pairs, so \(P\) is symmetric with spectrum in \([0,1]\). Independent signed and spatial comparisons therefore give the finite product entry \(b_t(P^t)_{x0}\). For a finite age window the counter can use a finite cycle longer than twice its maximum excursion. The preselected terminal equality test then produces exactly the same records as a signed integer counter. [Finite product and binomial recurrence](ClockReturnField.lean) · [Independent exact finite enumeration](test_field.py)

Subtracting the uniform reference removes the constant mode. On each remaining eigenvalue \(p<1\), the binomial recursion gives \(\sum b_t p^t=(1-p)^{-1/2}\). Thus the normalized return-gated stationary read is \(L^{-1/2}(\delta_0-\mathbf1/n)\). The unrestricted clock gives \(L^{-1}(\delta_0-\mathbf1/n)\). Local acquisition iterates the one-marker transfer and averages same-age coincidences. An independent integral of shifted Laplacian inverses reproduced the returned field to \(1.87\times10^{-12}\) at every tested port. A conservative finite-age and roundoff allowance is at most \(4.11\times10^{-8}\) in gated potential units across the four boards. [Forward propagation, tail bound and independent resolvent](field.py)

## Held inverse-distance predictions

For each row \(A\) and \(B\) of \(B+A/r\) use the first two radii. The signed discrepancy is the third reading minus that forecast, divided by the first measured voltage drop. The final column gives the outward-rounded envelope of two simultaneous 99% clock intervals. The local banks use \(2^{52}\) original simulated starts per source or reference setting, with the dark-clock gain calibrated in each laboratory. The same cohorts provide direct sector cross-checks. [Raw calibrations, every shell and both fitted arms](results.json)

| Cells | Near discrepancy at 1, 2 → 3, ungated / returned | Far calibration → held hops | Far ungated | Far returned | Far returned, two-lab envelope |
| ---: | ---: | --- | ---: | ---: | ---: |
| 1 | 0.00% / +7.05% | 1, 2 → 3 | 0.00% | +7.05% | [+7.040%, +7.067%] |
| 20 | −179.48% / −84.31% | 3, 5 → 6 | −18.77% | −10.30% | [−10.365%, −10.221%] |
| 80 | −183.84% / −85.04% | 8, 12 → 16 | −13.71% | +3.90% | [+3.674%, +4.132%] |
| 320 | −185.32% / −85.21% | 16, 24 → 32 | −24.98% | −6.44% | [−7.276%, −5.593%] |

For example, at the 320-cell held radius, lab A recorded 283,865,456 returned dark clicks from the home source and 331,878,231 from the uniform reference. Only 0.31167% of all ages return on this board. The source/reference dark-count difference gives a gated potential between −0.003864 and −0.003831. The two other radii determine the offset and amplitude used in its held comparison. On the external 512 × 512 square sheet, the same operator reduces normalized errors from −20.80% to +0.1180% at 8, 12 → 16, and from −20.61% to +0.0504% at 16, 24 → 32. Those are computed axis readings on the substituted geometry. [Board and square-sheet results](results.json)

## What a spherical bulk would give at the same owners

The signed counter supplies a line coordinate, independent refreshes and a common offer counter. It measures a slice of a product walk. The OPH three-dimensional shell theorem requires an independently identified radial current and shell area for the source. The registered unit sphere supplies angular coordinates for federation owners and an incidence check on every external seam. Its deposited radius \(R=1\) is a geometry unit. The separate light-pulse survey measures graph hops. [Finite screen Green theorem](../../../../../../Lean/Screen/DiscreteCoulombGreen.lean) · [Three-dimensional flux premise](../../../../../../Lean/Geometry/InverseSquareShellLaw.lean) · [Angular geometry and pulse ranging](../ranged_field/metrology.py)

For a point source on a round sphere in ordinary Euclidean three-space, a spherical harmonic of order \(\ell\) has regular interior potential proportional to \(r^\ell\) and decaying exterior potential proportional to \(r^{-\ell-1}\). Continuity and a measured unit normal-flux jump would give the boundary multiplier \(R/(2\ell+1)\), or \(1/[2\sqrt{\lambda_\ell+1/(4R^2)}]\) for \(\lambda_\ell=\ell(\ell+1)/R^2\). The curvature term follows from the radial equation. Its coefficient has no fitted parameter. [Separately frozen spherical diagnostic](SPHERICAL_DESIGN.md) · [Legendre generating function](https://dlmf.nist.gov/18.12.E11)

I evaluated this externally supplied radial response on all 20, 80 and 320 registered owner centers. The positive point source is at home. The reference chooses a point source uniformly among those same owners. At every non-home receiver the same-site reference contributes an identical divergent potential in the boundary limit. Taking receiver differences first cancels it. At interior radii \(7R/8\) and \(31R/32\) and their reciprocal exterior radii, an independent 1,024-mode calculation matches direct spatial potentials within \(4.5\times10^{-12}\) at every owner. The boundary-limit forecast, with its offset and gain fixed on angular bins 2 and 4, misses **all 18 held comparisons** on bins 3, 5 and 6 across three boards and both archived laboratories. The radial solve establishes the consequence of a supplied three-dimensional bulk. A native measurement of the corresponding radial flux and its electric coupling remains open. [Two-sided kernel and archived clock tests](spherical.py) · [Spherical receipt](spherical.json) · [Independent angular clock packet](../ranged_field/DESIGN.md)

Reproduce from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.clock_return_field --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.clock_return_field.spherical
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_20/clock_return_field
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_20/clock_return_field/ClockReturnField.lean)
~~~
