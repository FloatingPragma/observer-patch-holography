# An integer winding measured on the twelve-port cell

The complete adaptive repair-history test finds identical native histories on opposite-winding textures. A circular reference and covariant quadrupole controls resolve differences. The electric rotor remains silent on each unmarked texture. [Full-record test](record_charge/README.md) · [OW-01 research package](submission/README.md)

The paired-region experiment measures how the winding divides and places the same signed textures in the calibrated Coulomb instrument. Separately, every one-marker launch delivered an entire unit to one of two force balances. [Split surfaces, material sources and gauge implication](separated_caps/README.md)

**OW-01 is Partial.** Both simulated laboratories can resolve an indivisible unit of geometric winding on released Mamenas–Visser material. At the 90th native booking they read **+1 and −1** on conjugate circular preparations. An OPH seam connection accounts for the closed-loop phase. Oriented edge cancellation proves that a resolved winding on each closed component must be an integer. During a release this winding can change, and the native real-reference source meter gives the same response to the two signs. An elementary electric-charge identification is therefore still open. [Local detector banks](results.json) · [Finite winding proof](FaceWinding.lean) · [OPH seam holonomies](../../../../../Lean/Screen/SeamU1HolonomyClassification.lean)

| Source or release | Measured closed winding, lab A / lab B | What distinguishes the reading |
| --- | --- | --- |
| Native positive / negative circular texture at launch | +2 / +2 and −2 / −2 | All twenty oriented triangle phases contribute. The uniform real source reads zero. |
| Same two textures after one booking | +2 / +2 and −2 / −2 | Both textures receive the same actual contrast. |
| Thirty bookings | Unresolved in both labs | At least one face fails the visibility or branch-cut test. Its trials remain in the record. |
| Ninety bookings | +1 / +1 and −1 / −1 | Both positive-source intervals are contained in [0.8918, 1.1066] turns. Each contains exactly one integer. |
| Supplied two-mode unit standard | +1 / +1 | The open half of the same standard reads [0.4901, 0.5097] in both labs combined. Its boundary has uncancelled edges. |

At each vertex observers prepare a first-triplet circular polarization about its physical radial axis. The registered real rotations act independently at both delivered ends, with the contrast set by three new comparison banks. Each sign-reversed preparation has exactly the same conditional booking law. At each stop the readers bring three fresh vertex stocks to a Ramsey-controlled cyclic permutation. Its two quadratures measure \(\operatorname{tr}(\rho_a\rho_b\rho_c)\). For pure rays this is the product of the three pair overlaps around the face. Arbitrary local phase conventions cancel. A self-SWAP at each station bounds the trace-norm error from replacing the stock with its leading pure ray. The interval construction includes that error, both count quadratures and every face in the two labs at joint confidence of at least 99%, conditional on the public tape and calibrated interferometer. [Design and geometry](DESIGN.md) · [Reader and controls](__main__.py)

For a closed oriented mesh each directed edge phase appears once in each sense. The product of all normalized face amplitudes equals one. Their principal arguments therefore sum to an integer multiple of \(2\pi\). This excludes two closed objects each carrying one half of this measured geometric unit so long as the same nonzero-link and branch premises hold on each. It also demonstrates why measuring half the faces of one object is a different experiment. Conservation through an arbitrary release requires an admissible continuous interpolation. Here the released totals at the two resolved endpoints already differ. [Finite cancellation](FaceWinding.lean) · [Independent cyclic-permutation and orientation checks](test_winding.py)

On these same positive and conjugate stocks, compare all eight native SWAP booking words against real polarized, circular and opposite-sector standards. At launch, the opposite winding signs yield a zero difference against every real reference within 0.0035 activation probability. Using a circular reference resolves a difference of about one half. Reversing the reference reverses the difference. These records identify a polarization-dependent contrast and a quantized geometric winding. A conserved coupling of the same elementary object to an electric current is the remaining premise for OW-01. The separately calibrated fractional material impulse in OW-12 uses a marked constituent and a one-mark reference. Its charge standard has its own source. [Material charge measurement](../observer_metrology/charge/README.md) · [Conserved one-port meters](../observer_metrology/conserved_charge/README.md)

From the RER root run the detector replay, independent tests and the finite proof.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_01
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_01/FaceWinding.lean)
~~~
