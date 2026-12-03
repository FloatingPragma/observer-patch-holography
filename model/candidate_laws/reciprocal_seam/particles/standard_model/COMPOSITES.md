# Can bound stocks generate a charged-particle mass hierarchy?

The [follow-up mass study](MASS_ASSIGNMENT.md) compares independently sampled creation gaps and momentum responses, scores competing mass rules on the same preparations, and adds mixed internal bands.

The [bound-pair recoil comparison](BOUND_PAIR_COLLISION.md) adds an independent colour stock to the release. It resolves transferred guide recoil and a bound-channel energy gain, then measures the effect of opening one additional native contact and tests held mass-shell predictions.

A single charged stock and its bound clusters have sharply different **inertias** on the same uniform guide. On the independently booked 30-port intercell circuit, the measured single, symmetric pair, triple and quartet inertias were **1.00002, 34.00074, 1,155.01 and 39,224.47** in the same units. Changing the two-stock weak symmetry to a singlet gave **32.00066**. In contrast, the separate zero-momentum energies ranged from 16.00 to 17.94. A slow collective translation can carry a large inertia even when the energy to make the bound cluster changes little. [All phase records and independent electron calibrations](composite-inertia.json) · [Reproducible experiment](composite_inertia.py)

Each source contains one lower weak stock and zero to three upper stocks, all on the vacant reference. The symmetric internal word superposes all positions of the single lower label. The antisymmetric two-stock arm prepares the weak singlet. Both preparations measure total electric charge −1 and zero colour. The preparations, mode projectors and homogeneous release are commissioned collider operations. The 18- and 30-port circuits follow the original Level 13 bookings. A ten-port local circuit supplies a third finite-size control. [Charged guide and source receipts](../../openwave/row_02/COMPACT_LEPTON_TAG.md) · [Local-guide register](../LOCAL_GUIDE_REGISTER.md)

## Separate measurements of energy and inertia

For $n$ occupied ports, a configuration with $b$ occupied–vacant boundaries has diagonal contribution $8.5b$. An antisymmetric internal pair on an occupied bond adds one unit. A hop contributes half a unit with the whole-stock exchange sign. We built this operator on all occupied port subsets and decomposed it by cyclic translation. The source in each sector is the lowest spectral line. Every line passes a direct residual check in the original occupied-address basis. At zero momentum, the bound states placed more than 99.60% of their weight on a contiguous cluster. The one-stock floor is 16, while all measured bound-sector minima remain below 18. Independent fragmentation into two of the examined separated nonempty clusters therefore costs more on this reference.

A Ramsey instrument compares the relative phase of the same particle-number sector at momenta $0$ and $k=2\pi j/L$, for $j=-2,-1,1,2$. Each arm issues $2^{21}$ simulated preparations at twenty-one exposures $1,2,4,\ldots,2^{20}$. The receiver unwraps the measured phases by doubling from the previous exposure. The joint 99% sampling bound is small enough to fix this winding on the declared initial frequency branch. A five-point difference gives the inverse band inertia. These error bars concern the simulated detector draws. The changes between circuit lengths also measure finite-step curvature errors. The unusually long exposures in this comparison are controlled spectroscopy of repeat preparations.

| Stocks and weak sector | Weak $T$ | $Y$ | 30-port gap | 30-port inertia | If the single inertia is calibrated to the electron |
|---|---:|---:|---:|---:|---:|
| One lower | 1/2 | −1/2 | 16.0000 | 1.00002 | 0.510999 MeV/$c^2$ |
| Two, singlet | 0 | −1 | 17.9375 | 32.00066 | 16.35196 MeV/$c^2$ |
| Two, symmetric | 1 | −1 | 16.94118 | 34.00074 | 17.37397 MeV/$c^2$ |
| Three, symmetric | 3/2 | −3/2 | 16.96970 | 1,155.01 | 590.1972 MeV/$c^2$ |
| Four, symmetric | 2 | −2 | 16.97054 | 39,224.47 | 20,043.24 MeV/$c^2$ |

The first calibration fixes only the electron scale. None of its held-out charged branches reproduces the muon at 105.6584 MeV/$c^2$ or tau at 1,776.93 MeV/$c^2$. The three-stock prediction stays between 590.19 and 590.22 across the three circuits. The symmetric three- and four-stock branches also have the wrong weak quantum numbers for copies of the ordinary lepton doublet. The two-stock singlet has the code charges of a right-handed negatively charged lepton. A massive Dirac-lepton interpretation would need a Higgs coupling joining the chiral sectors and a common physical mass in the receiving observer's fields. Their bare inertias differ by a factor of about 32. The test establishes a binding mechanism for large inertia and excludes these specific bare assignments. [Measured lepton benchmark](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) · [Gauge and matter branch](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex)

From the RER root run

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.composite_inertia --verify
```
