# The OPH discrete screen and the cosmological constant

The original Planck benchmark and the independent distance-and-age scale test each select **level 202** as the sole uniform fourfold icosahedral screen on the stated branch. Its capacity has decimal exponent **122**. The flagship and vacuum papers give the screen formula explicitly. A separate distance and galaxy-clock comparison here returns the same unique integer without using the Planck cosmological parameters or a calibrated sound horizon. The source rule that chooses a physical level and the operational conversion of its records into proper horizon area are distinct from this astronomical determination. [Flagship screen construction](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L1) · [Vacuum and expansion theorem](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L401)

The cosmological simulator now uses this observation-selected integer as
its carrier premise. Run `python -m model cosmology` from the repository
root for the exact census and conditional postdictions. With the displayed
area assignment, the vacuum horizon time is 17.6920 Gyr. With the Planck
matter fraction 0.3153 on the stated flat dust-plus-vacuum clock history,
the present expansion rate is 66.7912 km/s/Mpc and the elapsed proper
time of a comoving observer is 13.9183 Gyr. The 4.284-standard-deviation
amplitude discrepancy remains part of the calibration record.


The precision comparison depends on how observers relate spectral redshift to clocks. Standard CMB data by themselves put level 202 only 0.35 posterior standard deviations below the mean. Adding BAO gives 4.28. A fitted spectral change predicts a standardized event-duration stretch of 1.9804 at measured redshift one. Allowing that change and including the independent supernova width measurement puts the level 1.45–1.82 posterior standard deviations below the mean, depending on how population drift is modelled. The native two-clock experiment measures different return times, and the identification with astronomical clocks remains open. [Measurements, finite clock check and replay](observer_comparisons/README.md)

## Which integer?

The whole-screen construction begins with 20 faces, replaces every face with four children at each level and assigns physical area $P_\star\ell_P^2$ to each carrier cell. Identifying the total area divided by $4\ell_P^2$ with one de Sitter horizon entropy gives $N_L=5P_\star4^L$, $\Lambda_L\ell_P^2=3\pi/N_L$ and $H_{\Lambda,L}=c\sqrt{\Lambda_L/3}$. The latter halves on every successive level. These are conditional physical predictions at fixed L. The displayed gauge-width branch gives $P_\star=1.6309682414$; physical map selection and the lab coupling comparison are documented in the closure paper. The numbers use the adopted Planck length $1.616255(18)\times10^{-35}$ m. Its contribution alone gives relative standard uncertainty 0.00223% in the SI value of Λ. [Area interpretation](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L2467) · [Gauge-width calculation](../../../../../../paper/tex_fragments/CLOSURE_PRINCIPLE.tex#L33) · [CODATA length](https://physics.nist.gov/cgi-bin/cuu/Value?plkl)

| Level | Capacity (nats) | Λ (m⁻²) | Vacuum rate (km/s/Mpc) |
| ---: | ---: | ---: | ---: |
| 122 | 2.30534 × 10⁷⁴ | 1.56501 × 10⁻⁴ | 6.68142 × 10²⁵ |
| 201 | 8.42314 × 10¹²¹ | 4.28329 × 10⁻⁵² | 110.535 |
| **202** | **3.369254034 × 10¹²²** | **1.070822795 × 10⁻⁵²** | **55.26745** |
| 203 | 1.34770 × 10¹²³ | 2.67706 × 10⁻⁵³ | 27.6337 |

Planck's published flat-ΛCDM central parameters $H_0=67.36$ km/s/Mpc and $\Omega_\Lambda=0.6847$ imply $N=3.31259\times10^{122}$ and $\Lambda=1.08914\times10^{-52}$ m⁻². The level-202 value of Λ is 1.682% lower, within the benchmark's approximate 2.7% uncertainty. The dimensionless screen value is $\Lambda_{202}\ell_P^2=2.7972892117\times10^{-122}$. [Planck cosmological parameters](https://arxiv.org/abs/1807.06209) · [Full calculation](results.json)

### How much can the area calibration move the rate?

At fixed level and Planck length, $H_\Lambda$ is proportional to
$P_\star^{-1/2}$. Assigning the whole shift to the proper area per cell,
matching the Planck acoustic angle at the supplied central matter densities
would require $P_\star=1.60557$ instead of $1.63097$. Matching the central
vacuum amplitude of the ordinary flat DESI BAO + CMB fit would require
$P_\star=1.53731$. The latter is a 5.74% reduction in effective horizon
entropy at the same cell count. [Fixed-density acoustic comparison](observer_comparisons/NATIVE_CLOCK.md#one-cmb-anchor-and-held-acoustic-distances) ·
[Joint posterior](posterior.json)

If the displayed grain relation $P_\star=\varphi+\sqrt{\pi}/A_T$ still
gives the horizon area per cell, a positive inverse coupling $A_T$ implies
$P_\star>\varphi$. This bounds $H_\Lambda$ below 55.48791 km/s/Mpc, a
maximum increase of 0.40% over the displayed rate. The full central 95%
interval of the joint flat fit maps to $P_\star$ values of 1.49814 to
1.57866, all below $\varphi$. Shifts of that size through area alone
require a different identification of the physical area or horizon entropy.
The finite horizon theorem makes both readback premises explicit.
[Grain relation](../../../../../../paper/tex_fragments/CLOSURE_PRINCIPLE.tex#L28) ·
[Finite horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L55)

The archived continuous repair-pricing and electroweak proposals provide a historical comparison. Using their own source pixel, finite presence, Poisson, RC-LOAD and the electroweak baseline give fractional levels 201.98329, 201.98503, 201.98566 and 202.03405. Every branch lies in the logarithmic nearest-level basin $[N_{202}/2,2N_{202}]$. None of their exact central capacities equals $5P4^{202}$. RC-LOAD is 1.9684% lower and the electroweak bridge is 4.8340% higher. A physical rounding or finite-band law would have to specify how either continuous output selects a permitted sphere. The source documents explicitly identify the branches as conditional and target-exposed. [Pricing input](../../../../interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json) · [Other source branches](../../../../../../code/capacity_readback/manifests/n_closure_branch_certificate.json)

## A sound-ruler-free test across every level

Assume flat expanding Friedmann evolution, constant vacuum, conserved pressureless matter, a common comoving drag ruler, and the galaxy age/spectral readout in the paper. Write $H(z)=H_\Lambda\sqrt{1+\mu(1+z)^3}$ with $\mu\ge0$. For the lowest and highest DESI DR2 radial BAO bins, $R=D_H(0.51)/D_H(2.33)$ cancels both $H_\Lambda$ and the sound ruler. Invert the Gaussian contrast $d_1-Rd_2$ with its published covariance (Fieller's interval). This determines the allowed matter-to-vacuum ratio through $\mu=(R^2-1)/[(1+2.33)^3-R^2(1+0.51)^3]$. The reported distances are 21.86295 and 8.63155 in drag-ruler units. [DESI DR2 measurements](https://arxiv.org/abs/2503.14738) · [Released distance means and covariance](https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2)

The lowest DESI DR1 differential-age reading is $88.48\pm0.57_\mathrm{stat}\pm12.32_\mathrm{syst}$ km/s/Mpc. The model supplies the dimensionless age $H_\Lambda t(z)=(2/3)\operatorname{asinh}([\mu(1+z)^3]^{-1/2})$. Apply the same continuous piecewise-linear fit to the 53 retained Figure 5 bins, with the published breakpoints. This yields the absolute rate $H_\Lambda F(\mu)$ measured by the first slope. The implementation constructs its weights in exact rational arithmetic. On the allowed shape interval, outward interval arithmetic verifies monotonicity of $F$. For the 99% joint interval $F$ runs from 1.30189 to 1.56077. Each survey gets half of the total error probability. A union bound requires no assumption about inter-survey correlation. Coverage is conditional on the published Gaussian errors, the retained-bin window and the stated cosmological and tracer model. The quoted figures exclude unmodelled systematic errors. [Loubser chronometer measurement, Figure 5 and equations 4–6](https://arxiv.org/html/2511.02730v1) · [Window construction and estimator](../../../../../../code/capacity_readback/level202_chronometer_windows.py#L21) · [Analysis](analyze.py)

| Joint coverage at least | Allowed matter/vacuum ratio | Allowed vacuum rate (km/s/Mpc) | All allowed integer levels |
| --- | ---: | ---: | --- |
| 95% | [0.28116, 0.48855] | [39.926, 87.970] | {202} |
| 99% | [0.26411, 0.52951] | [34.508, 94.555] | {202} |

Monotonicity excludes every integer outside the neighboring levels. This determines the ordinal from independent astronomical inputs on the proposed family. Selecting the thermometer window and the end redshifts used published data and followed an existing level-202 hypothesis. The general inference and the exact level monotonicity are checked in Lean. [Protocol](DESIGN.md) · [Finite certificate](LevelSelection.lean)

The exact amplitude also faces a sharper test. With the supplied Planck drag ruler 147.09 Mpc and one freely calibrated total-matter amplitude, all 13 DESI DR2 distances and their full covariance give $\chi^2=21.466$ at L=202 for nominally 12 degrees of freedom (nominal $p=0.04396$). Levels 201 and 203 give 6636.50 and 867.96. The DESI BAO plus CMB flat-ΛCDM posterior gives $\Lambda\ell_P^2=(2.96770\pm0.03978)\times10^{-122}$. The screen amplitude lies **4.284 posterior standard deviations below** that mean. This posterior shares CMB information with the original selection. The weighted summary and the source paper describe that distinction. A coarse integer match and a precision amplitude test answer different questions. [Joint posterior and comparison in the vacuum paper](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L307) · [DESI parameter chains](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.html) · [Profiles](results.json)

An independent calculation reads all **59,891 rows** of the four official flat-$\Lambda$CDM BAO+CMB chains. For each row it evaluates $3\Omega_\Lambda H_0^2\ell_P^2/c^2$ with that row's joint parameters and its released weight. It gives $(2.96770360\pm0.03977658)\times10^{-122}$ and a level-202 offset of **−4.28429 posterior standard deviations**. The central 95% interval is $[2.88997,3.04530]\times10^{-122}$. With the canonical pixel fixed, every integer level lies outside this interval. Each individual chain gives an offset between −4.35 and −4.19. Excluding the first 10% or 25% of each chain as a sensitivity check gives −4.28929 or −4.28367. Only nine released rows fall at or below the screen value. They carry 20 of 169,444 weight units and all occur in the first tenth of their chain. The central shift is stable under truncation. The few tail samples give little precision on a tail probability. All four full upstream file hashes were verified before retaining the three columns needed for an offline replay. [Per-chain results](posterior.json) · [Independent posterior calculation](posterior.py) · [DESI release](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.html)

## What the formation observers actually record

The registered Mamenas–Visser formation preparation supplies a native binary projective sector herald at every port. All 12 per cell are independent fair signs in the preparation law. The sector effects are preserved through all later native services, even with adaptive settings. Each cell can report the parity of its twelve heralds using only the distributed local records. It survives every port relabeling. Level 2 and level 6 USB records contain **all 16** four-sibling parity words. Level 6 contains all **4,096** individual cell words among 81,920 cells. The archive stores the first herald. Its reader infers sector persistence from the proven service property. The counts concern first-herald records from the actual mounted archive. [Formation protocol](../../../../../experiments/mamenas_visser_formation/tables.py#L64) · [Native conservation theorem](../../row_04/uniform_release/SectorHistory.lean#L5) · [Archive reader](../../../../../experiments/mamenas_visser_formation/reader.py#L60)

For a federation whose observers can pool every parity, the joint support on $C$ cells has $2^C$ words. If the sender can prepare the independent parities, this also lower-bounds its zero-error message alphabet. Even granting every simplicial relabeling of the whole connected triangular sphere, each orbit contains at most $6C$ words. Fixing one fully flagged triangular face forces the automorphism on its adjacent triangle and, by connectedness, on the whole surface. The number of flags is $6C$. With $C=20n$, $120n\le128^n$ for $n\ge1$ by induction. Thus the number of distinguishable parity patterns is at least $2^{13n}$, or **0.4505457 nats per cell**. Exact enumeration of the 120 automorphisms of the archived 20-cell dual graph gives **9,436** binary orbits and **0.4576144 nats per cell** at level zero.

The proposed canonical-area allocation is **0.4077421 nats per carrier cell**. The jointly readable unrestricted parity census exceeds that allocation at every uniform level even after the relabeling quotient. Addressed capacity from one freely prepared parity per cell is larger by a factor of **1.69996**. With the initial sector word held fixed, native bookings leave just one possible payload on this alphabet. Distinguishing possible source heralds, joint readout and endogenous writing matters physically. This tests the direct identification of *all* those records with the cosmological horizon count. A narrower observer-accessible algebra, restrictions on writing or a different carrier-to-area identification can enter a horizon theorem. The flagship already explains the distinction between the canonical area allocation and an autonomous carrier register. [Independent count and raw USB hashes](results.json) · [Physical area and record algebra](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L2467)

The registered native service acts on a supplied level. For every finite level the specified formation has nonzero probability of heralding only first-triplet x preparations. Their self and inter-port SWAP signs are then positive, with zero subsequent contrast. This is an explicit admissible history of the registered preparation on each level. Global census distinguishes their sizes; the transition law allows them all. A mechanical cosmological selection could come from an additional source-level closure or physical horizon condition. The OpenWave criterion asks for that mechanism before crediting Λ as intrinsic. [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion)

## Archived pricing and the two-clock test

With the same source certificate in the continuous price and the integer screen formula, the price corresponds to depth **201.985659**. The continuous root lies strictly between two whole levels. An independently decoded microscopic repair bit establishes a native information writer; the extensive information density alone gives no size dependence from which to choose the horizon. The separate spectroscopy experiment sends a repeatable transition and a polarization transient along the same gateway, including a small intrinsic blueshift superposed on a supplied common expansion. [Intrinsic pricing and native writer](intrinsic/README.md) · [Same-path measurement and population comparison](../spectral_duration/README.md)

## Reproduction

From this directory with the formation USB mounted, the commands below check the stored results. Set `MV_ARCHIVE` to relocate the read-only archive. To compare the stored posterior columns with fresh copies of the four official chains, add `--upstream` to the posterior command.

~~~sh
../../../../../../.venv/bin/python -B analyze.py
../../../../../../.venv/bin/python -B posterior.py
../../../../../../.venv/bin/python -B check_lean.py
~~~
