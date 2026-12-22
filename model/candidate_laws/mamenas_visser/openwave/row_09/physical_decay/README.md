# One-way decay and a signed charge reading on the same emitted material

On the native (0,1) comparison, a donor prepared in its upper clock level can release one distinguishable, positive-gap excitation into a collector. The hot donor survives $t$ fresh cold receivers with probability $2^{-t}$. In two simulated laboratories, both the signed impulse and the mechanical work of the collected excitation agreed with zero excess charge to within **0.00001491** of an independently measured unit. The remaining OW-09 question is the inertial mass of this same excitation. The finite phase theorem identifies the motion record that would answer it. [Frozen experiment](PROTOCOL.md) · [Machine record](results.json) · [Submission assessment](SUBMISSION.md)

## What leaves the donor

The measured upper and lower levels are the original seam-clock rays $e,g$. Their independently measured angular separations were 0.88044 and 0.33630 radians per reference exposure in the two sectors. The earlier two laboratories' 99% intervals together spanned 0.87952–0.88134 and 0.33523–0.33741, respectively. These are internal clock gaps. The current two laboratories count first release relative to comparison opportunities. [Original Ramsey counts](../native_energy_transfer/results.json)

Each booking compares the actual donor with a fresh ground specimen at the same physical receiver. Each separately retained SWAP sign and each final pair of clock readings are recorded. From an upper donor, the four combinations of sign and destination have probability $1/4$ each. A successful acquisition returns a cooled donor and an excited receiver. Later fresh receivers stay cold. A failure returns the original upper donor for the next offer. Observers remove and seal each departing receiver. The conditional state of that very material, calculated from the complete six-level pair instrument, is what enters the subsequent assay. [Local instrument and path sampler](source.py) · [Exact survival implication](PhysicalDecay.lean)

| Laboratory | Sector | Still hot after 12 fresh receivers / 262,144 | Still hot when the same receiver returns / 262,144 |
| --- | --- | ---: | ---: |
| 923401 | 0 | 53 | 131,517 |
| 923401 | 1 | 62 | 130,675 |
| 923419 | 0 | 79 | 130,851 |
| 923419 | 1 | 68 | 131,160 |

All four fresh-stock banks agree with 64 expected survivors. No single donor excited two departing stocks. Two separately prepared hot donors produced two positive outputs on 262,000–262,044 of 262,144 paired starts. Cold donors and ordinary separately delivered comparisons produced zero positive outputs. Disabling the negative-branch repair turn also preserves the original level-transfer probability. The registered law predicts an irreversible open outlet under fresh collection. Recycling the same stock tests the consequence of that external choice. A continuous physical lifetime would require a calibration of the opportunity clock. [All source and control counts](results.json)

## Charge of the sealed excitation

The work rotor couples its phase to the actual six-slot sector projectors of the emitted material relative to an equal ground host. One instrument reads signed Fourier momentum under opposite field polarities. A separate 512-position clock reads kinetic energy from initial momenta $+2$ and $-2$. A cross-sector standard gives a three-bin impulse, with opposite signs under reversal. Each force setting includes 1,048,576 original starts, including every no-release. Separate, identically prepared cohorts supply the incompatible assays. The marks are simulated from the joint emission and downstream probabilities. [Commissioned force and work instruments](../../observer_metrology/charge/balance.py) · [Material-specific Fourier coupling](source.py)

Across both sectors and laboratories, the largest 99% upper bound on the magnitude was **0.00001432** for force and **0.00001491** for work. Both signs of the unit standard appeared, and their intervals lay within 0.000030 of the expected signed charge. Replacing the excited specimen with the ground host also gives zero excess. The original coincident donor and collector readings distinguish an occupied neutral excitation from an empty host. These are bounds on mean excess response in the commissioned contact. Its sector-dependent coupling and reference are supplied. The underlying finite code gives a sharp zero in both readouts. The simultaneous bounds allocate 1% over up to 16,384 two-sided binomial intervals, including every possible modal bin used to bound a sparse mechanical mean. Earlier Ramsey calibrations have their own coverage. [Earlier independent Coulomb-source reading](../coulomb_source/README.md) · [All mechanical bins](results.json)

## Can the same product supply the unforced mass reading?

Re-comparing the cooled donor and the actual emitted specimen generates two equal paths on the same seam. Both SWAP signs occur with probability one half. Their public parity sets the sign of the final relative-path comparison. The original donor then remains parked. The receiving array contains the other 11 physical ports. Every Ramsey bank includes both initial splitter signs, both final binary outcomes and all original no-emission starts. Both native receiving signs enter the calculated law. The raw final detector is a supplied interferometric analyzer. [Full native branch calculation](source.py) · [Independent count verifier](verify.py)

On an offered receiving pair $a,b$, the negative comparison annihilates the vacuum/reference cross term and the positive one maps its spatial vector to $P_{ab}v=(I+S_{ab})v/2$, where $S_{ab}$ exchanges the two positions. This follows exactly from the physical SWAP symmetry of the reference, the common endpoint turn and the sector-preserving operation. The complex squared norm lost per offer equals $|v_a-v_b|^2/2$. If an entire fixed contact word preserves the norm of a mode, every offer was already acting on equal entries. Its eigenphase is therefore $+1$, and the surviving contrast is constant on each connected component. This covers every finite passive order on this code. The underlying equal-norm statement is machine-checked. The six-level numerical comparison additionally covers all 60 oriented cell seams in both sectors. [Finite proof](PhysicalDecay.lean) · [Earlier two-cycle experiment](../full_sign_shell/README.md)

The two opposite physical path sweeps and the all-seam sweep have nonuniform-subspace largest singular values 0.926781621278, 0.926781621278 and 0.600027934875. Their squared-loss matrices each have exact rational rank ten on the eleven-port space. Switching the same path contacts to full unitary exchanges gives largest singular value one and a traveling winding of constant magnitude $1/\sqrt{11}$. After eight all-seam sweeps, winding 1 gave simultaneous 99% bounds inside ±0.00434 in both quadratures and laboratories. The equivalent whole-exchange control gave a Y contrast between −0.30232 and −0.29527. Every one of the 288 original-denominator quadrature banks agreed with its finite prediction. [Rational recomputation and controls](test_physical_decay.py)

This obstruction concerns the summed-sign vacuum/reference mode of this passive receiver. Population transfer, finite-time coherence, driven transport and sign-conditioned controllers have separate observer records. A positive-gap transition need not give the inertial mass carried by the traveling excitation. Applying the existing electron/muon mass calibration requires an independently calibrated spatial phase and inertial reference on this very object. A further same-emission guided experiment can test that premise under its own recorded apparatus. [Finite temporal and spatial phase theorem](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) · [Directional electron and muon metrology](../../observer_metrology/electron_inertia/README.md) · [Same-emission guided experiment](../emission_flight/)

## Reproduce

From the reverse-engineering-reality repository root, the first command needs only Python's standard library and the archived JSON. The remaining commands use the author environment and local mathlib.

```sh
python3 -B model/candidate_laws/mamenas_visser/openwave/row_09/physical_decay/verify.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_09.physical_decay --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m unittest model.candidate_laws.mamenas_visser.openwave.row_09.physical_decay.test_physical_decay
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_09/physical_decay/PhysicalDecay.lean)
```
