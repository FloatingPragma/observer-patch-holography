# 1 and 2a · A complete sphere with two levels per corner

**Observer 0 resolves a response to a signed kick. It falls short of the ideal prediction.** On 128 fresh preparations at the same [level 0 settlement](records/0/home.json), the 20 observers record 0.217 ± 0.022 against 0.33333. Every preparation has a flagged overflow. All are kept. The experiment measures one small cutoff on the full graph. The [convergence bound](CUTOFF.md) concerns a growing family of cutoffs.

## Preparation and clocks

The load seed is 1801. All 30 gateways are enrolled. Each of the 12 corners has a two-level oscillator with initial number probabilities (2/3, 1/3), the normalized truncation of the thermal input. The initial number total J is kept and averaged over in the field comparison. Its measured mean is 4.047 ± 0.133, against 4. The settled load changes displace the momenta. The same shifts apply to the ideal controls.

Each trial runs the four monitored rounds and one release round. Use increasing edge index within each half layer and increasing corner index for single-site operations. On every home's comparison clock the early and late position probes fall at counts 4 and 5. Between them the homes apply one independently signed momentum kick of magnitude one to each corner. The count protocol is common to the trials. Compilation, sampling and transmission of reports take no part in this count. The reader uses the joint transcript and assumes access after exchange.

[The finite simulator](finite.py) evolves all 4,096 amplitudes in each sampled branch. Each operation acts on one or two sites. It integrates the ideal pointer instrument over bins of width 1/2 from −8 to 8, with two additional tails reported as ±8.25. Of 39,936 pointer readings, three are in tail bins. At each local operation it tests the Fock projection, reporting a flag and resetting the operated sites to level zero on failure. The mean is 22.58 ± 0.37 flags per trial. This includes the displacements and free operations.

The spectral kernel for a binned read is the [integrated Gaussian kernel](CERTIFICATE.md) with the phase strength chosen separately. On this sphere the difference is (x₁ − x₂)/√(5/6). At each bin the code keeps all input coherences in the Choi matrix and obtains the reset effect by subtracting the projected effect from the integrated effect. It integrates final sharp position effects in closed form. The maximum of the change in local matrix entries from 36 to 60 Hermite nodes and the completeness defect was below 4 × 10⁻¹⁵. The common coordinate needs only five nodes for the remaining polynomial. Eigenvalues at most 10⁻¹⁵ are omitted, with a failure check below −10⁻¹¹. These numerical controls give no rigorous rounding enclosure. A hidden Kraus index samples each map. Only the bin and flag enter the observer record.

## Held comparisons

Each uncertainty is one standard error over independent preparations. Within each test the twelve corners form a single sample. The ideal and rounded ideal controls share their underlying samples. The frozen control mutes the release update.

| Comparison | Signed response | Cosine |
| --- | ---: | ---: |
| Two-level instrument | 0.217 ± 0.022 | 0.213 ± 0.058 |
| Ideal thermal simulation | 0.281 ± 0.030 | 0.350 ± 0.049 |
| Same ideal simulation after binning | 0.281 ± 0.030 | 0.366 ± 0.048 |
| Frozen release after binning | −0.036 ± 0.033 | 0.283 ± 0.057 |
| Ideal analytic prediction | 1/3 | 0.470 |

For kick signs j and late reports z, the first reading is (j − mean(j))·z/11. This removes the common mode. In the ideal circuit after one free round the entire sign contribution to z is j/3. The remaining unconditional noise is Gaussian and independent of j. Propagating its covariance and summing the normal probabilities above the 33 bin boundaries predicts 0.3333333324 for the binned response. The rounding rule by itself therefore leaves this prediction almost unchanged. The experiment combines source truncation, gate projections and resets. It cannot apportion the discrepancy among them.

The second reading uses the lowest positive multiplet of the difference Gram matrix K. Project corner 0 onto this three-dimensional space and normalize to a unit vector v. Subtract the [ideal continuous filter](meters.py) predictions from early and late reports, including the sign response, and call the residuals y′ and z′. Take cos(v·(y′ + z′)). The same filter processes the finite bin representatives. For ideal covariance G of this mode before probing and eigenvalue k, put a = (2 − h²k/2, h), h = 1/3. The predicted cosine is exp(−(aᵀGa + (1 + h²)/2)/2). This is one bounded Fourier comparison before dividing by the noise factor. The sampled controls have finite scatter. No universal accuracy statement follows from one weight or lag.

## How the finite comparison reaches the ordered kernel

For two fixed smooth position averages U and V at bounded rescaled times, let F(t,u) denote the calibrated characteristic for the late exponential exp(iuV) followed algebraically by exp(itU). For the growing [calibrated family](CUTOFF.md), use the following combination of four reported characteristics at δ = 2⁻ᴸᐟ⁴.

    − Σ_{a,b = ±1} a b F(aδ,bδ) / (4δ²)

For the ideal centred Gaussian, the mixed coefficient is −⟨VU⟩. The symmetric difference therefore recovers ⟨VU⟩ up to O(δ²). The remainder is uniform because the [mixed covariance estimate](MIXED.md) and the compact-surface quiet limit bound both smeared variances and hence the commutator. The cutoff error contributes at most 3·2⁻ᴸ⁻⁸/δ². Both errors vanish. This uses bounded functions of reports at every finite level. It avoids differentiating the finite approximants or asserting convergence of their raw unbounded moments. The same argument applies first to fixed differences at fixed counts away from exceptional corners, before the separate flat-patch continuum limit. The required amplification and number of trials can grow. This limiting argument gives no small-error certificate at d = 2.

## Replay

Run `python -m model.candidate_laws.chime_v2.finite` in the repository root. The [finite tape](finite_data/primary.npz) has SHA-256 `31ea103b28fd5c4eed7d5cdaa595c2d9676fee6bb02a3db10e20f807f8c9b0d6`. The 408 columns contain 12 initial shifts, four groups of 30 differences, 12 rates and 30 differences, then 12 early reads, 12 kicks, 72 free operations and 12 terminal reads. Bins at operations without a pointer are placeholders. Flags span all columns. The tape also holds the validity bits, J, signs, clock counts and source digest. The exact simulator seeds are 20261219 for the finite generator and 200000 through 200127 for controls. Call `finite.acquire()` to regenerate the tape. Eigensolver choices can change the hidden trajectory of a new draw. The archived replay reads only the saved finite results and regenerates the ideal controls.
