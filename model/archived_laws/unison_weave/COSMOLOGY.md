# What the cosmology papers require of Arc and Weave

These are proposed comparisons from the [published sources at aa211021c](https://github.com/FloatingPragma/observer-patch-holography/tree/aa211021c45ffabd7c3a63a81e2bfc1b12d80810). For the [unlaunched L1 and L2 histories](PIN.md), home 0 and home 79 or 319 can compare the originating homes’ active writes. Analyse Arc and Weave separately. The measured pin gain times drift calibrates a detector. A proper clock and a physical ruler still need independent comparisons.

## 1 · Repair

**[Screen synchronization](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_inflation_without_inflaton_observer_screen_synchronization.tex#L95-L110).** By `thm:rim`, the mean load on a triangle of \(4^k\) descendants changes by at most \(3/2^k\) in one pass. Internal transfers cancel and each boundary edge moves at most one unit once. Compare both receivers’ signed boundary sums to the actual change in total load. Inferring a primordial spectrum also requires a measured map to perturbations. Test scale covariance off the dyadic sequence to distinguish log-periodic alternatives (`thm:slope`).

**[Information ledger](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_black_hole_information_ledger.tex#L333-L345).** For fixed finite alternatives, count compatible continuations \(d_i\) independently. With \(u_i=d_i/\sum d_i\), test whether the full transition including resets obeys \(uK=u\). This implies nondecreasing counted entropy for every input distribution (`thm:gsl`). A biased reset can fail. The sharp sign alone omits subsequent operations. Continuous reports need a specified finite partition for this count.

## 2a · Field readings

**[Data likelihoods](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_cosmology_data_likelihood_contracts.tex#L248-L257).** With a fixed positive definite error covariance and one unrestricted gain, every nonzero rescaling of a prediction gives exactly the same best score (`thm:free-scale`). Compare rate patterns across receivers with different predicted shapes. A claim about absolute scale needs an independently calibrated gain.

**[Finite sources and the sky](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_cosmology_finite_source_cmb_program.tex#L125-L133).** Given a calibrated transfer \(y=Ap\) from arbitrary positive powers, test \(A^\top c=b\) before inferring a reserved band \(b^\top p\). Failure gives two positive spectra with identical observed bands (`thm:finite-bandpower`). For a fixed shape with one unknown strength, `thm:reserved` instead predicts held readings with shared errors and calibration uncertainty. Its exact chi-square test requires jointly Gaussian errors with known covariance. Squared meter readings need their own error law.

**[Boltzmann transport](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_boltzmann_transport_derivation.tex#L152-L170).** Track position and momentum of the same packet across stations. For a smooth ray with Lipschitz drift, bound initial error, conditional drift error and conditional innovation variance per unit elapsed time under refinement (`thm:ray`). [Following a minority load](MINORITY.md) supplies a label during repair. Photon transport also needs volume-preserving rays and measured directional and polarization scattering at the stated rate (`thm:meetings`).

## 2b · Clocks and gravity

**[Vacuum and structure](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L508-L517).** At two independently established static shells, measure prompt echo durations \(T_i\) on the central clock, removing relay delays. Let \(q_i\) be intrinsic beacon period divided by received period in common units. In a de Sitter patch `thm:shell` predicts the reserved second ratio

\[
q_2=\operatorname{sech}\!\left[(T_2/T_1)\operatorname{arcosh}(1/q_1)\right].
\]

Compare against equal clock rates. Independent shell areas should yield equal \(A_i/(1-q_i^2)\). Moving beacons can reproduce arrivals alone (`prop:arrivals`). Identifying a screen count with horizon area adds another calibration.

**[Dark matter](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/cosmology/oph_dark_matter_paper.tex#L428-L442).** Compare omitted entropy contrasts on matched small proper balls at rest and at four tetrahedral boosts of Lorentz factor two. With the visible entropy–energy, fixed-volume area–curvature and total entropy balance bounds (`thm:omitted`), a positive \(\bar\jmath-3j_0\) exceeding propagated errors implies extra attraction in the weak static regime (`cor:probe`). A sign-marked kick supplies none of these ball calibrations.

**[Time advance](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/extra/de_sitter_time_advance_sign_from_fixed_screen_capacity.tex#L337-L379).** Compare keeping calibrated positive energy with releasing it all in a thin outgoing spherical shell. Match the incoming signal at the crossing radius inside the held horizon. Convert the central clock to outgoing light time separately in each branch. The stated Vaidya–de Sitter solution predicts earlier arrival after release (`thm:advance`). A fixed capacity count alone leaves the energy and metric correspondence open. A finite recording stop can censor either arrival.
