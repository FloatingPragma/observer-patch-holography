# What can one Chime observer distinguish through twelve ports?

**1 · Substrate and 2a · Observer measurements.** Cell 0 has a permanent neutral five-mode monitor and a coherent reference path. Its load is a separate three-level register. An observer can address the monitor through the twelve local ports. The choice of response, the two sectors of sizes three and two, the path reference, the available preparations and continuous control are supplied. We can check precisely which algebra these operations realize. A sphere's load records by themselves leave the monitor undetermined.

[Replay](ports.py) with `python3 ports.py` for one cell. The sphere experiment calls `audit(settlement)` with the receipt of cell 0. Each tomography setting uses matched preparations at that seal and records its outcome at the first subsequent local detector write. Further detector writes on that branch advance this count by one each. Counts compare like trials and carry no assumed duration. The calibration is identical for every settled load. There are no claims here about intercell transport or 2b geometry.

## Which readings imply the algebra?

Use the two native oriented frames of the [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L500) in [registered port order](../../../model/executable_model/carrier.py#L20). The vectors n are normalized cyclic permutations of (0, ±1, ±φ), with φ the golden ratio. For m replace √5 by −√5 before normalizing. At port p set

    P = (I − n nᵀ − i [n ×])/2 on the triplet
    Q = (I + m · σ)/2 on the doublet
    H = P ⊕ (−Q)
    drive(a) = exp(i Σ aₚ Hₚ)

The only reversible drives of the monitor are these real settings and their compositions. The port circuit also allows a drive on one reference arm. Preparation and final path detection are separate instruments. A scalar phase θ on the matched positive ray gives a +Y probability (1 + sin θ)/2. Outside a monotonic interval several phases give that same probability.

For each port q prepare each rank-one ray Pq and Qq separately, with equal coherent amplitudes for idle and driven paths. At p apply the pulse at +π/2 or −π/2. Read Y on the path. For each ray subtract the second plus frequency from the first. Subtract the Q result from the P result. The Born probability of +Y is (1 + Im tr(ρU))/2, so this contrast is exactly tr(Hp Hq). The code computes the two-path projection first and checks against that formula independently.

The triplet overlap is (1 + nₚ·n_q)²/4 and the doublet overlap is (1 + mₚ·m_q)/2. At distinct nonopposite ports the dots are opposite numbers of magnitude 1/√5. Thus the measured matrix has diagonal 2, opposite entry 0 and all other entries 4/5. On constant, antipodally odd and mean-zero even settings its eigenvalues are 10, 2 and 2/5 with multiplicities 1, 6 and 5. This proves faithfulness and positive trace form.

All twelve iH are anti-Hermitian and span the entire traceless block algebra of real dimension 9 + 4 − 1. This proves closure and exhausts the declared internal controls. Their sum is i diag(4,4,4,−6,−6). A forward pulse of 2π/5 at a port and a backward pulse at its opposite turn the two frames by 72° and 144°. These rotations act transitively, leaving exactly the one common line. The replay checks all 66 brackets and generates 60 distinct proper permutations by these pulse words. The [four conditions](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L249) therefore give su(3) ⊕ su(2) ⊕ u(1) on this monitor. The proof uses continuous settings. The finite detector panel tests independence. Neither result establishes a gauge field propagating between cells, or the uniqueness of the chosen interface.

## What the finite detector sees

The receipt stores simulated binomial counts of +Y ordered by driven port, prepared port, ray (P, Q) and pulse sign (+, −). The control mutes port 11 while leaving every other setting unchanged. At 262,144 independent trials per setting, seed 20261218, the smallest singular value is 0.39602 and falls to 0.000026 in the control. The exact muted matrix has a zero row and rank eleven.

For the 576 rates and the 48 fresh control rates, Hoeffding's inequality and a union bound give simultaneous error ε = √(log(2 × 624 / 0.001) / (2 × 262144)) with coverage at least 99.9%. Each entry uses four rates. The spectral error is bounded by the Frobenius error 48ε = 0.24837. The data resolve twelve directions. The control data alone cannot distinguish zero from a weak twelfth direction. These are simulations of the declared apparatus on matched replicas, with counting uncertainty only.

## What the sharp measurement preserves

Each contact copies the two incoming loads to an orthogonal report, leaving the monitor untouched. The nine projections are |ab⟩⟨ab| ⊗ I. On a sharp input this is exactly the classical read in [the sphere pass](sphere.py). Balancing the loads is a subsequent action. The phase instrument copies one of the two path projections. For any such partition the copy isometry maps ψ to Σₖ Pₖψ ⊗ |k⟩. Reading k leaves the unnormalized branch PₖρPₖ of weight tr(ρPₖ). Divide only for positive weight. Repeating the same report before further action gives k surely. Any input supported in Pₖ stays unchanged. Ignoring the report preserves every disjoint marginal by completeness. Grouping disjoint records adds effects, so equal effects have equal weights. The quantum representation and trace pairing are premises.

The replay checks the nine load blocks including all monitor coherences, a coarse event, an entangled marginal and a second path read. A hidden phase kick preserves the answer but takes the test input's return probability from one to zero. This distinguishes Lüders conditioning from repeatability alone. The sharp projection acts on the joint path and probe. Discarding the path gives a generalized instrument on the probe.

[Event weights](../../../Lean/EventAlgebra/NativePublicEventGrammar.lean#L103) · [Conditioning](../../../Lean/EventAlgebra/Lueders.lean#L98) · [Certain-state criterion](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L831)
