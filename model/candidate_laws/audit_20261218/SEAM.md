# Reciprocal Seam v5 · record audit, 18 December 2026

**Observer 0 and six other receivers can agree on origins, deliveries and dependencies.** Their primary pass can end with a strict repair still possible. The inferred distances depend on which independent clock and ruler comparisons are admitted. This audit concerns the [v5 specification](../reciprocal_seam_v5/SPEC.md), including its sealed priority and one visit per enrolled contact.

| Question | Evidence and scope |
| --- | --- |
| 1 · Fair repair | **Y** for a funded comparison. On all 49 ordered inputs at each integer field from −6 to 6 the loads conserve their sum and reach the pair minimum. All 20 odd inputs give both placements with probability 1/2. The [electric veto control](../reciprocal_seam_v5/test_instrument.py) would spoil fairness. |
| 2 · Consensus under legal service orders | **Y** for the fixed priority and the immutable home reports in [Consensus.lean](../reciprocal_seam_v5/Consensus.lean). Incomparable writes are disjoint. Journal updates union missing reports. Reversing two overlapping priorities changes the final load distribution on 216 of 343 labelled triples. That operation changes the preparation. |
| 3 · Gauge forcing | **C**. The [booked service](../reciprocal_seam_v5/CHARTS.md) has the trace form, twelve independent directions, closed brackets and sixty proper turns required by the [finite gauge result](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L184). The [stock-only control](../reciprocal_seam_v5/test_foundations.py) resolves ten directions. Pair trials supply the other two. Ordinary home reports do not identify the complete service. |
| 4 · Sharp Lüders conditioning | **B**. The nine orthogonal incoming load reports have a sharp projection factor. The [actual map](../reciprocal_seam_v5/dynamics.py) follows that projection with a load-dependent isometry. Input (0,2) necessarily becomes (1,1). Calling the entire comparison a nondisturbing sharp read would fail on this certain input. |
| 5 · Maximum randomness | **C** locally at fixed total with a uniform reference. [A3](../reciprocal_seam_v5/FOUNDATIONS.md#randomness) leaves the joint distribution of completed histories open. |
| 6 · Effective 2+1D continuum | **O** on the primary journals. [H-FIELD](../reciprocal_seam_v5/SCORECARD.md) starts with a face step, quantization and vacuum. The surface reconstruction of the home reports does not identify that step. |
| 7 · Two holographic channels | **O**. W-FIELD needs ordered comparisons of both readings on those histories. The [prepared return comparison](../reciprocal_seam_v5/research/holography/common/settled/raytensor/returnpair/README.md) supports a pair statistic in its own preparation. |
| 8 · Physical de Sitter description | **C** for a [calibrated static patch](../reciprocal_seam_v5/research/holography/common/settled/scopes/OVERLAP.md). Common proper units and independently identified returns remain open. The specific volume clock below fails as a precision calibration. |
| 9 · Finite quantum memory | **B**. Seven stock labels, a fresh work seam and the finitely reachable electric shifts suffice for a fixed finite pass with fixed input. An integer link with unrestricted initial field or repeatedly booked releases needs a separate budget. |
| 10 · Shared causal set | **Y** for the origin and receipt order in the [versioned journals](../reciprocal_seam_v5/research/holography/receivers/PREFIX.md). This says which reports reached whom. Later unrecorded changes and elapsed durations require additional readings. |

## 1 · A fair contact can leave an unsettled sphere

The [independent enumeration](sanity.py) uses labels (0,4,6), with loads (0,1,2). Visit links (0,1) then (1,2). Keeping the first placement and swapping the second leaves (0,2,1) with probability **1/4**. The left link is now strict. This is a counterexample to inferring global balance from pass exhaustion. The specification explicitly allows it. Confluence concerns the legal orders within the pass.

## 2a and 2b · What changes the scorecard reading

⚠️ The [scorecard](../reciprocal_seam_v5/SCORECARD.md) introduces a patch as a quantum field and the candidate overview described a four-dimensional de Sitter reconstruction with gravity. H-FIELD, W-FIELD and G1 themselves say **Partial**. Use those qualifications. The [reconstruction review](../reciprocal_seam_v5/research/holography/README.md) documents different distances giving the same reports and distinguishes new preparations. The checks of FT-CURRENT apply to the booked pulse service, FT-BORN to the specified probabilities. Neither gives sharp conditioning for every instrument.

The mounted v5 campaign was `20261216-v5-r13952-02`, release `20261216-recorded-seam-v5`, seed 2026120202, shot 0. I replayed the Level 10 booked click tally (manifest SHA-256 `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`) and verified the seven Level 202 receiver histograms against [their manifest](../reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json) (SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`). This reads the deposited projections. It does not regenerate Level 202.

On observer 0's [consultation counts](../reciprocal_seam_v5/research/holography/clocks/README.md), the optimal four-dimensional de Sitter volume comparison requires relative tolerance **0.703683523 to 0.703683532**. Counting ordered pairs instead changes the result. Each tested clock fails transfer in 16 of 42 directed comparisons. The conclusion is specific to those definitions of duration and volume. An independently timed return at a second bearing could constrain the alternatives.

With the observations directory in `OPH_V5_OBSERVATIONS`, repeat the clock comparison from the repository root.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.clocks
python3 -B -m "$p.compare" --journals "$OPH_V5_OBSERVATIONS/level202-r13952/journals"
python3 -B -W error -m pytest -q --noconftest -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clocks"
~~~

Omit the entire `--journals` option to check the public projections without the mount.
