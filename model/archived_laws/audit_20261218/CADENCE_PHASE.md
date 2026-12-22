# What the Cadence v4 and Phase Ledger records support

18 December 2026 · Local source and record audit

**Both laws support a shared order of delivered repair messages. Neither yet establishes the ten conclusions together.** A field or spacetime here means an effective account of the observers' readings. A proved implication from those readings would suffice. The key missing links concern which experiments produced the readings, which operations preserved them and how the observer clock was calibrated.

**Y** means directly supported on the stated domain, **B** bounded evidence, **C** conditional on supplied premises, **O** open and **X** a specific claim fails. Each mark applies only to the claim beside it. Rows 1–5 and 9 concern the substrate and measurement rules, 6–7 the observer's fields, 8 and 10 the shared universe.

| Question | [Cadence v4](../cadence/README.md) | [Phase Ledger](../phase_ledger/README.md) |
|---|---|---|
| 1. Fair repair | **Y** for sampled strict descent and an isolated fair tie. **O** for a single coherent realization of those settling histories. | **Y** on the same restricted test. The isolated neutral six-step tie is fair. The unlike-charge exponential needs a correction below. |
| 2. Consensus under legal service orders | **Y** for fixed ballots, coins and dependencies. The small quantum check compares two orders on a specified branch. | **Y** for the fixed repair and delivery graphs. Six schedules preserve the tested results. Changing the ballot or the order of overlapping coherent gates is a different operation. |
| 3. Gauge forcing | **C** on the calibrated twelve-port representation. The rank and covariance checks are real. The active writes still need to determine the representation. | **C** on the supplied triplet, doublet and charges. The scorecard leaves FT-CURRENT partial and FT-GLOBAL open despite the stronger specification. |
| 4. Sharp Lüders conditioning | **Y** for finite projectors and the explicit flag instrument. **O** for the large-sphere record update. | **O**. Normalized Born probabilities and complete channels alone leave the conditional post-measurement map undetermined. |
| 5. Maximum randomness | **C** for Gibbs maximization at a specified energy. The complete public history ensemble lacks that derivation. | **O**. Randomized seam choices do not establish the constrained maximum for the shared ensemble. |
| 6. Effective 2+1D continuum | **B** for finite, held-out conditional fluctuations of the L2 simulator. Transfer to sharp gates and a refinement limit remain open. | **B** for propagation versus monitoring in a separate L2 click preparation. **O** for a continuum account of the settling readings. |
| 7. Two holographic channels | **B** for two measured residual polynomials. **C** for their supplied normal propagation. | **O**. The calculated charge susceptibility and circulation lack a paired reconstruction on the received histories. |
| 8. Physical de Sitter reconstruction | **X** for curvature inferred from clicks by the six-cut computation. **C** for the separate return-strength clock. | **O**. Selected spatial timing fits tie between two and three dimensions. No independent elapsed-time test selects de Sitter. |
| 9. Finite quantum memory | **Y** for explicit L0 two- and three-level circuits. **X** for the advertised L2 six-qubit transfer with the same sharp terminal reader. | **Y** for the 32-state matter register. **O** for a common finite bound including integer flux and the evolving corner instrument. |
| 10. Shared causal set | **Y** for journal dependencies. The 66 observer-pair overlap checks and the sampled order checks have different coverage. | **Y** for the versioned message order. A full coherent round has a different range. |

## What the repair journals can establish

Both [Cadence](../cadence/law.py#L614-L666) and [Phase Ledger](../phase_ledger/law.py#L747-L812) sample masks. A strict transfer lowers the sum of squared loads by twice the load gap minus two. Gap-one swaps run in the first sweep, then freeze. Stopping certifies absence of adjacent strict pairs. Equal-load unlike exchanges and coherent singlet phases cannot be inferred from those samples. The separately prepared [Cadence spin and sequential tests](../cadence/premises.py#L272-L494) do not track the output of those runs.

Compare [Cadence's shared events](../cadence/decoder.py#L241-L287) with [Phase Ledger's flood](../phase_ledger/pipeline.py#L445-L505). The latter sends before/after load, strict and swap counts and net charge change. Receipt checks cover all homes at L1 and every sixteenth at L2. The tuple loses within-round order. Cadence samples up to 120 common events for its order check. A journal version indexes local commitments. Padded flood rounds and synchronous trial indices require calibration before use as physical duration.

Both specifications supply the matter split and charges before the [Cadence](../cadence/premises.py#L87-L270) and [Phase Ledger](../phase_ledger/pipeline.py#L117-L318) response checks. Compare the [Cadence scorecard](../cadence/SCORECARD.md#L57-L59) and [Phase Ledger specification](../phase_ledger/SPEC.md#L17-L36) with the [latter scorecard](../phase_ledger/SCORECARD.md#L54-L59). A short discriminating test would follow the same prepared code through a strict write and a tie, then repeat all port and degenerate-projector readings, including within-sector coherence.

## Cadence's transfer test

[Replay](../cadence/replay.py#L58-L154) decodes saved arrays and compares selected receipt fields. It skips acquisition and routing. The [L2 generator](../cadence/engine.py#L347-L392) draws conditionally independent binary flags, updates modal moments in eight numerical substeps, then draws Gaussian terminal values. Binary flags are genuine. Equivalence to sequential noncommuting finite gates needs a proof. The [finite flag](../cadence/law.py#L486-L510) itself omits the material offset in the advertised flag coupling, even where the potential uses it. The [16-level Gibbs test](../cadence/premises.py#L341-L377) fixes mean occupation one. The [finite L0 runs](../cadence/premises.py#L836-L891) use truncated geometric weights giving mean occupations 1/3 and 4/7.

**The [exact total-variance claim](../cadence/SPEC.md#L40-L46) fails on beat one.** Initial flux and modal means vanish, so the 480 flags are independent fair signs. The [orthonormal projection](../cadence/engine.py#L248-L267) gives unit variance per projected innovation. For each mode write $k_j$ for `kq_m` in substep $j$. The variance of the updated mean is $\sum_{j=0}^7 k_j^2/8$. Yet the code evolves the difference $D$ of unconditional and conditional variances from zero by

$$D_{j+1}=(1-2g^2\eta/8)D_j+k_j^2/8.$$

Earlier terms decay only in the second calculation. At the largest L2 eigenvalue 8.917915 the two results are **0.006951963 and 0.003783457**. This discrepancy precedes sampling error and any cutoff choice.

The [transfer bound](../cadence/TRANSFER_BOUND.md#L45-L64) includes all terminal readings. Apply the [L0 sharp position reader](../cadence/premises.py#L898-L914) at dimension 64. From the root of `reverse-engineering-reality`, run [both counterexamples](cadence_control.py) on the archived v4 tape.

~~~sh
python3 -B -m model.candidate_laws.audit_20261218.cadence_control
~~~

At regular corner 0, the **6,144** readings include **77** different codes and **220** zeros. Only **1,712** readings belong to the sharp alphabet. Zero is absent from that alphabet and adjacent eigenvalues are separated by at least three codes.

There is also a distributional contradiction. Using the [saved topology operators](../cadence/decoder.py#L97-L126) and [40-beat covariance recursion](../cadence/law.py#L420-L483), the terminal Gaussian standard deviation at corner 0 is 0.49915, the square root of the sum of conditional mode variances weighted by squared basis entries. Translating by one 0.05 bin costs at most 0.05/(2 × 0.4) in total variation by the Gaussian relative entropy bound, also after mixing and rounding. The sharp alphabet and its one-bin translate are disjoint. Thus at least **0.46875** of the simulated probability lies outside the sharp alphabet, contradicting **5.98 × 10⁻⁷** even for one marginal. A different noisy detector requires an explicit measurement map and transfer proof. The [displaced thermal tails](../cadence/engine.py#L499-L519) alone cannot supply either.

## What the other field and timing tests compare

* **Cadence.** [Conditioning](../cadence/decoder.py#L575-L638) uses separate position and momentum ensembles, each with 3,072 training and 3,072 held-out trials. Both channels use the same smoothed position residuals and estimate subtraction variances on the test sample. The fourth-power correlation uses five bins. [Normal translation and modular analysis](../cadence/decoder.py#L643-L668) supply propagation and restore a vacuum uniform mode. The [lag-two packet](../cadence/engine.py#L425-L448) comes from analytic free-mode propagation. These tests do not establish an independent two-time prediction of the monitored gates.
* **Cadence clocks.** [Six cuts](../cadence/decoder.py#L491-L525) use topology, chosen cuts, inverse-square response and time gains. Changing every click leaves curvature unchanged. [Relay and forecast](../cadence/engine.py#L651-L755) use fresh Gaussian cooling kicks. The relay subtracts an internal background. The forecast drives the same first eight modes used for prediction, with later beats genuinely held out. Save the relay's own baseline and trigger, then predict a new clock ratio without the assumed gain.
* **Phase Ledger.** [Observer 0's received click table](../phase_ledger/pipeline.py#L529-L590) uses independent binomial detector ensembles. Replaying seed 2026 gives 4,139 counts at round one, impossible as one common set of 4,000 single-excitation trials. [Bulk response](../phase_ledger/pipeline.py#L845-L867) uses spectral projectors. [Timing](../phase_ledger/pipeline.py#L1065-L1105) uses powers of the unitary. Both spherical fits give relative RMS 0.11151. Deliver matched launches, arrivals and independent elapsed ticks to two homes and predict a held return.
* **Phase Ledger controls.** On L2 the [cyclic unitary](../phase_ledger/law.py#L495-L562) sends probability 0.30884 beyond one graph hop from home 0 in one round and 0.00000480 beyond five, consistent with the 15-hop bound. For charge difference four, the six-step product differs in operator norm by 0.0003815 from the [claimed single exponential](../phase_ledger/SPEC.md#L51). A bound for the actual product must accompany any exact rate inference.
