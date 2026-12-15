# Three contact readings predict an entire delayed histogram

**2a · Observer comparison.** The six [members](member_regions.md) can predict all 60 final stock word frequencies from the mean excess responses at 02, 24 and 35, after a particular random delay. The calibration uses signed weights. The signs matter for the proposed gravitational source.

[Calculation](aged_signs.py) · [Receipt](aged_signs.json) · [Independent checks](test_aged_signs.py)

Use Level 202 group 4077605815, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In receipt order use vacancy alternatives 0,2,3, including their coherent mixtures. Start just before A. Follow A then B for two matched local records per sweep, including waits. Keep the exterior fixed within each supplied field. These are calculated follow-ups. The launch, delay lottery and calibrated [contact settings](member_duration.md) use separate matched copies. Keep every outcome and merge frequencies before computing entropy.

## A finite delay with the exact long-age mean

For each unordered pair of distinct sweep phases take their smaller angular gap θ in (0,π]. Independently draw a delay of 0, n or 2n sweeps with probabilities p/2, 1−p and p/2, where

    n = ceil(π/(2θ)),    p = 1/(1−cos(nθ)).

Since π/2 ≤ nθ ≤ π, the probabilities are nonnegative. Use the sum of delays and make no readings en route. After forgetting the delay, the relative phase factor for this pair contains exp(inθ)(1−p+p cos(nθ)) = 0. Every stationary part survives. Thus the terminal probabilities exactly reproduce the infinite sweep-age mean given exact calibrations. This extends the [finite positive delay idea](steady_source.md) to all terminal effects here.

| Incoming field | Minimum phase chord | Largest n | Maximum sweeps | Sharp calibration determinant |
|---|---:|---:|---:|---:|
| 0 | .00070621 | 2225 | 22410 | −.00002443 |
| −1 | .00888702 | 177 | 11434 | −.00006426 |

If each angular gap used in the lottery has error at most δ and each p is implemented within ε with symmetric end weights, the surviving off-diagonal factors are at most n_max δ + 2ε. Use the largest programmed n and the corresponding calibrated p. Recomputing the ceiling from a new phase estimate may change n. Each pair has its own cancelling factor and all others have modulus at most one. For any terminal histogram the resulting total variation error is at most √60/2 times this bound, by the Frobenius norm bound on the input and the trace norm inequality. This assumes independent timing choices and exact turns. Sampling error and entropy sensitivity require additional allowances.

## Why the predictions work

1. In the 60-word sector let J average the vacancy over all three neutral positions for each fixed set of three lower flags. Both layers preserve J. Swaps transport the uniform assignment and the field treats both neutral labels alike. On the three launch alternatives J projects to s=(1,1,1)/√3. Every simple sweep line lies in J or its complement. Exactly 20 lie in J.
2. The [time reversal](member_regions.md) Θ, complex conjugation followed by A†, satisfies ΘUΘ⁻¹ = U† for U=BA. By anti-linearity it preserves each simple line. On the launch alternatives Θ conjugates the amplitudes and applies the inverse 02 turn up to a common phase. Thus every aged terminal effect X restricted to launch slots has s as an eigenvector and equates the sharp 0,2 readings to the respective −i,+i pilot readings. This holds even for terminal detectors distinguishing the two neutral labels.
3. Subtract the symmetric reading x=⟨s|X|s⟩ times identity. The result annihilates s. Its three sharp readings fix it by the [three-parameter inverse](action_frame.md#independent-sharp-readings-and-error). The same is true of each excess contact response Pₑ. The three selected contacts have independent sharp columns in both panels. Solve for weights wₑ by matching just the three sharp readings of X−xI. Then for **all** admitted launches

       mean(X) = x + Σ wₑ mean(Pₑ).

Calibrate each outcome using the symmetric and sharp pilots. The implementation also checks this identity directly on all 60 mathematical line projectors, to residual below 10⁻¹¹ per entry. These projectors need no physical detector. Every aged terminal histogram is a stochastic map of their probabilities. With exact calibration, contact errors of total absolute size ε give at most 172ε total absolute histogram error in either panel. Include the separate delay allowance if the lottery is approximate. The test finds rank three after centring the aged stock word effects, so fewer than three independent scalar means cannot recover every word for arbitrary mixtures by affine inversion. Simplicity, ranks and margins are numerical checks on this group. The implication given these conditions is algebraic.

**Timing control.** At exactly two sweeps the +i pilot and sharp 2 have identical conserved contact means but stock distributions differing by more than .05 in absolute sum. All 40 two-sweep entropy derivatives in each field fail at least one phase comparison. Even signed fixed contact weights fail there.

## Why signed recovery leaves a physical premise open

At I/3 the Shannon slope for any aged register is a signed linear combination of the same three responses, by weighting the outcomes with −log of their reference probabilities. For a direct sign test use the following tilts

    Δ(d) = diag(d) − (Σd) ss†
    f =  0      (7,−4,−5)   (−10,10,1)   (30,−27,−7)
    f = −1      (8,−5,−4)   (5,−4,−1).

Each tilt is traceless with operator norm below 40, so I/3±tΔ are positive for 0<t<1/120. Each raises all five contact readings by more than .003 per unit t. For every triple and either choice of charge or stock words at least one listed tilt lowers the entropy by more than .004 per unit t. The receipt gives the index from zero for each comparison. Tests independently difference the word entropies.

**2b · Gravity.** The comparison rules out any fixed nonnegative combination of these five conserved contact responses for those entropy derivatives over all admitted variations. A signed reconstruction of a particular detector's surprise supplies neither an independently normalized stress tensor nor the identification of the detector regions with physical balls. The G2 and G3 transfer remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.aged_signs"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_aged_signs"
~~~
