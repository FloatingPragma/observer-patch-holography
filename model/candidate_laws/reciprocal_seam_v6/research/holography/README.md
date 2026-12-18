# Per-observer 3+1D normal-translation decoding

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `2a · Observer measurements`, `2b · Emergent consensus universe`.

## Protocol and controls

From the exact eigendecompositions of $H_D(m)$ and the Voronoi scalar Laplacian $L_{\mathrm{sc}}$ on deposited Levels 2 (`320` cells) and 3 (`1,280` cells), surface spectral weights are decoded through OPH's timelike-excess map $q = \sqrt{\omega^2 - k^2} \leftrightarrow k_z$:
- **2A · Conserved current $J_0 = :\!\psi^\dagger \psi\!:$ (`Δ = 2`):** Compares static susceptibility $\chi_{J_0}(\ell)$ and cumulative spectral weight $C_{J_0}(q; \ell)$ against the zero-parameter 3+1D massless Maxwell $E_z|_{z=0}$ prediction $\chi(k) = k/16$ and $C_{\mathrm{Maxwell}}(\Omega; k) = \frac{k^2}{16\pi}\operatorname{arccosh}(\Omega/k)$, with a gapped `m = 2.0` Yukawa control.
- **2B · Composite spin-1/2 fermion $\mathcal{O}_\Psi = :\!\phi\psi\!:$ (`Δ = 3/2`):** Tests linear growth of cumulative spectral weight $I(q; j)$ in $k_z = \sqrt{q^2 - M^2}$ above the relativistic 3+1D mass threshold, contrasted against the bare single-cell fermion $\psi$.
- **2C · Connected 3-point vertex vs. cubic Gaussianizer:** Applies `v5`'s norm-preserving dispersive phase $e^{-i L_g H^3}$ to compare finite-patch connected 3-point overlap against the filtered limit.

## Measurements

- **2A · Massless `J_0` (Level 3):** Exact `l = 0` Ward leakage is `8.34e-28`. Static susceptibility $\chi(\ell)/k_\ell$ spans `0.05635` (`l=1`) to `0.06149` (`l=5`, within `1.6%` of `1/16 = 0.06250`), with power-law slope `1.055` (`1.032` on L2). The real-space potential from $1/\chi(\ell)$ correlates with 3+1D Coulomb `1/r_chord` at `r = 0.9985` (`0.9990` on L2), versus `r = 0.933` for 2+1D logarithmic potential. The `l = 2` cumulative spectral ratio $C_{J_0}(q)/C_{\mathrm{Maxwell}}(q)$ at $q = 3 k_2$ is `1.0069`. At `m = 2.0`, the threshold jumps above `2m = 4.0` (`4.510`) and the slope shifts to `1.620`.
- **2B · Composite `:\phi\psi:` (Level 3, `M = 2.0`):** Below `q = 2.0`, $I_{\mathrm{composite}} = 0$. Across `q = 3..8` (`j = 3/2`), $I_{\mathrm{composite}}$ climbs linearly with $k_z = \sqrt{q^2 - M^2}$ (`0.0690 → 0.2085`, Pearson `r = 0.9915`), and at `j = 1/2` the slope `dI/dk_z = 0.01973` matches `1/(16π) = 0.01989` within `0.8%`. In the bare single-cell control, `I_bare_control` stays flat at `0.86658` across `q = 3..8` with zero `k_z` continuum.
- **2C · Gaussianizer control:** While 2-point norms stay `1.0000` at every `L_g`, `V3_connected` falls from `980.75` (`L_g = 0`) to `0.06` (`L_g = 50.0`) on Level 2 (`16,000×`) and from `28,574` to `15.5–47.8` on Level 3.

## Missing comparisons

- Extending the decoding from quadratic free-field composites to an interacting many-body state with dynamical gauge links is unclosed.
- Establishing an independent observer clock and physical ruler calibration across separated receivers is an open prerequisite for `W-FIELD`, `OW-20`, and `OW-29`.
