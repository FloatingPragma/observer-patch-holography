# The Phase Ledger Law

> ⚠️ [Record audit, 18 December](../audit_20261218/CADENCE_PHASE.md). The propagation test uses a separate preparation with independent detector ensembles. It cannot establish a field fit to the settling journal. The six-step product and the single exponential differ for unlike charges.

[Specification](SPEC.md) · [Scorecard](SCORECARD.md) · [OpenWave audit](OPENWAVE.md) · [Receipt](receipt.json) · [Evaluation data](EVALUATION.json)

The **Phase Ledger Law** (`phase_ledger`) is a standalone OPH candidate built on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ seams, $F = 10 \cdot 4^L + 2$ dual corners). One local update rule connects all four links of the OPH chain in one pipeline:

1. **Complete settling (`Link 1`, Substrate):** Strict repairs ($|n_u - n_v| \ge 2$) strictly lower $\mu = \sum_x n_x^2$ until zero strict pairs remain across Levels 1-3 (0 schedule mismatches across 6 topological schedules). On the 256-dim four-cell weak-load chain starting from separated $|2, 1, 0, 0\rangle$, the unified CPTP seam channel (`theta_half = pi/8`, CPTP defect `3.2e-16`, exact `50/50` isolated fair tie) dissipatively eliminates double occupancy (`mu: 5.0 -> 3.0`, `P_double(t=40) = 1.41e-24`) and transitions automatically to unitary oscillation (`purity drift = 3.89e-13`, `<n_3>` swing `0.63495`).
2. **Repair-event observer journals (`Link 2`, Substrate):** Each cell logs its actual per-round repair outcomes `(load_before, strict_repairs, tie_swaps, net_dq, load_after)` into its versioned journal and merges unseen `(origin, round)` entries from its three neighbours. Verified on Levels 1-2 with exact 6-schedule confluence, 0 causal-cone membership errors, 0 event-value errors, exact recovery of global strict repairs (`4/4` at L1, `14/14` at L2) and tie swaps (`16/16`, `85/85`) from observer 0's journal alone, and `147` (L1) / `1,388` (L2) journal differences between tie rules (against `0` differences in initial-only `r = 0` journals). Machine-checked in [RepairEventJournal.lean](../../../Lean/Geometry/RepairEventJournal.lean).
3. **2+1D and 3+1D quantum fields (`Link 3`, Observer measurements and fields):**
   - **Cyclic fair-tie matter QCA.** The canonical round applies three palindromic sweeps at `pi/24` per gate. Each sweep repeats its middle matching, so it can reach at most five hops. The full round can reach at most 15 hops. The five-hop bound for one sweep fails for a full round on L2. The separate `pi/8` single-sweep control remains in [the tests](test_phase_ledger.py). On L1–3 the cyclic circuit gives RMS exponents 0.866, 0.907 and 0.941 with antipodal focus 2.72, 4.56 and 6.61, compared with exponents near 0.55 and L3 focus 0 for recorded ties. The negative-frequency mode counts are 37, 157 and 637. Graph-ball entropy correlates with perimeter at 0.978, 0.991 and 0.995. The supplied graph harmonic analysis gives correlations of 0.99924 and 0.99883 with the inverse-wave-number template at L2 and L3. These finite comparisons alone do not establish a continuum limit or a unique bulk interpretation.
   - **Dual-corner Maxwell circulation (`h = 1/3`):** Exact `D C = 0` (`0.0`), cell Gauss balance (`1.16e-16`), and conserved quadratic energy `Q(E, b)` (`3.33e-16`), unfreezing the 2D seam electric field `E_s` into a ballistic wave (`exp_b = 1.0465`, `exp_E = 0.8754`, linear front `r = 0.98811`, antipodal refocusing `3.52x` at L2 -> `7.87x` at L3) against `0.0` growth for the no-corner-variable control.
   - **Coupled 1,260-dimensional pentagon.** At `g_0 = 1` the two lowest energies agree within `1e-10`, the gap is 0.015 and the mean plaquette cosine is 0.77659 (0 at zero magnetic coupling). A phase flip on site 0's up mode leaves the mean occupation at site 2 unchanged at zero time. See [the preparation and control](#pentagon-preparation).
4. **Rulers and clocks (Link 4, emergent consensus universe).** Level 2 timing estimates on twelve pentagons correlate with the spectral sphere at 0.9808. The fitted relative RMS errors are 0.34148 for a plane, 0.23528 for flat 3D and **0.11151 for both the two-sphere and three-sphere**. The code's `S3_dS4` label denotes a spatial fit. These data leave the dimension and de Sitter interpretation open. A second ruler from the same circuit's negative-frequency projector gives correlation 0.97101 with the timing chords. The C–B estimate of 14.283 rounds is the mean of two directed circuit times between cells 0 and 214.

## Pentagon preparation

The old calculation chose the eigensolver's first vector in a degenerate doublet. That leaves polarization unspecified, so the quoted continuous response 0.36075 and discrete peak 0.31539 have no reproducible preparation. The up-mode kick distinguishes the two members. [The audit](pipeline.py) now resolves the conserved up-mode count in every sector. It also reports the normalized ground projector, the unique mixture invariant under arbitrary changes of doublet basis. This is a supplied unpolarized preparation. Settling has not been shown to select it.

| Change in mean occupation at site 2 after a kick at site 0 | Two up | Three up | Unpolarized |
| --- | ---: | ---: | ---: |
| Continuous Hamiltonian at parameter 2.4 | −0.04933 | −0.36077 | −0.20505 |
| Discrete circuit at round 7 | −0.04853 | −0.36551 | −0.20702 |

The unpolarized circuit peaks at round 7 of the first 14 rounds. Only the three-up member and the mixture clear the continuous test's 0.2 magnitude threshold. Neither parameter is a calibrated observer clock. These are finite ring diagnostics.

## Run and test

```sh
python3 -m model.candidate_laws.phase_ledger.pipeline              # regenerate receipt.json (Links 1-4)
python3 -m model.candidate_laws.phase_ledger.evaluate_law --check  # verify live carrier checks & scorecard
python3 -m pytest -q model/candidate_laws/phase_ledger             # run Phase Ledger test suite
```

## Open physics

Quiet-state selection (premise A3) from hot settled bitstrings, full-sphere multi-plaquette non-Abelian $SU(3) \times SU(2) \times U(1)$ simulation, particle mass ratios and mixing angles, dynamical gravitational backreaction at fixed proper volume (G3-G6), and unfitted cosmic acceleration (OW-28) are open; every open row is listed in [SCORECARD.md](SCORECARD.md).
