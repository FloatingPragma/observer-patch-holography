# Charge-sourced voltage and the held inverse-hop test: method note (G5)

**Scope**: Exact rational readings of a declared two-terminal meter and of shell-averaged grounded potentials on finite source components of the Level 202 settlements of release `20261203-electric-seams-v1` under the Reciprocal Seam electric seam rule and source-free face step (h = 1/3), on six catalogue specimens and one radius-24 camera; distances are enrolled hops; no physical range, no far field and no strength. Retrospective. Local grade Partial; filing verdict HOLD.

## Equations

**Local update.** Each seam carries an oriented reading E(a,b) = −E(b,a) in thirds of e. A strict write or booked swap of a term sets E′(a,b) = E(a,b) + Q(a)′ − Q(a), the signed charge entering a. The free face step on the declared chart with oriented face boundary C is

$$B_{n+1}=B_n-hC^\mathsf{T}E_n,\qquad E_{n+1}=E_n+hCB_{n+1},\qquad h=1/3 .$$

With D the outward divergence, DC = 0, so writes, swaps and face steps keep DE − ρ fixed, and a preparation with DE = ρ keeps it.

**Decomposition.** For a sharp launch difference j, write j = g + p + f with g the unique gradient with Dg = Dj, f the projection on the active face boundaries, and p with Dp = 0 and Cᵀp = 0. A nonzero p is a stationary circulation: the mean of N field readings tends to g + p, because Cᵀ Ē_N = (B₀ − B_N)/(Nh).

**Observers' instrument.** Two stations u and v calibrate their meter from the enrolled geometry alone: ground v and solve DDᵀψ = δ_u − δ_v on the unit-weight graph. The meter reads

$$V_{uv}=(D^\mathsf{T}\psi)^\mathsf{T}E=\psi^\mathsf{T}DE=\phi(u)-\phi(v),$$

with φ the grounded solution for the actual charges. Every circulating field cancels. The second apparatus sums the signed readings along a loop-erased random walk from u stopped at v; its expected oriented path is the unit current, so the path mean equals V_uv, and the probabilities of reading 0, 3 and 6 thirds follow from the 2×2 transfer-current determinant.

**Observable.** (1) On each specimen, the upper-minus-lower contrast of V between receiver and forming partner at 0, 1, 3 and 8 counted updates after the outward swap, against the forecast 3(φ(receiver) − φ(partner)). (2) On the 894-station component, the shell means V_r of the potential grounded at the charged station. The source charge is the same sharp −e on each of 52 matched preparations; each preparation places three colour thirds on three of the 52 stations at hop 18, rotated so that every reference station carries the same mean charge. The potential is the mean over the 52 preparations, labelled as a mean; the three-shell meter reads the mean of the signed seam readings over the same preparations, and the two agree exactly. The forecast from hops 4 and 8 is V_r = A + B/r. The three-shell contrast

$$V_{13}-\tfrac{9}{26}V_9-\tfrac{17}{26}V_{17}$$

vanishes for every A + B/r. Its absolute weights sum to two, so every A + B/r misses at least one of the three means by more than half the absolute contrast.

## Result beside its gate

| Observable | Gate | Result | Source |
| --- | --- | --- | --- |
| V at 0, 1, 3, 8 updates on six specimens | equals forecast (identity) | equal on 6 of 6; forecasts 3.084628 to 4.748547 thirds | [terminal-voltage.json](data/terminal-voltage.json) |
| Path-bank means and bin frequencies | within 1/5 and 1/25 (Hoeffding, union, 99%) | within; largest bin discrepancy 0.01647; draws from a computed law | same |
| Immediate inverse | restores the prebooking contrast | restored on 6 of 6 | same |
| Closed route, open hop, reverse | 0, +x, −x | 0, +2.635611, −2.635611 thirds | [route-memory.json](data/route-memory.json) |
| Stationary circulation on the radius-24 camera | counted | 34 of 37 births, 123 of 126 bookings | [camera-electrostatics.json](data/camera-electrostatics.json) |
| Held shells 9 to 17 against the hop-4/hop-8 forecast | excess reported | all nine positive; +0.002467 at hop 9, +0.134340 at hop 17 | [camera-shells.json](data/camera-shells.json) |
| Three-shell contrast | zero admits A + B/r | −0.03156373236; every A + B/r misses by more than 0.01578186 | same |
| One twelve-port cell, uniform averaged reference | inverse-hop on three port-hop shells | −2/165, 7/165, 2/33 = 16/165 − 6/(55r) | [electrostatic.py](../../model/candidate_laws/reciprocal_seam/openwave/row_20/electrostatic.py) (asserted values) |

The voltage gates are identities of the declared seam rule and meter (see [CONTROLS.md](CONTROLS.md)). The shell test is the gate that can fail, and the record holds its miss.

## Terms and code

Paths are repository-relative. Line numbers were checked in this worktree.

| Term | Code |
| --- | --- |
| Seam rule E′ = E + Q′ − Q, strict write, booked swap | `model/candidate_laws/reciprocal_seam/electric.py`: `repair_terms` (line 46), `swap_term` (line 57), `ElectricField.apply_term` (line 96) |
| Face step with h = 1/3 | `electric.py`: `ElectricField.step` (line 128) |
| Divergence DE | `electric.py`: `ElectricField.divergence` (line 112) |
| Grounded potential φ, meter weights ψ | `model/candidate_laws/reciprocal_seam/openwave/row_20/voltage.py`: `grounded_potential` (line 10), `calibrate` (line 35) |
| Six specimens, forecast, field reads, path bank | `row_20/terminal_voltage.py`: `prepare`, `compare`, `sample_path`, `launch_probabilities` |
| Projections g, p, f and stationary counts | `row_20/camera_electrostatics.py`: `projected_norms`, `panel` |
| Closed route, open hop, added face | `row_20/route_memory.py`: `compare` (line 99), `voltage_control` (line 169) |
| Shell means, two-shell forecast, three-shell meter | `row_20/camera_shells.py`: `panel`, `inverse_fit`, `three_shell_meter`, `prepare_portfolio` |
| One-cell averaged reference | `row_20/electrostatic.py`: `verify` |
| Package check | `openwave/20/headline.py` (standard library; reads `data/` only) |

`headline.py` recomputes from the receipts: every voltage against its forecast, the path-law normalization and mean, the sampled means from the raw counts, the bin discrepancies, the inverse control, the launch classification on both cameras, the route and voltage controls, the two-shell forecasts from the stored shell means (rounded to millionths, so within 2·10⁻⁶), the three-shell weights, the exact contrast and its bound. It reads two things back without recomputing them: the exact shell potentials (the receipt stores shell means rounded to millionths and the exact contrast), and the one-cell profile, which no receipt holds and which is taken from the assertions of `electrostatic.py`.

## Beyond the window

Beyond the reference shell at hop 18 the shell means stay between 1.619314 and 1.651489 out to hop 33. With the reference at hop 10, and on the radius-16 aperture with the same reference stations, the hop-9 excess is +0.009066 and +0.009781.

## Not computed

- A range that an observer surveys independently of the potential, and shells of such a range.
- An inverse-distance law on calibrated ranges, and any far-field reading.
- The response of a second charge to the potential (the field phase on a carried charge, register PR-161).
- A strength. No strength is claimed, and a coupling derived from the mechanism is not yet shown.
- A changed seam law on the row 20 object, and an alternative seam weight or ruler on the shell test.
- The research replays were not rerun from `headline.py`; [RECEIPT.json](RECEIPT.json) records the separate reruns of the four research scripts with `--verify`.
