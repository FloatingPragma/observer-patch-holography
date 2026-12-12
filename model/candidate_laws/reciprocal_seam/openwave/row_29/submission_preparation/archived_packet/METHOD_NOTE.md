# Row 29 method note (gate G5)

**Scope**: Source-free electric and magnetic pulses released after a compensated charge circuit returns, on the declared face chart with the declared step h = 1/3 and calendar, read by named seam, face and neutral stock observers on the Level 202 camera of release `20261203-electric-seams-v1`, on a Level 1 sphere, on the regular periodic screen and on the Level 6 sphere of the signal race. Retrospective exact computation on simulated preparations. One transverse channel per momentum. No second transverse response and no common limiting speed are measured. Local grade Partial; filing verdict HOLD.

## Equations

**Local update.** A strict write or booked exchange moves charge and writes the seam it crosses:

$$E'(a,b) = E(a,b) + Q'(a) - Q(a), \qquad E(a,b) = -E(b,a).$$

The declared face step on an oriented face chart with boundary matrix $C$ and $DC = 0$:

$$B' = B - h C^T E, \qquad E' = E + h C B', \qquad h = 1/3.$$

**Released pulse.** With all bookings stopped, the loop-minus-parked difference satisfies

$$E_{n+1} - 2E_n + E_{n-1} = -h^2 C C^T E_n, \qquad D E_n = 0,$$

and the face words satisfy $B_{n+2} = (2I - h^2 K) B_{n+1} - B_n$ with $K = C^T C$.

**Neutral instrument.** A neutral mark takes two booked contacts with each of three gateways at equal weight. On a complete neighbourhood three of nine words return and six reach distinct translated owners. Write $P$ for the two-contact averaging operator. The displacement covariance is

$$\Sigma = \tfrac{2}{9} Q, \qquad Q = \begin{pmatrix} 2 & -1 \\ -1 & 2 \end{pmatrix},$$

and the range instrument assigns $r^T \Sigma^{-1} r$ to a displacement $r$. In the interior $K = 9(I - P)$, so at $h = 1/3$ the neutral records predict $B_{n+2} = (I + P) B_{n+1} - B_n$. On a finite opening, with $D$ diagonal and equal to three minus the observed two-contact returns, $K = 9(I - P) - D$ and

$$B_{n+2} = (I + P + D/9) B_{n+1} - B_n.$$

**Transverse channel.** On the regular screen the two vertex constraints at a nonzero momentum leave one electric column. Three seam receivers on one star read $y_j = 2 \sin(a_j \cdot k / 2)$ along $a_j = (1,0), (0,1), (1,-1)$; the gradient is $g = Q^{-1} A^T y$ and the electric vector is proportional to $(-g_2, g_1)$. With $R^2 = k^T Q k \le 1$ the longitudinal fraction is at most $R^2/(24 - R^2)$.

**Dispersion and speeds.** $\omega = 2 \arcsin(h \lVert y \rVert / 2)$ per field update, $\cos \omega = 1 - h^2 \lambda / 2$ for a face eigenvalue $\lambda$. The group velocity obeys $v^T Q^{-1} v < h^2$, so in the neutral range $v^T \Sigma^{-1} v < \tfrac{9}{2} h^2 = \tfrac{1}{2}$ per reference interval squared. A tag that covers displacement $r$ in $n$ reference intervals has squared speed $r^T \Sigma^{-1} r / n^2$.

**Ruler test.** Delays $d_{0i}$ from a centre face and $d_{ij}$ between three leaves fit a Euclidean configuration with one scale only if the Gram matrix $G_{ij} = (d_{0i}^2 + d_{0j}^2 - d_{ij}^2)/2$ is positive semidefinite. A silent leaf pair whose centre delays sum below the window violates the triangle inequality.

**Race.** For each channel, the two-way time on one observer's own hand against the chain range by least squares with an intercept; misfit $y/(\text{intercept} + \text{slope} \cdot x) - 1$.

## Terms and code

Paths are relative to the repository root.

| Term | Code |
| --- | --- |
| Seam rule and face step | `model/candidate_laws/reciprocal_seam/electric.py`, `repair_terms`, `swap_term`, `ElectricField.step` |
| Face chart on Level 1 and the slice; released pulse; tangent modes | `model/candidate_laws/reciprocal_seam/openwave/row_29/finite_pulse.py`, `enrolled_faces`, `pulse`, `tangent_modes` |
| Camera charts, launch, magnetic integration | `.../row_29/spatial_carrier.py`, `camera_charts`, `source`, `prepare_wave`, `magnetic_records` |
| P, Σ, held prediction, missing returns | `.../row_29/wave_clock.py`, `neutral_range`, `range_transfer`, `finite_range_transfer` |
| Group speed bound, tags, rank-49 race | `.../row_29/wave_clock.py`, `group_speed_bound`, `receiver_trials`, `release_race` |
| Transverse reconstruction | `.../row_29/screen_field.py`, `local_transfer`, `reconstructed` |
| One face mode per momentum | `.../row_29/TangentMode.lean`, `every_transverse_reading_is_one_face_mode` |
| Three receivers, ranks, decoding | `.../row_29/wave_observability.py`, `private_seam`, `certify_array`, `decode_experiment` |
| Identification under errors | `.../row_29/pulse_identification.py`, `separation`, `comparison_error_audit`, `native_checks` |
| First readings on the camera | `.../row_29/camera_pulse.py`, `first_front`, `observe` |
| Ruler test | `.../row_29/wave_ranging.py`, `gram_verdict`, `completion_verdict` |
| Paired carriers and three-arm opening | `.../row_29/paired_wavefront.py`, `folded_spectrum`; `.../row_29/polarization_channels.py`, `read_opening`, `shared_momentum` |
| Race fits | `model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/lib.mjs` (least squares and misfit), `race.mjs`, `independent_check.py` |

## Results beside their gates

| Result | Gate | Value |
| --- | --- | --- |
| Held magnetic readings | 0 disagreements | 3,504 of 3,504 (1,128 + 2,376), all six corners |
| First readings of the released pulse | first nonzero −1/9 at step 1, +1/81 at step 2; 0 with curl off | as stated on both charts |
| Faces reached | ideal signed reader | 103 of 188 by update 16; 85 in other components |
| Three receivers | rank 103 and 206 | 35 and 70 updates; 34 and 69 with calibrated initial readings |
| Identification | unique at threshold 1/9 | 207 of 207 in 140 updates, minimum distance 18, eight wrong reports corrected, contrast errors to 1/1000 |
| Transverse fraction | at most R²/(24 − R²) | at most 0.00123 percent over 74 momenta; frequency error at most 1.56 percent |
| Limiting group speed squared | 9h²/2 | 1/2 in the neutral range per reference interval squared |
| Tags | below 1/2 for a limiting speed | 3/4 and 9/16 on one exchange per appointment; 3/16 and 9/64 on alternate appointments |
| Ruler | no Euclidean fit | 46 of 46 tripods incompatible at every floor |
| Race, control sphere | one function of range | mean misfit 0.70 percent over 300 pairs (slope 27.42, intercept −1.08) |
| Race, registered enrollment | pulse reaches the reflectors | ring chart 0 of 24; simple-face chart mean misfit 25 percent |

## Where `headline.py` recomputes and where it reads back

`headline.py` recomputes P and Σ from the kernel counts, the first magnetic impulse 9(P − I)e₀, the speed 1/2, both tag speeds and both alternate speeds from the arrival records, the race order counts, the dispersion cosines and the linear-frequency control 17/81, the transverse fraction over all 74 momenta from the seven measured impulse responses, the folded spectrum and the three-arm determinants, the camera counts, the Euclidean verdicts of all 46 tripods, and the race fit from the 300-pair table. It reads back, in plain words: the held disagreement counts of the 3,504 readings (the receipts keep counts, not the readings), the ranks and update counts of the receiver arrays, the identification panels, the ring-chart and simple-face race summaries, and the rank one of each tangent mode.

## Not computed

No field reading on the area-weighted complete-sphere chart, no second transverse response, no physical range or proper time for the pulse, no detector that absorbs the wave, no changed face law on the same chart, and no prospective run. The research replays that need the mounted archive or the collider were not rerun for this package.
