# Method note (G5): row 21 on Reciprocal Seam

**Scope**: Lorentz covariance read on six separate constructions of Reciprocal Seam: an optical clock and ruler on a periodic planar screen built from the measured Level 202 face stencil (C1), frame descriptions of a supplied chart of 19 recorded events (C2), a smooth embedding of the 379-event credited union of four Level 202 observers (C3), a signal race on the complete Level 6 sphere under a declared calendar (C4), commissioned radar and clock copies at the rank-43 mouths (C5) and a finite detection cone in the neutral one-stock sector (C6), with the rank-43 contact records (C7) and the rank-10 flux comparison (C8). All results are retrospective. Local grade Partial; filing verdict HOLD.

## Equations

**Local update.** With oriented face boundary $C$ and step $h$ the source-free field step is

$$B' = B - h C^{T} E, \qquad E' = E + h C B', \qquad DC = 0,$$

with $h = 1/3$ declared ([SPEC](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)).

**C1, observers' instrument.** On a periodic planar array of period $N$ each face repeats the measured seven-point stencil. For a profile of the site phase $z = (um + vn) \bmod N$ the magnetic readings obey the exact second-order face equation, with dispersion

$$\sin(\theta/2) = c \sin(k/2), \qquad c = h\sqrt{2}.$$

Each held face reads its two release copies. With $Z_0 = 0$ and $Z_j$ the complex reading after $j$ updates the receivers measure $\cos\theta = Z_2 / (2 Z_1)$, and the two-sample analyzer $[Z_{j+1} - e^{i\theta} Z_j]/Z_1$ selects the traveling component.

**C1, observable.** Two trains at windings $r$ and $-l$ and a stationary reference at $b$ with $b^2 = rl$ define, with $a = 2\pi/N$, the frame map

$$M_N = \begin{pmatrix} (\theta_r+\theta_l)/(2\theta_b) & -ca(r-l)/(2\theta_b) \\ -(\theta_r-\theta_l)/(2cab) & (r+l)/(2b) \end{pmatrix}.$$

The limit is $L$ with diagonal $\gamma = (r+l)/(2b)$ and off-diagonal $-\sigma$, $\sigma = (r-l)/(2b)$, so that $\gamma^2 - \sigma^2 = 1$. With $\epsilon = [a \max(r,l,b)]^2/24$ the operator norm of $M_N - L$ is at most $2\gamma\epsilon/(1-\epsilon)$. The moving origin has speed $-M_{10}/M_{11}$ and tick rate $M_{00} - M_{01}M_{10}/M_{11}$. The observable is the maximum, over the seven receiving lines, of the difference between the held waveform and its forecast under (i) the limiting boost, (ii) the measured finite chart $M_N$, (iii) a common time with the same ruler matched to the moving origin.

**C1, sharp front.** A unit circulation released on one face gives first magnetic changes at update $j$ along $(j, 0)$ of magnitude $h^{2(j-1)}$. The front advances one face per update, $2/\sqrt{3}$ in planar units, which is $\sqrt{6}$ times $c$ at $h = 1/3$.

**C2.** For points $(t, x, y, z)$ of the supplied chart and $v = \pm 3/5$, $\gamma = 5/4$: $t' = \gamma(t - vx)$, $x' = \gamma(x - vt)$. The observable is the sign of $\Delta t^2 - \Delta x^2 - \Delta y^2 - \Delta z^2$ and of $\Delta t$ for every pair, compared with the transitive closure of the recorded covers.

**C3.** Event of rank $r$ at time $9r/8$; graph distance $d$ and Riemannian distance $D$ obey $d \le D \le 17d/16$. Related pairs have $d = r$, unrelated pairs $d \ge r + 2$; with ranks at most 8 the margins are at least $1/16$ and $1$.

**C4.** For channel two-way times $y$ against the chain range $x$: least squares $y \approx c_0 + c_1 x$, misfit $m = y/(c_0 + c_1 x) - 1$, harmonic of order $k$ equal to $2|\langle m e^{ik\vartheta}\rangle|$ over the bearings $\vartheta$ of the chain chart.

**C5.** Radar range $R$ = intersection of the two half round trips less the far turnaround. Uniform legs predict the reunion reading $\sqrt{T_+^2 - R^2} + \sqrt{T_-^2 - R^2} + T_{\rm dwell}$.

**C6.** For a receiving region at owner distance at least $r$ after exposure $t$:

$$p_r(t) \le \inf_{\mu \ge 0} \exp[-2\mu r + |t| \sinh \mu].$$

**C7.** Fresh-address, productive-ancestry and carried-origin relations are bit fields per source event; the counts are their populations over the 903 pairs. On four enrolled faces with $K = C^{T}C$ (diagonal 6, shared sides $-1$): $B_{n+1} = B_n - h s_n$, $s_{n+1} = s_n + h K B_{n+1}$.

**C8.** On one six-seam face $s_{n+1} - s_n = 6hB_{n+1}$, $B_{n+1} - B_n = -h s_n$, hence $s_{n+1} = (4/3)s_n - s_{n-1}$ with $s_{-1} = s_0$ and $s_4 = -71 s_0/81$.

## Terms and code

Paths are repository-relative. No line numbers are given.

| Term | Research code | Package replay |
| --- | --- | --- |
| Face step $B', E'$ | `ElectricField.step` in `model/candidate_laws/reciprocal_seam/electric.py` | not recomputed |
| Stencil, face records | `calibration`, `face_records` in `model/candidate_laws/reciprocal_seam/openwave/row_21/signal_order/phase_frame.py` | not recomputed |
| Two-sample analyzer, $\theta$ | `read_winding`, `read_train` in the same file | not recomputed |
| $M_N$, $L$, error ceiling | `frame` in the same file | `check_phase_frame` in [headline.py](headline.py) |
| Held waveform and the three forecasts | `held_waveform` in the same file | `check_phase_frame` |
| Sharp front | `sharp_front` in the same file | `check_phase_frame` |
| Frame descriptions | `measure` in `model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order/frames.py` | `check_frames` |
| Embedding margins and dimension test | `comparison`, `dimension_test` in `model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order/embedding/thickening.py` | `check_embedding` |
| Race fits and harmonics | `fit_harmonics` in `model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/independent_check.py`; `race.mjs` | `check_race` |
| Radar, reunion forecast | `echo`, `forecast`, `result` in `model/candidate_laws/reciprocal_seam/openwave/row_21/signal_order/clock_signal.py` | `check_clock` |
| Detection ceiling | `tail_bound`, `first_rare_shell` in `model/candidate_laws/reciprocal_seam/openwave/row_21/signal_order/signal_cone.py` | `check_cone` |
| Journal relations | `productive_ancestors`, `supplier_paths`, `disputed_gateway` in `model/candidate_laws/reciprocal_seam/openwave/row_21/signal_order/journal.py` | `check_journal` |
| Rank-43 birth and face recurrence | `contact`, `differential_field` in `model/candidate_laws/reciprocal_seam/openwave/row_21/signal_order/birth_signal.py` | `check_journal` |
| Rank-10 face record | `single_face_record` in `model/candidate_laws/reciprocal_seam/openwave/row_21/reciprocity.py` | `check_recurrence` |

## Results beside their gates

| Construction | Result | Gate | Source of the number |
| --- | --- | --- | --- |
| C1 | Lorentz forecast error 0.0160541 at N = 512, falling from 0.4612285 at N = 64 | below the stored bound 0.0311203; falls with N | recomputed from the seven measured and forecast values |
| C1 | Measured phase chart 0.0133787; common time at the moving origin 0.8989371 | below 0.0373713; common time above the Lorentz error | recomputed |
| C1 | Speed 0.799645, tick rate 0.599906, spacing ratio 0.6 at (9, 1, 3) | matrix error 0.00078955 below 0.0016951 | recomputed from the frame matrix |
| C2 | 81 causal, 90 spacelike; first-update gap +225/4 and −225/4 | every comparison kept | recomputed from the chart and covers |
| C3 | 71,631 pairs = 10,131 + 61,500; 5,125 cross-view | margins 1/16 and 1; one dimension realizes at most 2 of 3 adjacencies | margins and permutations recomputed; pair counts read back |
| C4 | F at the envelope peak: 27.42 per unit of chain range, −1.08, mean misfit 0.70 percent; F/J from 0.97 to 1.36 | sixth harmonic of F below the random level | recomputed from the 300-pair table (bearings rounded in the table) |
| C5 | Radar 3.137905 to 3.146376; uniform-leg reunion 31.812528 to 31.842070; transported 1.042969 to 1.051546 | transported below the forecast | radar and forecast recomputed; elapsed intervals read back |
| C6 | First radius at one percent: 4, 5, 7, 9, 12, 18 at exposures 1/4 to 16 | every computed shell probability below its ceiling | recomputed |
| C7 | 384, 381, 363 of 903 pairs; 4,096 offers, one catalogue; first magnetic readings 1, 1/9, 1/81 | three different counts | counts recomputed from the bit fields; catalogue count read back |
| C8 | $s_4/s_0 = -71/81$; source-end flux $71e/243$ | the table of the README | recomputed from the stated equations |

The stored bounds of the C1 waveform errors, every C5 elapsed interval, the C4 random-bearing percentiles, the C3 pair counts and the single receiver catalogue of C7 are read back from the receipts. The script says so in its output.

## What was not computed

- The C1 propagation on the periodic screen, the Fourier analysis and the analyzer; the C4 race on the sphere; the C3 embedding of the full 379-event graph, which needs the mounted archive; the C5 and C6 evolutions and their draws; the C7 asynchronous journal replay; the C8 replay of 932 services per arm and the one-cell action. These are the research replays named in [RECEIPT.json](RECEIPT.json).
- A changed face update on C1, a freely moving body with a clock of its own, a clock comparison that fixes the face steps per committed record, a third spatial direction on C1, and the two-way time of light on the area-weighted chart.
