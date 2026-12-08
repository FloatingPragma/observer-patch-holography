# Row 22 method note: separation work of a booked colour third

**Scope**: the field-contrast budget and local booking payments of one third of the electric unit transferred between a colour and a neutral retained single, on the radius-4 to radius-24 cameras of Level 202 run `level202-r7904`, under commissioned full bookings and forward face updates at $h=1/3$; the charge-only cost at equal journal arrival counts; the colour-relabelling equality of the registered seam comparisons on Level 2; and the singlet and octet spectra of the material meter on one commissioned three-cell chamber. Units are squared thirds of the electric unit and material-meter units. No length, energy or GeV/fm calibration enters. Local grade Partial; filing verdict HOLD.

## Equations

**Local update.** Each seam $e=(a,b)$ carries an oriented electric reading $E_e$ in thirds, read with opposite signs by its two owners. A full booking of stocks across $e$ changes it by the calibrated charge $d$ that crosses:

$$E_e \to E_e + d .$$

On a declared face chart with oriented boundary matrix $C$ and step $h=1/3$, a forward face update reads

$$B' = B - h C^{T} E, \qquad E' = E + h C B' .$$

**The observers' instrument.** The two owners of a booked seam total the local payment from their pre-booking reading and the incident face readings,

$$w = d\left[E_e + \tfrac12\left(d - h (CB)_e\right)\right].$$

The payments of a program sum to the change of the field budget

$$U(E,B)=\tfrac12\left(\lVert E\rVert^2+\lVert B\rVert^2-h\langle E, CB\rangle\right),$$

which every forward face update conserves. On two matched copies, one with the booking program and one parked, the observers subtract their field words and form the contrast budget $U(\Delta E,\Delta B)$.

**The observables.** For one booked third and neutral spectators, an integer current word $j$ with the face clock held gives $U \ge d/2$ over $d$ shortest enrolled contacts. With forward face updates and closed face circulations, the attainable infimum at fixed endpoints is

$$U_{\inf} = \min_{z} \tfrac12 \lVert P(j+z)\rVert^2, \qquad P = I - C G^{-1} C^{T}, \quad G = C^{T}C,$$

with $z$ ranging over integral cycles. Every finite program on sharp integer input keeps $2U$ in $\mathbb Z[1/3]$. The charge-only comparison between donor $s$ and receiver $t$ is the effective resistance

$$R(s,t) = \min_{Df=q} \sum_e f_e^2, \qquad q_t = 1, \quad q_s = -1 .$$

The material meter on the chamber is

$$H = \sum_{uv}\left[8(n_u-n_v)^2 + \tfrac12(I-S_{uv})\right],$$

with $S_{uv}$ the exchange of whole stocks. In the singlet and full octet sectors at equal electric charge, $0 \le H_{\mathbf 1}\otimes I - H_{\mathbf 8} \le \tfrac32 I$, and the first sector difference in a moment at $d$ mobile hops from contact is $\Delta\langle H^{2d+1}\rangle = \tfrac34 4^{-d}\sum_w N_w^2$.

## Terms and code

| Term | Research code | Package replay |
| --- | --- | --- |
| Seam reading, booking update, face step | `model/candidate_laws/reciprocal_seam/electric.py`: `ElectricField.read`, `swap_term`, `ElectricField.step` | `headline.py`: `opening_word`, `add_circulation`, `step` |
| Camera, enrolled seams, refusals, faces, bookings | `model/candidate_laws/reciprocal_seam/openwave/row_22/source_chart.py`: `load_chart`, `booking_bank`; `row_04/phase_domain.py`: `enrolled_hexagons` | `chart`, `hexagons`, `bookings` |
| Local payment $w$ and budget $U$ | `row_22/field_control.py`: `WorkReader.book`, `WorkReader.budget` | `budget`; net payment as the change of $U$ |
| Contrast budget on matched copies | `row_22/native_work.py`: `snapshot_contrast`, `drive` | `run_program` |
| The 197-booking program | `row_22/field_control.py`: `controller`; `row_22/native_work.py`: `circulation_program` | read from `native-work.json`; booking count recomputed in `booking_count` |
| Stationary projection and infima | `row_22/booking_infima.py`: `FaceSector.minimum`, `report` | `stationary_minimum`, `solve_integer` (exact Bareiss elimination) |
| Finite pulse programs and reversal | `row_22/booking_infima.py`: `finite_witnesses`; `row_22/test_booking_infima.py` | `run_program` with the stored pulse words and their sign reversal |
| Charge-only bounds $R(s,t)$ | `row_22/relaxed_potential.py` | read back from `relaxed-potential.json` |
| Colour-relabelling equality | `premises/fractional_endpoints/colour_work.py`; `ColourBlind.lean`: `run_class` | read back from `colour-work.json` |
| Material meter and route register | `row_22/colour_channel.py` | contact mean, block bounds, ground-line difference and the 24 first-moment contrasts recomputed from `colour-channel.json` |

No line numbers are given. All research paths are relative to the repository root.

## Results beside their gates

| Result | Value | Gate |
| --- | --- | --- |
| Parked copy of the original opening, radius 24 | 1/2 | equals 1/2 at every radius |
| Driven contrast budget, radius 24 | 284/729 | below 1/2, terminal charges unchanged |
| Net local payment on the archived background, radius 24 | 565/1458 | equals the change of $U$ |
| Bookings and forward face updates of the program | 197 and 3 | as stored |
| Infima of the 28 one-contact transfers | 8 equal 1/2; 20 below, least 0.339736; original opening 25615/72102 | equal the exact stationary minima |
| Finite budgets on the twenty | 217/486 to 530183/1062882 (0.446502 to 0.498816) | strictly between infimum and 1/2; $2U \in \mathbb Z[1/3]$ |
| Reversed pulses | 20 of 20 above 1/2 | all above 1/2 |
| Charge-only cost at eight arrivals, radius 24 | [3.679512, 3.784086] and [2.187728, 2.230821] | disjoint |
| Colour relabelling | 1,764 checks, 0 failures; work difference 0 | equality on every program (`run_class`) |
| Material sector difference | separated {0, 1}, contact {1/2, 3/2}; ground lines differ by 1.158424 to 1.158426 | within $[0, 3/2]$ |

## Not computed

- No physical energy, length or tension. No conversion to GeV/fm.
- No colour-dependent separation energy beyond contact, and no reader-level planted colour link.
- The package replay does not repeat the stock-level replay of the 197 bookings (spectator return and terminal charges), which needs the archived stock inventory of the mounted release. It does not recompute the charge-only Rayleigh bounds, the colour-relabelling checks, the material spectra or the route-register probabilities; it reads those back from the stored receipts and says so when it runs.
- No continuum limit, no three-direction chart and no transfer matrix along a named observer's clock.
