# Can observers survey an optical area and use it to predict a range?

On the complete Level 1 sphere, four closed electric loops and 27 seam readings suffice to recover the relative optical weight of every face. The observers used these weights to predict 2,415 readings from 23 different loops. Observer 0 then timed echoes from named stations on three nested apertures. At the outermost station it measured six propagation ticks. Two proposed conversions of aperture area to depth, each calibrated on the inner station, predict about four and eight ticks respectively. [Endpoint records, calibration and held echoes](readings.json) · [Replay](measure.py)

## Weighing a face with electric pulses

A source commissions a signed unit circulation around one enrolled face. An endpoint reads the change of its outward seam field after one comparison. The two ends of a seam use opposite outward signs. Only the launch order, signed incidence, common pulse amplitude and electric detector division (one millionth of the launch unit) enter the area inference. The source preparations are closed circulations, so they preserve electric divergence. The registered face step and its comparison clock are supplied. The independently recorded Level 1 release manifest has SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive, run index and Collider source digests also appear in the receipt.

Let C be the signed seam-by-face incidence, h the common step, and A the face weights in the registered evolution. Pulse j begins with the electric loop Cⱼ and zero magnetic field. After one comparison, endpoint e reads

    ΔE(e,j) = −Σ_f C(e,f) (CᵀC)(f,j) w(f),     w(f) = h²/A(f).

Observers solve for the 27 values of w from launches around faces 0, 8, 11 and 24. These launch addresses were selected using incidence alone. In the class of unit, single-face loops read one comparison later, every set of three or fewer misses at least one face in the sum. The selected 27 scalar readings have an integer coefficient matrix with determinant 44,789,760. Its inverse has exact maximum absolute row sum 37/6. Rounding each reading to one detector division thus bounds every recovered w within 0.000003084. Inverting and normalizing gives optical area shares independent of the common h and area scale. The receipt includes every signed launch loop, endpoint pair, training address and counter reading needed for a separate inversion.

The 23 withheld launches returned 2,415 seam readings. All lay within the propagated error, including detector rounding. The greatest discrepancy from the central prediction was six divisions. A uniform optical weight would give equal absolute signals at two selected ports. Their actual counts were zero and 243,678 divisions. Reversing the training loops reversed their signals, and the parked launches read zero throughout.

## From an oriented aperture to a clock reading

Observer 0 launches from its incident face 1. The side of each aperture is fixed by including the source and its successive layers of adjacent faces, established from their shared seams. Each reflector is the first face by address in its layer with a separately assigned host. This marks a physical answering port. The source aperture already covers about 5% of the optical area. It has a finite footprint even at zero range.

| Aperture layer | Optical area share | Answering observer | Clock stamps at launch and return | Round trip after instrument delays |
|---:|---:|---:|---:|---:|
| 0 | 0.04999464–0.05000556 | Source 0 | Origin | 0 by convention |
| 1 | 0.36246971–0.36253048 | 18 | 3 → 14 | 2 ticks |
| 2 | 0.73747899–0.73752024 | 6 | 3 → 16 | 4 ticks |
| 3 | 0.94999577–0.95000420 | 33 | 3 → 19 | 6 ticks |

The hosts reconstruct the pulse and reply from signed outward samples delivered along enrolled routes. The source subtracts the calibrated report delays of the two hosts, the one-comparison response on each leg, and any deliberately booked wait. Reversing the sign and waiting three comparisons delays the return by exactly three. Silencing the responder removes the reply. A second decoder uses the measured optical weights and their errors with the boundary sums. It recovers every trigger stamp. The positive trials include the outward samples and delivery paths for checking the clocks independently. [Boundary radar calibration](../../row_21/optical_distance/README.md)

Suppose the aperture share s corresponds to a radial shell with r/R = √s. For a prompt flat return the proposed time is proportional to √s. For a static de Sitter return it is proportional to atanh(√s). Subtract the value at the source aperture in each model and calibrate its sole remaining scale on the two-tick return. The layer-2 predictions are 3.3560–3.3570 and 4.5251–4.5267 ticks. The layer-3 predictions are **3.9684–3.9695 and 8.3187–8.3211 ticks**, against the observed **six**. Both disagree at layer 3 even if given a full tick of output tolerance. The endpoints above propagate the area readout bounds through the two calibrated formulas.

The experiment distinguishes the illuminated side, measures relative optical area, and supplies a returning signal on its screen. On these ports neither direct conversion predicts the last return. A shell at a new depth would require an independently addressed radial port and a physical correspondence between its transverse proper area and its radius. This experiment gives no horizon area in square metres, third propagation direction, or cosmological constant. OW-21 keeps its audited Partial grade and OW-28 stays Open. [Earlier cap–complement experiment](../cap_rim_echo/README.md) · [Horizon and proper-area theorem requirements](../README.md)

Run from the RER root with the release mounted. The `--level-manifest` option accepts its path on another mount.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.optical_area.measure
```
