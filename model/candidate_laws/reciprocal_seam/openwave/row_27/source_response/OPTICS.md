# When a source makes an electric receiver report a later arrival

The right middle seam first reports positive excess electric energy at appointment 1 after a left launch. Releasing another tour from the right moves that alarm to appointment 2. Reversing the probe tour in a third preparation separates the energy carried by the probe from its interference with the source. The separated probe reaches the same head at appointment 1 in both source settings. An actual extra wait moves it to appointment 2. These are resolved differences on the enrolled three-face replica. An appointment counts a local read between booked face updates. Inferring a proper-time delay requires a clock at the receiver. [Protocol](PROTOCOL.md) · [Exact readings](optics.json)

## What the owners compare

The emitter at 1557806150 prepares the registered sharp birth branch, of probability one half. Its charged stock travels around the selected left or right rim and returns. Each of four seam pairs compares its oppositely signed readings before the next free update. The two middle pairs read in the central face's orientation. The right pair reads from 1557806884 toward 1557806168. The far pair reads from 1557806169 toward 1557806171. The addresses and enrolled edges come from the Level 202 electric archive at radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The trials are fresh sharp-stock preparations on routes reconstructed from that booking. [Source apparatus](../../row_26/neutral_field_source/README.md) · [Native charge tours](../../row_29/spatial_carrier.py)

At each setting the owners obtain three readings on matched replicas. The sham carries the background field alone. Positive and negative probe arms use the two senses of the same charge tour. The local energy reader assigns \(U=E^2/2\) in squared charge-thirds to its measured seam flux. For background reading \(b\) and signed probe increment \(s\), the native linear update gives \(E_0=b\), \(E_+=b+s\), \(E_-=b-s\). The measured one-sided excess is \(U_+-U_0=s^2/2+bs\). The even excess \((U_++U_-)/2-U_0=s^2/2\) isolates the probe. The odd contrast \((U_+-U_-)/2=bs\) measures the interference. All three raw energies include the actual parked charge-reference field.

| Right middle seam, left launch | Appointment 0 | Appointment 1 | Appointment 2 |
|---|---:|---:|---:|
| Ordinary one-sided excess | 0 | 1/18 | 112/729 |
| Released right source, one-sided excess | 0 | −1/6 | 938/729 |
| Even excess, both preparations | 0 | 1/18 | 98/729 |

At appointment 1 in the crossed preparation the raw energies are \(2/9,1/18,1/2\) in sham, positive and negative order. A threshold of 1/36, halfway up the first ordinary response, gives the same decisions as the positive-excess alarm in the table. Each decision survives absolute error strictly below 1/36 in the *excess*. A negative left background moves the one-sided positive alarm to appointment 3. The balanced alarm stays at 1. This distinguishes source-dependent detection from a change to the propagation of the signed tag.

At appointment 1 the two middle seams give balanced excesses \((2/9,1/18)\) for a left launch and \((1/18,2/9)\) for a right launch. Their template determinant is 5/108. The two receivers distinguish these unit launch directions in every admitted source setting. Energy alone merges the signs of a given launch. An angular deflection would require a calibrated sky bearing. A matched right launch in the neutral star is unavailable on this route. Three source owners share the rim, and the actual swaps leave three stock readings changed for each tour sign. The receipt retains those addresses and stocks. The disjoint left launch preserves the star. [Arm records](optics.json)

## A far receiver tests the propagation law

The signed series at a single outer seam identifies the complete scalar recurrence of this launched sector. Form \(H_{ij}=E_{i+j}\), \(0\leq i,j<6\), from the ordinary left probe relative to its sham. The determinant is \(-68/94143178827\). Every time-independent linear recurrence of order below six would make these six columns dependent. Appointments 0 through 11 determine the next-sample coefficients in oldest-first order,

\[
(-1,\ 4,\ -673/81,\ 2512/243,\ -673/81,\ 4).
\]

The local record predicts the next 13 far readings recursively. The first is \(55304679587/94143178827\). Applying the same coefficients to the first six readings of each channel reproduces appointments 6 through 24 at all four seam pairs for eleven admissible source/launch pairs. The 836 comparisons count deterministic checks on this wiring and share the same two signed tour responses. [Forecast and receiver code](optics.py)

An independent calculation uses the oriented edge-by-face incidence \(C\). Its Gram matrix has diagonal 6 and nearest-neighbor entries −1. A returned tour starts with \(E=Cq\) relative to sham. At step \(h=1/3\), the booked kicks give \(b'=b-hC^TCq\), \(q'=q+hb'\) for the three face readings \(b\) and three tour coordinates \(q\). The characteristic polynomial of this six-coordinate update equals the one measured at the outer seam. The rank claim concerns the uniform free bookings, the three active faces and their launched circulating sector. Static flux and changes to other degrees of freedom can escape this experiment. [Signed face geometry](../../row_29/layer2_receiver/native_line.py)

Two controls recover a real shift. Holding all faces on the first booking delays the entire signed trace by one appointment. A changed law applies the same two positive electric and magnetic kicks to the same oriented incidence in the opposite order. It retains the divergence and the characteristic polynomial, but the electric reading at every head shifts one appointment for these zero-initial-magnetic probes. Thus measuring the poles alone cannot certify the timing. Together, the three-arm energy, launch direction and impulse comparisons distinguish a shifted free signal from a shifted detector alarm. The Row 27 null-ray, observer-clock and astronomical calibration premises remain open here.

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.optics --verify` to reproduce the receipt from the deposited wiring.

## Can the same receiver tell which source fired and whether the probe was withheld?

On the four-route preparation, the receiver at 1557806884 stops its local hand at the first *balanced* crossing of 1/36. It retains two further bits at that event, one for each probe polarity whose one-sided excess reached the threshold. Fresh replicas reproduce the deposited 13-appointment balanced histories at both heads, the six ordinary one-sided alarms, and the two withheld-source alarms. The stored quadrature counts also reproduce both original timing intervals. [Four-route acquisition](../../row_26/four_routes/README.md#4-make-an-optical-detector-that-can-appear-to-register-a-delay)

| Released right source | Bits at the ordinary arrival (+ probe, − probe) | Bits after withholding the probe one booking |
|---|---|---|
| Negative tour | 1, 0 | 0, 1 |
| Blank | 1, 1 | 1, 1 |
| Positive tour | 0, 1 | 1, 0 |

The right-tour field changes sign between the two arrivals, from −2/3 to +59/27 above blank. The same two bits can therefore represent opposite sources. The independently calibrated local hand distinguishes early from late. With the earlier signed source calibration fixing the polarity convention, the two bits then identify the source in **all six preparations**. Each new preparation has a separate simulated clock bank, with at least 97% simultaneous coverage over the six. The smallest margin of the two one-sided comparisons from their threshold is 5/324 in excess-energy units. This recovers the source orientation and an imposed launch delay on the declared three-source, two-launch menu. The balanced time alone carries no source label. [Decoder and counts](pulse-reader.json) · [Executable](pulse_reader.py)

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.pulse_reader --verify` to reproduce this comparison.
