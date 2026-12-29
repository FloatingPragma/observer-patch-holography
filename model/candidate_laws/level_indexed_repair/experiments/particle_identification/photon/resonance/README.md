# Which frequency does a single capture reveal?

**One free flight from 1940 starts a measurable oscillation at 160. Its period follows the receiving instrument.** The counted flight makes 16 ordinary payments. The last, 417→160, fills a vacancy. With the source then off, a separate pilot at 167 pays successive clock credits to 160. Observer 1601 reads which quadrature of the mounted receiver exceeds ½. Changing its dwell changes the reported phase on exactly the same science and pilot books. [Plan](PLAN.md) · [Bilateral records](books.json.gz) · [Independent radial calibrations](../../energy/flight/README.md)

| Pilot receipts after capture | 0 | 3 | 6 | 10 | 13 |
|---|---:|---:|---:|---:|---:|
| Four radial dwells per receipt | Re+ | Im− | Re− | Im+ | Re+ |
| Five radial dwells per receipt | Re+ | Im− | Re− | Re+ | Im− |
| Four dwells, source off, replacement payment 417→160 | Re+ | Im− | Re− | Im+ | Re+ |
| Four dwells, source off, direct deposit at 160 or blank | dark | dark | dark | dark | dark |

Each cell lists every signed component above threshold. Each component has its own reporter fork at the stated cut. Observer 1601 receives payments from 160 then 1606 for yes and the reverse order for no. All comparisons use the same reporting budget. A separate prior assay branches from the identical flight capture and prices a witnessed task, 167→162. It costs one additional grant after the capture, one after direct deposit and two in the blank. Thus the flight supplies one unit of substitutable work and an event capable of starting the oscillator. Direct placement of that much work gives a different physical trigger reading. [Task price and controls](../angular_aperture/work/README.md)

## A held receiver can distinguish two input periods

In a separate experiment a later observer recovers four pulse dates from the native first-pair page after the drive stops. An irregular train tests the same prediction. [Receipt timing with no radial pickup](strobe/README.md)

The first drive is the flight. Three subsequent paid pulses from 417 arrive after gaps of 6 or 13 credits of 160. Both programmes end at credit 40 with exactly four drive receipts and 36 pilot receipts. Observer 1601 receives the following threshold orders. Resetting the relative phase between impulses retains their four separate unit powers. A local 417→160 replacement for the initial flight reproduces every reported bit.

| Drive spacing at 160 | Four-dwell power predicted from separate calibration | Above ½? | Above 8? | Reset above ½ / above 8? |
|---|---:|---:|---:|---:|
| 6 credits | 0.20797–0.20829 | no | no | yes / no |
| 13 credits | 15.99524–15.99666 | yes | yes | yes / no |

The actual readings are the two paid threshold orders. The ranges are predictions in squared single-impulse amplitude units. To reproduce them, decode observer 2603’s independent signed calibration at four dwells, (7,423,474, −3,906,502), with gain 8,388,607 and at most half a code error per component. For a common positive spectral distribution let X be its unit complex phase per receiver credit, μ its mean and V = 1 − |μ|². Independent copies give Var(Xᵏ) ≤ k²V. Cauchy–Schwarz and telescoping then give |E[Xᵏ] − μᵏ| ≤ k(k−1)V/2. Four identical coherent impulses separated by g credits have total power 4 + 2 Σⱼ (4−j) Re E[Xʲᵍ] for j = 1, 2, 3. The reader carries the half-code errors through this bound, including all 39 steps. It applies the same argument to the separately paid five-dwell calibration for the held quadratures. [Reference quadratures](../../energy/flight/quadratures.json.gz) · [Exact rational checker](read.py)

## 1, 2a and 2b · What the records identify

The science release uses the prepared clockwise sector-2 opening on the complete Level 202 geometry. Its ordinary settlement runs without further grants until the vacancy captures the unit. The source and every primary word through capture match the earlier archive. The pickup is supplied apparatus. It rotates by the installed ground-mode phase on every receipt of 160 and adds one fixed positive impulse for a receipt from 417. Payer 167 advances the specified receiver clock. After science settlement the mounted service permissions admit only the stated clock, drive and reporting operations. Each tick uses a full paid three-door cycle at its payer. All payments are inside both checked collars (radii 15 and 16). [Acquisition](acquire.py) · [Four-dwell pickup](../../energy/flight/returns/README.md)

Under that mounting the observed single-flight ring has a principal period of about 12.97 receiver credits at four dwells or 10.38 at five. These periods use the calibrated phase branch. Integer sampling alone aliases phases differing by a whole turn per credit. Changing the reference exposure on the same capture changes the phase at credit 10. Removing all subsequent pilot and drive permissions leaves the settled science run without further receiver ticks. The train experiment measures relative phases among separately triggered impulses on the clock at 160.

The native incoming word at 160 and every later pilot input agree between the real single flight and the source-off last-link replacement. Consequently any causal readout using only that input stream, common mounting and independently matched reference has the same output distribution on the two preparations, including all post-drive samples. This leaves open what a different coupling to the incoming excitation could reveal. An energy–frequency test needs an independently varied or resolved frequency of the incoming excitation, a calibrated transfer of its energy on the same enrollment, and a correspondence between the clocks used. These records supply the work and resonance controls for such a test.

From this directory, run `python3 -IBS read.py` for the standard-library check and `python3 -IB acquire.py` for native reacquisition on both collars. The latter uses NumPy, SciPy and the reference C service.
