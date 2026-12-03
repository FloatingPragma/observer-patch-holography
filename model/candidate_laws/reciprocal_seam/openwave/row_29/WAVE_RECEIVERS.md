# What three observers can read from a released wave

A charged stock completes a circuit on Bernhard Mueller's Level 202 camera and returns to its starting station. After all transport stops, three fixed seam receivers can tell which of 103 circuits was traversed, in which direction, or whether the charge stayed parked. At the specified sensitivity, 140 updates suffice even if eight of their 420 reports are wrong. Two fixed seams miss an entire family of free waves. The reconstruction concerns the changing field on one connected part of the camera. [Finite receiver records](pulse-identification.json) · [Receiver addresses and blind fields](wave-observability.json)

## What launches and what arrives

The radius-7,904 manifest of release `20261203-electric-seams-v1` has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The two stations at address offsets 1557806150 and 1557806151 record the rank-49 contact. The outward change of −3 electric thirds selects a charged stock at the first station. The two compatible collar outcomes together have probability ½. The camera supplies 901 owners and 1,296 reciprocal gateway records. The experiment opens all 188 enrolled six-seam faces on 1,148 enrolled seams. The bookings, charge-balancing preparations, face openings and receiver settings are experimental interventions. [Released aperture and archive reader](../row_04/phase_aperture.mjs) · [Manifest](../../runs/level202-r7904/manifest.json)

Send the charge around the face at its birth and compare with a parked copy. Reversing the circuit reverses its signed current. In both directions every material stock is back at its initial post-birth site when the free wait starts. At a receiving face, integrate the signed difference on its six oriented seams. With the native step $h=1/3$, the accumulated magnetic difference changes by $-h$ times the present difference of the six-seam sum. The parked arm supplies the reference. Holding the field step at zero preserves the initial electric pulse and gives zero magnetic difference. [Native launches and signed reader](camera_pulse.py)

The rank-20 incoming-pulse experiment measures the same background subtraction on two faces: a charged and a neutral target give identical pulse responses during 2,160 quiet contacts. Its additive field theorem applies to the wider camera. Here the curl is $hC^T$, the return kick is $hC$, and each arm ends its booking before the read window. All remaining stocks are single and the ordinary repair returns them with zero current. Under these premises evolving the difference field gives exactly the signed on-minus-parked reading at every wait, for each arm's own balanced background. The rank-49 comparison checks this directly on all 188 faces through 32 updates. [Rank-20 charged and neutral targets](../row_02/defect_comparison/photon-recoil.md#an-independent-incoming-field-signal-at-the-rank-20-aperture) · [Additive field theorem](../row_02/defect_comparison/IncomingPulse.lean)

The launch occupies the six rim seams at wait zero. Its own magnetic word and the first neighboring faces respond at update one. At a distinct face a distance $d$ away on the face-adjacency graph, consistent orientation makes the shortest routes add with the same sign. The first absolute magnetic contrast is the number of such routes divided by $9^{d-1}$. On face 47 it is $7/9^{15}$ at step 16. A threshold of $10^{-6}$ detects that receiver at step 31. At threshold $1/100$, only 78 of 188 faces report a signal by step 32. The ideal signed reader resolves all 103 faces connected to the launch by step 16. The other 85 belong to separate components whose free updates cannot convey this launch. All waits count field updates. [All 188 first readings and missed detections](camera-pulse.json)

## Which waves can be distinguished

Number the faces by their sorted canonical rings. Face receivers 19, 30 and 86 each have a rim seam incident on that face alone. The observer at that seam reads its electric word at successive appointments. In the orientation of its face, the change divided by $h$ gives the face's magnetic word at the later appointment. The instrument consists of these three signed comparisons. The calibration uses only the enrolled wiring and the specified update. [Oriented addresses and receiver selection](wave_observability.py)

Let $C$ be the signed seam-by-face boundary matrix on the 103-face component, and $K=C^T C$. Its face columns are independent. If $Cx=0$, a rim with one incident face sets that face coefficient to zero. Each shared rim then propagates the zero to the next face. After release the native updates are $B_{n+1}=B_n-hC^TE_n$ and $E_{n+1}=E_n+hCB_{n+1}$. Consequently $B_{n+2}=(2I-K/9)B_{n+1}-B_n$. For $E_0=Cx$ and $B_0=0$ the first magnetic word is $-hKx$. These records contain every changing electric degree of freedom on the component. A stationary gradient or circulation in the kernel of $C^T$ cancels from the differences.

| Unknown preparation on the 103-face component | Fixed signed seams | First sufficient number of exact updates |
|---|---:|---:|
| 103 electric face coefficients with initially zero magnetic field | 3 | 35 |
| 206 electric and magnetic coordinates of a general free history | 3 | 70 |

The measurement matrices have full rank modulo 10,007, certifying nonzero minors over the rationals. Three explicit charge-free modes with eigenvalues 6, 7 and 8 have disjoint electric supports of 18, 11 and 60 seams. Any choice of two individual seams misses at least one mode at every wait. For a lower bound on time, 34 updates give three receivers only 102 values. In the general history, set $B_{35}=0$ and choose $B_{34}$ freely. The recurrence makes the 69 snapshots antisymmetric about wait 35. Their first 34 waits impose at most 102 constraints, so a nonzero history can give three quiet receivers throughout. These bounds apply to arbitrary rational active fields, fixed individual seams and ideal precision. [Rank certificates and modes](wave-observability.json) · [Native blind-mode controls](test_wave_observability.py)

The rank-49 loop reaches all 103 faces, yet its free evolution spans only 100 spatial directions. Each of the three compact modes vanishes on its launch face. To test the full reader, prepare a single charge-free field by adding signed loop currents with integer weights between −5,003 and +5,003. From the 105 exact differences taken over 35 updates the decoder recovers every weight. It checks the unrounded training records and predicts the next five readings on each of the other 440 active seams. All 2,200 held signed increments agree with independent native evolution. The bounded integer preparation permits unique lifting from the modular calculation. The simulated source and the observer reconstruction have separate inputs. [Decoder, held readings and scoped preparations](wave-observability.json)

## Reading the circuit with limited precision

On matched copies of the same herald, book a route to a chosen face, carry the charge round its rim, then retrace the approach. Three balancing references are fixed off every route. All 206 signed circuits restore the parked material configuration. The source library consists of these circuits and a parked control. Each receiver sends one of three reports per wait. It reports the sign at or above the absolute threshold and quiet below it. Compare the three records to predictions fixed by the signed wiring and initial current. The table counts preparations for which the reports uniquely identify a source and orientation. Thresholds use native magnetic words with electric inputs in thirds of $e$. [Preparation, decoder and six independently evolved signed trials](pulse_identification.py)

| Threshold | Updates | Distinctly identifiable preparations out of 207 | Identifiable with any one wrong report |
|---:|---:|---:|---:|
| 1/9 | 24 | 124 | 70 |
| 1/9 | 70 | 207 | 203 |
| 1/9 | 140 | 207 | 207 |
| 1 | 140 | 148 | 138 |

At threshold 1/9 and 140 waits the nearest two records differ in 18 places. Up to eight erroneous reports leave a unique nearest record. Nine substitutions in each of the nearest pair can produce the same record. The replay compares every pair in the library and independently evolves both orientations on the birth face and the first and last component faces in address order. It reads the three seams for all 140 waits and decodes the corrupted records. Sources outside the component can look parked. Other initial fields and unregistered launches require their own inference. [All thresholds, waits and ambiguities](pulse-identification.json)

## Can these arrivals serve as a ruler?

Choose a central face and three neighbors that share no seam with each other. There are 46 such sets of four faces on this component. Predict the first signals for each pair and reverse the sender and receiver on fresh preparations. At the nearest and furthest examples the replay checks all 24 directed histories against signed seam readings. With an ideal reader, the six delays are 1, 1, 1 from the center and 2, 2, 2 between neighbors. In a Euclidean fit to the first five, two leaves must occupy the antipode of the first leaf, so their predicted mutual distance is zero. Their held delay is two. The smallest possible maximum error over all six fitted distances is $(2-\sqrt3)/(1+\sqrt3)$ updates, about 0.0981. With an absolute threshold of one magnetic unit, 28 tripods lack at least one arrival by step eight. The other 18 still fail the Euclidean fit. [Six baselines, reversed signals and resolution controls](wave-ranging.json) · [Ranging derivation](wave_ranging.py)

OW-29 receives **Partial** internal credit for a recoverable electric pulse of zero divergence and its magnetic response after the material source parks. The receiver count measures independent information about finite field histories. Establishing two transverse polarizations at a common physical momentum and a common limiting speed requires a separate identification of directions, distances and clocks on these signal events. The direct regular tangent chart supplies one propagating channel at each nonzero signed momentum. [Tangent-channel proof](TangentMode.lean) · [Maxwell implication and its hypotheses](../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

From the OPH repository root, reproduce the four records with

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_29
for study in camera_pulse wave_observability wave_ranging pulse_identification; do
  python -B -O -W error -m "$row.$study" --verify
done
~~~
