# Can the receivers count one quantum without assuming which packet arrived?

**Yes, conditionally on a collective detector and a calibrated radiation vacuum.** After the source reports its dark outcome, the simulated receivers bound the probability of exactly one quantum in the monitored field below by **91.12%**. They can also bound the probability of one quantum in the particular predicted packet with all other monitored modes empty below by **83.74%**. The intervals cover simulated counting noise at 99% simultaneous confidence.

The [single-loop receiver](DIRECTION.md) needed a packet restriction for its 88.84% result. Without it that detector only guaranteed 0.276%. Here a receiver can admit arbitrary incident modes and still test the packet prediction. This is a different, much more demanding instrument. The [original unselected circuit](QUANTUM.md) does not inherit the count. A quantized scalar wave remains compatible with it.

[Instrument and simulated counts](matched.py) · [Receipt with settings](matched.json) · [Independent calculation](verify_matched.py)

## Which observers compare what?

On the Level 202 radius 7,904 replica, observer 1557806150 recombines the two directions around face 67. The receivers compare their success port and the common vacuum test with the sender's sign afterwards. Success means both the selected receiver port and zero remaining quanta. The sign selects the ensemble. No sender direction enters the receiver settings on a trial.

Keep the [balanced meter on face 75](DIRECTION.md), starting at observer 1557806168. Remove the six source stations and three balancing references from receiver access. In the component reachable from the meter, 100 of the 103 active loops have their entire rims accessible. On each alternative route, bring the first colour and the vacancy to adjacent slots by booked swaps, carry the colour round the rim, restore the order and undo the staging. The code checks both signs of every route. All material labels return and only one electric third around the chosen rim changes. Repeating doubles that shift. The longest single trip including staging takes 214 swaps.

Each participant counts free comparisons from release. The matched test uses appointment 49 on the declared schedule. This is distinct from the source's rank 49. The choice followed an exploratory scan of appointments 13 through 92 using the predicted packet. The accessible one-quantum span captures 35.25% of its squared norm at 13 and 98.69% at 49. The experiment checks the predicted electric means on all 443 responding seams at 49 against a separate Collider replay. Neither appointment is a physical flight time.

The 400 alternative routes use **one supplied coherent controller**. It erases the route label and corrects parked phases. All terminal bookings precede another free step. The apparatus requires phase coherence across the array, a common comparison schedule and a joint vacuum test including the source region. Separate listeners reporting local probabilities could not implement this protocol. Locality or the time cost of the controller has not been established. The archive supplies the source and geometry. All counts below are simulations.

## Reading and controls

Each setting uses a binomial draw for 1,073,741,824 simulated trials. The selected setting uses that many trials *after* selection. No physical detector counts were collected.

| Input | Coincidences |
|---|---:|
| Two directions recombined, dark sign | 639,409 |
| Exactly one in the predicted packet | 688,910 |
| Direction marked | 235,899 |
| Coherent pulse with matched mean energy in each mode | 251,255 |
| Same dark preparation read at 13 with settings for 49 | 10,471 |
| Vacuum | 0 |
| Three in the predicted packet | 0 |

The joint probability on selected trials is 0.0005931248 to 0.0005978739, rounded outwards. The efficiency is low. The count inference uses a calibrated probability, not the fraction of trials that click as an estimate of occupation. Two-sided Clopper–Pearson intervals allocate 0.01/14 per tail over seven settings.

## How one and two windings separate one and three quanta

Use the same declared step 1/3, action 18, vacuum and parked phase convention as the source. Let uᵢ be the displacement of one signed third on rim i. Let f be the predicted unit packet at 49. Fit coefficients c by orthogonally projecting f onto the receiver span, g = Σ cᵢuᵢ. Write a = ‖g‖² = 0.9869657358. This fit designs the detector. The inference below imposes no restriction to f on its input.

Write sᵢ = ‖uᵢ‖². For each rim take the difference of the two opposite displacements divided by two. Multiply that difference at one winding by (4/3) exp(sᵢ/2) and at two windings by −exp(2sᵢ)/6. Combine with weights conjugate(cᵢ) and divide by L = 38.96409115, the sum of absolute branch weights before normalization. A controller prepares and postselects amplitudes of magnitude the square root of each normalized weight magnitude, putting the phase on one side. This realizes the weighted sum as a success amplitude.

Against the vacuum, the displacement expansion kills all even occupations. Before division by L the vector representing the success amplitude on odd occupation n is

    vₙ = (4/3 − 2ⁿ/6) Σᵢ cᵢ uᵢ^⊗n / √(n!).

Thus v₁ = g and v₃ = 0 for every input. One winding alone, normalized to the same linear coefficient, has squared three-quantum norm 0.00090332. With both windings the entire remaining tail has squared norm b = 0.000003981014. The replay sums the hyperbolic sine series with the loop Gram matrix and checks the expansion through order 21. A second calculation uses the full 400 by 400 coherent overlap matrix and the face step without modal eigenvectors.

For an arbitrary mixed input purify it and project onto the target subspace and its complement. Triangle and Cauchy–Schwarz give, for target weight p and joint probability P,

    L √P ≤ √(A p) + √(B (1−p)).

For exactly one anywhere use A = a, B = b. For one in f alone use A = |⟨f,g⟩|² = a² and B = a + b − a². Both bounds use the same lower endpoint of P. Inverting on the increasing branch gives

    p ≥ max(0, √(A x) − √(B (A+B−x)))² / (A+B)²,   x = L² P_lower.

These conclusions concern the radiation modes covered by the vacuum test. Unobserved sectors need their own comparison. For the first conclusion, p ≤ 0.90 would give P ≤ 0.000585864. An additive false-event probability below 0.00000726 preserves the 90% inference with the other calibrations exact. No such systematic error guarantee has been measured.

The [polarization control](../../../../openwave/row_29/OPPOSITE.md) addresses a separate question. The matched packet includes the signed phases of a spatial pattern. It supplies no independently measured three-dimensional momentum or second polarization. The photon score stays 3/5 and OW-29 stays Partial.

## Reproduce

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. With the [camera environment](QUANTUM.md#joint-simulation-and-verification), run `python3 -B matched.py` and compare with the receipt, then run `python3 -B verify_matched.py`. Floating-point settings can differ in their last digits. The verifier shares the route preparation and recomputes the count using face coordinates.
