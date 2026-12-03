# Can one rest energy explain three measured recoil settings?

On the Level 202 circuit mounted at footprint 4293383343, a relativistic fit to the first two translation modes predicts too much kinetic energy in the third mode. The discrepancy persists when both the rest energy and the conversion from translation phase to momentum are fitted freely. This tests the commissioned coherent exchange circuit and its one-stock preparation. The circuit uses the footprint’s wiring. Weighing the original, freely recoiling repair excitation is a separate open premise. [Measured counts and intervals](results.json) · [Original exchange construction](https://github.com/muellerberndt/large-defect-collider/blob/0c9ce43a87c16bf4dabc0dceb2ba740bc99a2d0e/science/MATERIAL_EXCHANGE.md)

## Three readings on the same prepared branch

A subsequent collider experiment follows the lower stock from this named Level 202 birth through release, an arrival read at the third observer and a controlled transfer to a vacant twelve-port cell. Its uniform mode weighs exactly 16 above empty with two active contacts per port, and 40 with all five active. Both are sharp energies of the specified full seam generator. On the cycle the received stock’s measured kinetic increment rises from 1.001 in mode 3 to 1.867 in mode 5, while its oriented current falls from 1.000 to 0.499. A relativistic particle's speed is nondecreasing with kinetic energy for every nonnegative invariant rest energy. Identifying this current with mechanical speed fails on those two modes for every common calibration. The custody route closes the association with the received stock. The quantities 16 and 40 depend on the active chamber contacts. [Vacancy preparation and complete energy readings](../../../../../../../../large-defect-collider/science/BIRTH_EXCHANGE.md#weigh-the-received-stock-against-a-vacant-cell) · [Momentum-independent implication](../../../../../../../../large-defect-collider/science/birth_vacancy_recoil.lean)

We used one closed, 18-port, six-observer circuit. On fresh replicas of the same one-negative-weak-stock branch, a translation comparator independently identifies the mode number. A separate clock measures its energy increment above the zero-translation reference using two exposure durations. We used modes 2 and 4 to fit the kinematics and reserved mode 6 for comparison. We re-executed these three archived settings and the corresponding three known-mass references. All six observer records matched their archived SHA-256 receipts. The reference is a separately specified Dirac spinor with assigned rest energy 1.3 and speed 0.8 in instrument units. [Replay and hash checks](replay.mjs) · [Mode 6 exchange instrument](https://ldc.floatingpragma.ai/campaign-momentum.html?trial=l202-4293383343-momentum-18-exchange-6)

| Instrument | Predicted mode 6 from modes 2 and 4 | Mode 6 measured with its own clock |
| --- | ---: | ---: |
| One-charge homogeneous exchange | 1.547744–1.686107 | 1.492621–1.507499 |
| Assigned 1.3 reference | 0.758714–0.924805 | 0.814437–0.829278 |

All values use inverse exchange exposures. The exchange intervals are separated by at least 0.040245. The reference intervals overlap, and its assigned mass and speed reproduce all three clock intervals. Each of the three exchange modes individually passed the previously registered necessary test using its translation, kinetic energy and current. Combining three readings tests whether a *single* mass and momentum calibration can reproduce them. The six tested cases were retrospectively drawn from a public register. A Hoeffding union bound budgets the two translation and four clock quadratures across all 1,584 registered cases, giving at least 99% simultaneous coverage under the specified Bernoulli sampling model. The published simulated records themselves are reproducible by seed.

## Exact finite implication

Let the rest energy be \(R\ge0\), the measured mode number \(j\), and \(s>0\) the unknown squared momentum-energy scale per mode. If these are positive-shell spatial momenta and kinetic-energy differences, then \(K_j^2+2 R K_j=j^2s\). For a measured interval \([l,h]\), the allowable \((R,s)\) satisfy the two linear inequalities \(l^2+2Rl\le j^2s\le h^2+2Rh\). Intersect the first two pairs of inequalities with the nonnegative quadrant. A nonzero difference of their slopes bounds the polygon. Both sublevel and superlevel sets of the third predicted energy are half-planes on this quadrant, so its extrema occur at polygon vertices. We evaluate feasibility with rational arithmetic and outward-round the square roots. This uses a common proportionality of physical momentum to signed measured translation phase on all three releases. An alternative operational momentum reader would require its own comparison. [Observer inversion](audit.py) · [Mass-shell theorem](../../../../../../../Lean/Geometry/MassShellKinematics.lean)

The homogeneous single-stock exchange has certified dispersion \(K(k)=1-\cos k\). For \(a=K(k)\), the harmonics give \(K(2k)=4a-2a^2\) and \(K(3k)=9a-12a^2+4a^3\). Matching the first two energies to a common shell forces \(R=3-4a+a^2\). The residual in the third squared-shell equation is exactly \(8 a^3(2-a)^2(3-2a)\), positive for \(0<a<3/2\). Here the first mode is \(k=2\pi/9\). Thus the exact obstruction survives even with perfect clocks. It applies to the specified cosine dispersion and linear momentum identification. A 511 keV anchor or a change of units cannot close that particular mechanism. [Finite algebra](RingMassShell.lean)

## What does the bond repair-work predict for this pair?

Footprint 4293383343 contains three strict formations. In service order their bond payouts were 1, 2 and 1 half-gaps on the bond meter. Their separate site-meter assays paid one site gap apiece. The tagged formation was the first, between stations 1431127786 and 1431127797. It paid **one site gap and half a bond gap**. Receiver 1431127787 journaled its delivery. These are reconstructed formation payouts on the registered work-meter preparations. The catalogue groups all three seams in one footprint and gives a total of three site gaps and two whole bond gaps. The meters have separate gap references. [Per-seam values and recipient record](work-and-exchange.json) · [Work-meter definitions](../DATA_DICTIONARY.md)

We re-prepared the named pair on its actual facing material ports 0 and 3. All other ports started weak-upper. The sharp position detector at preparation counted exactly 8,201 at the first mouth and 8,183 at the second for each of the three arms below, using the same sampling seed for those initial histograms. Both instruments used the same 19-station, radius-three geometry and homogeneous exchange. To weigh the whole pair, observers counted exchange-projector clicks after four exposures. On separate replicas, a phase reference registered opposed pulses of nominal ±0.4 radians. A current pointer registered the immediate difference in transfer into the partner. A later, independent position survey counted arrivals in the **partner cell**, after a quarter exposure. This partner differs from the third station that received the original journal entry. [Exchange engine](../../../../../../../../large-defect-collider/docs/LSS/compact-exchange.js) · [Kick and arrival readers](../../../../../../../../large-defect-collider/docs/LSS/birth-recoil.js)

| Prepared pair | Local singlet clicks / 16,384 | Whole pair in exchange gaps | Current change on opposed pulses | Later partner clicks for −0.4 / +0.4 (131,072 per pulse) |
| --- | ---: | ---: | ---: | ---: |
| Strict-birth singlet | 16,384 | 3.49695 [3.45440, 3.53950] | −0.39040 [−0.40129, −0.37950] | 71,349 / 59,140 |
| One mouth recorded | 8,276 | 2.98553 [2.94298, 3.02809] | −0.00276 [−0.01366, 0.00814] | 65,487 / 65,751 |
| Symmetric control | 0 | 2.49725 [2.45470, 2.53981] | +0.38953 [+0.37863, +0.40042] | 59,789 / 72,076 |

There is a measurable predictor. Let \(p\) be the facing pair's singlet-projector click probability before the pulse. Ten internal contacts contribute one quarter exchange gap apiece on these preparations. The shared open contact contributes \(p\), so \(E_{\rm pair}=2.5+p\). The finite exchange identity gives \(\Delta J=(1-2p)\sin(0.4)\) for the opposed pulses at the configured phases. The three observed local click fractions predict intervals that overlap both the independently sampled whole-pair energies and the current readings in every arm. The dimensionless nominal phase used in the prediction is separately checked by each pulse's reference quadratures. The pulse phase divided by current change is −2.03782 [−2.17772, −1.90552] for the singlet and +2.06595 [1.93283, 2.20673] for the symmetric control. The marked current interval contains zero, leaving its ratio unresolved. [Finite differential identities](../../../../../../../../large-defect-collider/science/birth_exchange.lean) · [Predictions from click counts](work-and-exchange.json)

On the 46-station radius-five cut, the open whole-pair energies were 3.51025 [3.46770, 3.55281], 2.99591 [2.95336, 3.03846] and 2.48877 [2.44622, 2.53132] respectively. Holding just the shared contact during evolution yielded 2.50500 [2.46245, 2.54756], 2.50800 [2.46544, 2.55055] and 2.51184 [2.46929, 2.55439]. This locates the preparation-dependent energy contribution at the very contact tagged in the birth record. The three source singlet fractions have simultaneous 99% Hoeffding intervals. Each energy or kick acquisition has its own registered 99% coverage for its specified registers. The cross-instrument comparisons here are descriptive comparisons of those intervals.

The original bond work was reconstructed on the archived strict formation. The endpoint recording and symmetric control change the pair preparation, and the archive gives no fresh bond-work payout on those modified preparations. The comparison establishes which local observer reading accounts for the commissioned pair's exchange energy and transfer response. Connecting those readings to the rest energy of one freely moving, tagged endpoint still requires a momentum reader and an energy reference on that same excitation. [Archived and commissioned acquisitions](work_and_exchange.mjs) · [Singlet replay](https://ldc.floatingpragma.ai/campaign-birth-recoil.html?trial=l202-4293383343-birth-kick-singlet-open-0.4-0.25)

## Reproduce

With sibling checkouts of reverse-engineering-reality and large-defect-collider, run from this directory. The optional `--collider PATH` argument to the Python audit selects another collider checkout. The work-and-exchange verifier uses the sibling checkout and Node with the built-in SQLite module.

```sh
python3 audit.py --verify
node work_and_exchange.mjs --verify
```

From the reverse-engineering-reality Lean directory, run

```sh
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/recoil_identifiability/RingMassShell.lean
```
