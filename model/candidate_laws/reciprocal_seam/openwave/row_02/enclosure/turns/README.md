# Can port turns separate the two material prices?

**Only with an additional charge reference whose phase is fixed independently.** Two proposed prices give lower return probabilities 0.800341 and 0.821269 when the drive’s contribution is set to zero. Counting its compensating charge with the same price removes the difference. Supplying that charge from a neighbouring observer gives the same cancellation with both currents measured.

[Records](readings.json) · [Replay](measure.py) · [Independent checks](test_turns.py) · [Price assumptions](../pair/RADIAL.md) · [Star](../star/README.md)

## Where the charge goes

Use X = 1553752816, Y = 1553752819 and Z = 1553752817. The [archive](../star/readings.json) gives the lower L at X and three neighbouring colours in the sharp cohort. The idle X–Y exchange reads +4 at X, −4 at Y, then zero at both on return. A separate held-code booking uses signed chart 30 and trial 38. Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

On fresh copies prepare that sharp L and three colours on the isolated tree. Each outward field at X reads −1. Keep the stock on its charge basis input. The sharp charge and held-code trials in the archive are separate. Exchange X with Y, apply corrected trial 38 at Y and return the stock. Wait n matched records under [c3, c4 and c6](../../../../SPEC.md#declared-construction), repeat with corrected trial 13 or 3, then count L at X. A final swap with a colour gives +4 for L and +1 for the neutral upper U. Both outputs have load one. The bookings and swaps use the [registered matrices and current rule](../../../../coupled/ELECTRIC_READERS.md). Repeating a booking coherently, the wait and the final detector are supplied.

Between bookings L leaves E(X,Y) at −1. U brings it to +2. Y again holds a colour in either case. On the U branch Y’s outward sum is −2 while its stock reads +1. The missing charge is −3 thirds. A drive with no charge account leaves this branch outside the balanced preparation. There is no face radiation on this tree.

## Read the phase sign

Take the proposed material contribution N/12 + aq for load N and charge q in thirds. Let D be the drive’s extra energy on the switched branch. Its phase lag per record relative to L is

    φ = (1/12 + 3a + D) / 3.

The c4 field term is (2²−1²)/36 with no extra sector phase. Trial 38 uses positive turns at ports 1 then 3. The second choices use ports 6 and 1. For their corrected matrices A and B, let p = B_LL A_LL and r = B_LU A_UL. Both histories ending in L restore the same seam. With coherent apparatus reset the probability is |p + r exp(−inφ)|². A surviving record of the intermediate charge gives |p|² + |r|² = 0.779199 instead. The ideal visibility 2|pr|/(|p|²+|r|²) is 0.245241 for both settings. An inverse pulse alone would lose the sign.

| Drive accounting | a | φ | Trial 13 at one wait | Trial 3 at one wait |
|---|---|---:|---:|---:|
| D set to zero | 1/36 | 1/18 | 0.800341 | 0.618785 |
| D set to zero | −1/12 | −1/18 | 0.821269 | 0.631289 |
| D = −3a | either | 1/36 | 0.805608 | 0.621732 |
| Charged partner at Z | either | 1/9 | 0.789763 | 0.613267 |

The two rates recover cosine and sine of nφ with the recorded matrix, modulo full turns. Trial 13 alone separates the first two ideal predictions for errors below 0.010 per probability. The responses are calculated. No counts were sampled. A phase on the drive that grows with the wait can reproduce either sign.

## Close the account on an enrolled link

Add Y–Z. Prepare Z as U in place of its archived colour, with E(Y,Z) = 0. During each visit use the same logical matrices on (U at Y, L at Z) and (L at Y, U at Z). Switching to U transfers three thirds into Y and leaves +3 on Y–Z. Every local outward sum agrees with the corresponding stock. The field difference rises to 1/12 + 9/36 = 1/3. The two weak prices always sum to the same value.

The paired operation is an additional instrument. Use the [c1 echo](../../coherent_reference/split/README.md) with a prepared coherent collar, the indicated link translations and both coin amplitudes. Between its inverse and forward operations, three antipodal pairs at Y give −1 on a double and −i on either weak single. The gate on the two orders is G = −P − i(I−P), where P projects onto their normalized difference. Since Gσ_zG† = σ_y, three adjustable phases on a copied and erased charge flag implement each desired matrix as R_z(a) G R_z(b) G† R_z(d) up to common phase. The receipt lists the supplied angles. Hold ordinary service and propagation during these operations. Assume matched durations and no extra path record.

These comparisons can resolve a relative price with an independently calibrated drive. No such calibration is in the receipt. A common addition per load also cancels throughout, so the readings give no single rest price.

From RER with the [mounted archive](../../../../RUNS.md#local-data-and-collider) and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.turns
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turns"
~~~
