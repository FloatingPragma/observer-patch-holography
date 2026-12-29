# Four higher-frequency absorptions or five red ones?

Ada and Bea detect a positive optical response in a red band and in the next higher hydrogen band of their mounted chamber. If each counted absorption transfers one quantum with energy proportional to its independently identified incident frequency, **four absorptions in the higher band deliver more energy than five in the red band**. This holds even if all four lie at the lowest allowed higher-band frequency and all five lie at the highest allowed red frequency. Counting identical work units gives the opposite ordering. Both comparisons can use the same receiving station and can be read without putting seconds on its clock. [Signed optical books and band certificates](../../../../../../../openwave/chamber/line_weights/README.md)

### 2a · The optical prediction and its resolution

In cycles per common sample, the red centre is $r=853/16384$. The higher centre is $b=27r/20$. Both windows have half-width $w=24/65536$. If the captured energy is $Kf$ with one positive calibration $K$, the worst allowed difference between $p$ higher-band and $q$ red deposits is $K[p(b-w)-q(r+w)]$. It applies to individual frequencies anywhere in the two windows. No assumed line shape, common intensity or absolute action unit enters.

| Absorptions compared | Smallest predicted energy ratio, higher-band batch over red batch | Ordering on an equal-work counter |
|---|---:|---|
| 3 higher against 4 red | 68733/68720, about 1.00019 | 3 < 4 |
| 4 higher against 5 red | 22911/21475, about 1.0669 | 4 < 5 |

The first comparison uses the fewest events with the higher-frequency batch smaller in count but larger in energy. The second tolerates more calibration error. Even if the two batch gains independently vary by any fraction strictly below 3.235% about a common gain, the second ordering survives. The first tolerates only about 0.00946%. The bound assumes correctly counted, fully absorbed one-quantum events, common frequency units, additive energy and controlled offsets, backgrounds and losses. A common gain cancels exactly. The measured positive optical weights are dipole-response weights. Assigning an individual event to a band needs an independent tag before reading its energy. [Exact window calculation](colours.py)

### 2a, 2b · What station 3432 actually measures

On copies of the ordinary seed-1480 gate at 1582’s credit 803, keep the original travelling work parked. The two tested inlets of 3432 are 3249 and 3251; both already face that receiver. A separate funded calibration sends 0, 2, 3, 4 or 5 deposits from each inlet. Each donor is funded for whole three-door turns, so each turn places one unit at 3432 and one at each of its other two neighbours. Hold every other station while challenging the receiver. A further standard places the same amount directly at 3432. Before calibration the receiver has one resident, issue count 1382 and credit 1379. [Gate, source and intact natural route](../../../../../propagation/ordinary_front/single_issue/unprepared/concurrent_clock/README.md)

With a full readout the number of new jobs that 3432 can pay is exactly the delivered count on both arms and on the local standard. Looking only at the first two successful jobs makes three, four and five deposits indistinguishable. Continuing the offers distinguishes the batches. The fourth affordable payment goes to 3249 and the fifth to 3621; the next offer is refused. These data calibrate receipt counting and native task work. The count-only result gives no photon-energy verdict for a native release, because the two input arms have no independently measured optical colours. The next joint observation is the sign of the four-against-five *energy* difference on independently frequency-tagged captures, with the inlets exchanged. A positive result there would establish frequency-sensitive energy transfer on that preparation. The radiation’s transverse electromagnetic identity would still require its own measurement. [Work records](books.json.gz) · [Work reader](native_read.py) · [Native acquisition](acquire.py)

Run `python3 -IB colours.py` with NumPy for the two optical bands and the exact bounds. Run `python3 -IBS native_read.py` for the independent check of the work books and `python3 -IB acquire.py` in the reference-law environment to reacquire them.
