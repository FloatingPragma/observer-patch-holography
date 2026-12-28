# An area prediction at the door between two regions

**2a · Two local records. 2b · A shared boundary.** The five-home and eighteen-home source regions have one working contact in common, between observers 15 and 30. On three bounded Level 202 openings, changing the parity of the four source choices changes the information shared by the regional counts. Every statistic of the original dated tickets across that contact has the same distribution throughout this variation. An extra bit on a paid report allows observer 30 to detect the change on opening 1500. [Two regions and the measured joint source](../README.md) · [Interface records and controls](records.json)

## Where the area change would have to appear

Suppose these two regions admit a common spatial reconstruction with disjoint interiors on the same cut. Their common face \(F\) has zero proper three-volume, the boundaries meet there with equal proper area on both sides, and edges have zero area. Then \(V_U=V_A+V_B\) for the union and \(A_U=A_A+A_B-2A_F\). Matching each region's proper volume in each realization already matches the union volume. The correspondence between the door and that whole physical face requires an independent spatial measurement.

Let \(h_j,a_j,v_j\) denote entropy, area and volume derivatives along the parity preparation. Take the two regional count entropies and the pooled count entropy for the union. Thus \(I'=h_A+h_B-h_U\) for their mutual information. Assume fixed-volume entropy balance applies to **each** physical region on this path, with one independently calibrated positive \(\eta\). With \(v_A=v_B=0\), subtracting the three balances \(h_j+\eta a_j=0\) gives

\[
2\eta a_F=-I' .
\]

At \(t=1/2\), the measured \(I'=\ln(3)/2\) requires the common face to **lose normalized area at rate \(\ln(3)/4\)** per unit change in exposure \(t\). At a separately qualified negative reference the sign reverses. Applying the balance to these adjacent shapes requires an equilibrium result for them, including their union. The small-ball gravity theorem alone leaves that assumption open. The joint regional algebra could also keep more information than the pooled counts. [Existing fixed-volume theorem and physical input](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)

A version can use changing volumes. If calibrated first laws give \(h_j+\eta a_j=p_jv_j\), then
\(I'+2\eta a_F=(p_A-p_U)v_A+(p_B-p_U)v_B\).
The \(p_j\) are measured responses to a volume variation. Equal multipliers cancel the volume terms; independently held proper volumes also cancel them. With absolute errors \(e_A,e_B,e_U\) in the three first laws the resulting identity holds within their sum, under exact geometric gluing. Consequently a zero interface-area response at \(t=1/2\) requires at least \(\ln(3)/2\) combined allowance if the volume terms cancel. Unknown volume terms can also account for the discrepancy. [Finite identities and error bound](InterfaceBalance.lean)

## What reaches observer 30?

At each opening, include the issue and receipt on their own clocks, both local entry numbers, the directed ticket identity and its entire payload. Every class of this transcript has equal numbers of even and odd source settings. The weights \([1+t(-1)^{X+Y}]/16\) therefore preserve the probability of **every** transcript, including across independent repetitions.

| Opening | Distinct direct transcripts | Distinct pairs of complete endpoint books | Largest absolute mean slope from the paired books, for readings in [0,1] |
|---|---:|---:|---:|
| 1499 | 3 | 6 | 0 |
| 1500 | 1 | 5 | 1/16 |
| 1501 | 1 | 2 | 0 |

At 1499 the observers count six transfers on setting 0 and two on setting 6. At 1501 no transfer crosses during these clearings. The bound for the endpoint books comes from adding the positive class-probability slopes. At 1500 a single-exposure area inferred solely from the two endpoint books would need a normalized range of at least \(4\ln 3\) to meet the required slope. No finite range suffices for a function of the original direct transcript there.

For a sensitivity control on 1500, observer 15 reads whether its first two local clearing entries are both receipts. Only setting 12 gives yes. On entries 3702 and 3703 it hears from 28 and then 4. With the reporter enabled, 30 receives the answer on ticket (15,2,618) at its entry 3610, credit 1804. Observer 15 issued it on credit 1851. The mean of 30’s yes indicator has slope +1/16. Reversing the bit convention gives −1/16; disabling it gives zero. The reporter reserves two label bits before settlement. On all 48 reruns erasing just those bits recovers every original word with its other three label bits, every payment and local entry. [Native local books](report-books.json.gz)

The exclusion covers area estimators whose only input is the registered interface record. The ability to forward a bit establishes a communication channel. Testing physical area requires an independently calibrated transverse reading on the face, selection of the physical entropy for all three regions, and proper-volume matching or a measured correction for volume work.

Run the marked acquisitions with NumPy and a C11 compiler and replay the archived tickets with the standard library.

```sh
python3 -I -B report.py
python3 -I -S -B read_interface.py
```
