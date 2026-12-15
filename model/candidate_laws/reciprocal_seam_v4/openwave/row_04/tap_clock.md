# Can one receiver identify a compact pair from a crossing?

**Observer 1474 can distinguish the compact pair from two separated marks using one local yes or no question per copy.** The resulting phase locates the pair's stationary frequency within the specified family. A second frequency comparison rules out a common shift of the receiving time. The probe and the pair interact on a fixed guide.

[All rates](tap_clock.json) · [Replay](tap_clock.py) · [Checks](test_tap_clock.py) · [Independent stationary comparison](../rest_reference/passage.md#independent-stationary-clock-and-precision) · [Charged pair with a beat](../row_13/locked_pair.md)

## 2a · One terminal question

Use the [200 places from 4174 to 175](../rest_reference/passage.md#the-observers-and-their-clocks), Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the contacts. These are simulated follow-ups with fixed exterior, zero electric readings, neutral upper marks and vacancies. Keep the prepared guide, phases and inverse priority conversion at launch. At position 46 supply one probe in a coherent combination of two packets u and v, width .034. Use the [same ordered launches](../rest_reference/passage.py) in each arm. Add the stopped target at 100 or the split singles at 84 and 116. Normalize each joint column before combining. Compare with a separate empty-target trial. The two columns on any one trial carry the same number of marks.

At its own continuing write **418** from release, waits included, 1474 at position 154 asks only whether it holds an upper. The calculation uses 81 native sweeps of five writes and the terminal conversion of the earlier experiment. Here the conversion can be omitted physically. Trace just the final question backwards through that conversion, keeping every gate touching a live place and marking both ends live. The lists of retained gates at each place agree exactly with those of **13 ordinary additional writes**, 31 contacts in total, six at 1474. Gates with disjoint ends commute. Equal ordered lists at each end therefore give the same effect on every input. Writes 13 through 16 give the same local effect even though they are distinct records. No remote operation at readout or question about which mark arrived is needed.

On separate copies use \(z=1,-1,i,-i\), with squared input norm \(N_z=\|u+zv\|^2\) supplied at preparation. Include every miss. For hit rate \(p_z\), terminal upper projector P and evolution U,
\[
 C=\tfrac14\sum_z\bar z N_z p_z=\langle Uu|P|Uv\rangle,\qquad
 \chi=\arg(C/C_{\rm empty}).
\]
A positive gain common to the four readings cancels in the angle. Retain a common phase convention across target and blank. An incoherent equal mixture uses constant weights 2 and gives zero cross term. Reusing the coherent weights on a common rate p would leave \(p\langle u|v\rangle\). The tests also replay the four coherent launches directly in the one-target sector.

| Preparation | Hit rate at +1 | Hit rate at −1 | Phase χ in radians | Central-mode prediction |
|---|---:|---:|---:|---:|
| No target | .021788 | .132028 | 0 | 0 |
| One stopped mark | .061763 | .092118 | .641344 | .643501 |
| Compact pair | .099883 | .053057 | 1.177101 | 1.176005 |
| Two separated marks | .107555 | .046327 | 1.283616 | 1.287002 |

## Which frequency does that identify?

Take the probe parameters \(d=1/2,1\) measured from the stopped value. The central modes have the same group speed \(1/(d+1/(2d))\) in two-link cells per sweep. Their finite envelopes differ. The [collision phase](../rest_reference/passage.md) predicts \(\chi_n=\arg[S_n(1)/S_n(1/2)]\) for a stationary compact string of n marks. Direct multiplication gives
\[
 \tan(\chi_n/2)=\frac{2n(n^2+1)}{n^4+n^2+10}.
\]
At n=1,2 this is 1/3, 2/3. At all integers \(n\ge3\) it is at most 3/5 since \((n-3)(3n^3-n^2-10)\ge0\). The split prediction is twice the single angle. Thus the pair centre has more than .095 radians clearance to all these other centres. Agreement within .04 radians identifies n=2 **if** the combined model and reading errors for the alternatives stay within .04. The numerical transfer check covers the three indicated targets at this aperture. No uniform finite-packet error for arbitrary larger strings is assumed.

The selected mode predicts \(4\arctan(1/2)=1.85459044\) radians per sweep. The separate 4925–4922 coincidence gives this stationary line. This is a retrospective identification within a discrete family. The [finite packet](../rest_reference/packet_clock.md) instead gives 1.853113. The common phase per conserved mark remains free, so these data cannot fix a creation energy or a mass in kilograms.

## Is the phase just a delay?

Repeat with \(d=1/\sqrt{14},\sqrt{7/2}\) at write **588**. The branch \(\omega(d)=2\arctan[1/(2d^2)]\) gives **twice** the earlier frequency difference. On this branch one frequency-independent delay of the two central waves would give \(\chi_2-2\chi_1=0\) modulo a full turn, with subscripts here denoting settings. Other unwrappings can change a fractional-sweep prediction. The compact target gives **.658943**. The second reading alone is 3.013146 against 3.074802 for the central modes.

Test the actual packets separately. At every **integer** shift from −100 to +100 continuing writes, propagate the unimpeded probes to those native stops with no final conversion. Even with independent positive gains the best common shift misses at least one angle by **.357387** radians. A deliberately shifted blank passes, with equal answers on its adjacent waits. This excludes a rigid delay on those stops. It leaves dispersion, a change of trajectory and other interactions open. A material phase alone cannot certify a change in proper light time.

With exact normalizations, absolute error e in every rate gives \(|\delta C|\le2e\) and angular error at most \(\arcsin(2e/|C|)\). At \(e=10^{-4}\) the error of the double difference is below .026 radians. Even setting two alone misses by at least .042709 radians on this scan, against combined error below .0414. The full scan includes very dim blanks and uses \(e=10^{-6}\) for error below .026 on each residual. These are precision requirements on repeated preparations.

## Does the ordering explain it?

The second setting retains .999999 and .849195 of the two product probabilities when restricting the probe to the left of the pair. For a matched blank store that same ordered target in a supplied inert register **before** inverse priority conversion. Run only the probe through the conversion and free visits. For target leftmost place j, multiply each input by the indicator \(x<j\) and by the square root of the target probability of j. Normalize each column once over all x and j. Add hit cross terms and intensities over j without conditioning. The phases against this blank are 1.177103 and 3.095155. The best common integer shift still misses by at least .357395. This controls the ordering. The joint conversion and flight together remain the interacting arm.

Even discarding both phase angles, use the same four answers to form
\[
D=\tfrac14\sum_z N_zp_z,\qquad V=2|C|/D.
\]
The pair gives \(V=.952407,.880017\). A common gain across z and an arbitrary rotation of C preserving D at each setting leave V unchanged. With \(V\le1\) and \(|\delta D|\le2e\), the error is at most \(6e/(D-2e)\) for \(D>2e\). Subtract both error bounds at each setting and shift, then take the larger discrepancy across settings and the minimum across shifts.

| Blank | Minimum worst visibility difference | e | Remaining margin |
|---|---:|---:|---:|
| Empty | .018945 | .0001 | .004646 |
| Ordered, target stored | .001915 | .000001 | .001697 |

The second row requires finer resolution with this bound. Use errors on the displayed rate scale, adjusted for gain. An additive background, setting-dependent loss across z or a normalization error needs a separate bound. The tests independently propagate the guide basis and sum the truncated inputs at the receiver.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_04.tap_clock` from the repository root.
