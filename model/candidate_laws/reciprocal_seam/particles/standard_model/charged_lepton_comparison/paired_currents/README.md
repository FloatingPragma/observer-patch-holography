# What does a second weak detector learn after neutral delivery?

The selected packet changes its enclosed charge from \(-e\) to zero at one receiver. An independent detector at another station converts it back to \(-e\) and reads the same cyclic label. A single negative distributed among three sites can give the same measured success probability and the same return label as a weak doublet made from six stocks. A source record of **which probe contact** carried the charge distinguishes these alternatives, at the cost of disturbing the cyclic response. [Exact comparison](readings.json) · [Probe calculation](measure.py) · [Collider replay](contacts.mjs)

## The comparison

The [32-owner aperture](../composite_doublets/README.md) supplies the sites and 38 enrolled links. At the source, the weak receivers are 1557806848, 1557806147 and 1557804672. At the destination they are 1557806857, 1557806858 and 1557806856. Order matters at both ends. The source probe 1557806145 starts upper. Probe 1557806151 starts lower. Put six compensating colours outside the packets. Prepare separately either one lower among two vacancies, or one upper among two lowers with three colours in a singlet. No determinant is present, so ordinary primary contacts leave each input intact. The archived readings choose the support. Coherent superposition, the probes, a tree field, and the following deliveries are supplied on fresh copies with free face evolution held.

Exchange each possible source tip with the first probe on a separate arm of an equal superposition. Compare the paths at the original bright port and ask whether the probe has changed to lower. Restore every intermediate stock, including the electric writes. Send the neutral pattern by 86 booked full exchanges. At the destination apply the corresponding three-arm measurement on the second probe and retain its upper response at the bright port. Withholding delivery leaves the destination probe without an upper response. The replay checks 6,698 elementary exchanges, all six orders of the colours and the 147 input columns across primary, exchange and withheld service.

The selected source map in the single placement basis is \(I/3\). For the three occupied weak positions the index marks the upper before conversion and the lower after it. Those positions must differ. The map is therefore \((J-I)/3\), with \(J\) the all-ones matrix. The receiver map is the transpose. Comparing the cyclic permutation to idle in two quadratures distinguishes its three eigenvalues. In particular the two complex modes have opposite phase even though the conversion amplitude is the same.

| Preparation | Any source port with lower probe | Lower and bright | Both probe changes and both bright |
|---|---:|---:|---:|
| Single on any cyclic mode | 1/3 | 1/9 | 1/81 |
| Six stocks, either handed mode | 2/3 | 1/9 | 1/81 |
| Six stocks, symmetric mode | 2/3 | 4/9 | 16/81 |

All fractions use all starts. In the handed six-stock example, copying the arm makes the source bright-change probability 2/9. Among those clicks the original label, symmetric label and opposite label have probabilities 1/6, 1/6 and 2/3. Interchanging two destination tips instead reverses the handedness with certainty on accepted coherent deliveries. Labelling these preparations as three neutrino families would require production and detection tied to three independently identified charged species. No measured rate in this experiment fixes rest energy or a direction of spatial spin.

## Replay

From the RER root with the Collider checkout beside it, use the electric release whose r7904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.paired_currents.measure '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904' ../large-defect-collider --verify
~~~
