# What the pair's capture work fixes

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

On six booked 18-port rings, two separated sharp-distance preparations have exactly two units of relative exchange energy, two down stocks and zero adjacent occupation. With a blank weight, the full receiver binds the distance-two preparation and pays one gap in **147,456 of 147,456** joint surveys. The distance-three preparation pays in **zero of 147,456**. A charged weight releases the bound preparation and spends one gap in **147,456 of 147,456**. Each total pools three free exposures per fixture and holds the addressed kick idle. The distinction between the two separated inputs survives matching their energy, charge and adjacency. [Collider work protocol](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/docs/LSS/capture-lab.js) · [Counted preparations](capture.json)

## What the two observers read

The homogeneous pair Hamiltonian is the sum of local antisymmetric seam projectors. For total translation phase π on the 18-ring, write B for the normalized alternating adjacent word and D for the alternating distance-two word. Their exchange energies are 1 and 2. Every other allowed alternating separation has energy 2. In the archived unit-gap filter the only energy-lowering matrix element of the oriented current connects D to B with modulus one. The driven receiver couples the two states (D, blank) and (B, charged). A separate stock projector and a weight meter give four joint outcomes. Other replica banks survey the incoming B and D fractions, each seam's initial and final energy, the outgoing weight, and a secondary paid-weight receipt. [Exact current projection](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/capture_filter.py) · [Source and authenticated counter layout](capture_replay.mjs)

Let b and d be the incoming B and D probabilities after any commanded kick. Let u be the squared transfer amplitude, equal to 1 on the full receiver, ½ on the quarter-turn and zero for the parked, symmetric or detuned controls. Order the outcomes as (low outside B, low B, high outside B, high B). An initially blank weight gives probabilities

\[
(1-b-ud,\quad b,\quad 0,\quad ud).
\]

With an initially charged weight the probabilities are

\[
(ub,\quad 0,\quad 1-b,\quad (1-u)b).
\]

Across 3,240 settings the full receiver recorded 377,592 paid and 398,721 spent weights on the joint bank. The quarter-turn recorded 188,955 paid and 199,326 spent. Each initial weight and receiver setting accounts for 2,654,208 joint exposures. Across all **26,542,080** exposures the joint meter registered zero forbidden outcomes. The three inactive controls registered zero changed weights on all three weight readers.

The incoming projector frequencies predict the four joint frequencies to within 0.01844. The separate outgoing B and D counters check both sides of the transfer. With a blank weight the D population falls by $ud$ and B gains the same amount. With a charged weight B loses $ub$ and D gains it. The largest absolute discrepancy across both outgoing projector readings is 0.02039. Both weight readers and the seam-energy balance also pass the simultaneous comparison. The union bound covers ten Bernoulli proportions and the summed seam and weight energy difference at each setting. Its 99% coverage assumes independent draws within each counted mean and independent banks in the energy balance. The collider uses a deterministic pseudorandom stream per setting. [Counts and residuals](capture.json) · [Reconstruction](capture.py)

## An alternative giving the entire 18-ring record

Let T translate *both* down stocks by one port around the ring. In the two-stock sector add the Hermitian term

\[
H_\lambda-H=\lambda\bigl[I-(T^{18}+T^{-18})/2\bigr].
\]

It describes a collective translation over 18 ports where these destinations differ. On an 18-ring the added operator is identically zero. This preserves all 3,240 registered work experiments, including local kicks, packet collisions, inverse releases, blocked transfers and independent energy reads. On any even ring the shift vanishes at total translation phase π. At other momenta q the two-stock energies acquire \(\lambda(1-\cos(18q))\). On an unwrapped momentum branch this changes its second derivative at π by \(324\lambda\). The comparison changes the range of the free interaction. The nearest-neighbor exchange law selects its own dispersion. A one-gap binding receipt alone admits both generators.

There is a separate energy-zero freedom. Adding \(\mu\hat N\) to the Hamiltonian shifts every state in this two-stock experiment by the same \(2\mu\). The forward and inverse work differences, probabilities and fixed-number interference stay invariant. Two independently prepared single constituents receive the same combined offset. An absolute mass relative to a different charge or stock-number sector requires a reference connecting those sectors.

## Measuring the finite-momentum difference

Use the 24-port survey on the same six fixtures. Write \(a_q\) for a normalized adjacent pair carrying phase q under translation. Supply the coherent superposition \((a_\pi+a_{\pi/2})/\sqrt2\), evolve for one exchange exposure and read three outcomes. Bright and dark project onto the sum and difference of the two initial words. The outside outcome retains all other returns. This coherent preparation and analyzer are added instruments in OPH. The collaborator's WASM supplies both complex mode overlaps separately. An independent calculation on all 276 two-stock configurations gives the same amplitudes.

Let \(z=\langle a_\pi|e^{-iH}|a_\pi\rangle=e^{-i}\) and \(w=\langle a_{\pi/2}|e^{-iH}|a_{\pi/2}\rangle\). The bright and dark probabilities are \(|z+w|^2/4\) and \(|z-w|^2/4\). The native \(a_{\pi/2}\) has mean energy 1 and variance ½. From \(\cos x\ge 1-x^2/2\) it follows that \(\operatorname{Re}(\bar z w)\ge 3/4\). Taking \(\lambda=\pi/2\) in the alternative adds π to the finite-momentum energy and leaves the π sector unchanged. The bright and dark probabilities exchange. Removing the input coherence gives equal bright and dark probabilities under either generator.

| Prepared return | Bright | Dark | Outside |
|---|---:|---:|---:|
| Coherent, nearest neighbor | 0.799831 | 0.012535 | 0.187633 |
| Coherent, modified collective translation | 0.012535 | 0.799831 | 0.187633 |
| Dephased input, either generator | 0.406183 | 0.406183 | 0.187633 |

On Level 202 fixture 4293383343, 4,096 seeded replicas gave (3,316, 58, 722) native readings and (49, 3,291, 756) under the alternative. The other fixtures use the same homogeneous port Hamiltonian and separate seeded replicas. The additional read compares relative phases within the same stock-number sector. [All six comparisons](capture.json) · [Ordered native ports, input hashes and counts](capture-observations.json)

## Replay

The Python verifier reads the deposit and checks every consecutive internal port against OPH's cell seams and each external crossing against its archived reciprocal slots. The optional Node command regenerates all counters and both finite-momentum amplitudes from the pinned collider checkout. It reconstructs the physical mouths from the address chart, checks the six booked external gateways at each circuit length and authenticates each full 18-ring reading against its individual SHA-256 entry before extracting counts.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia
python -B -O -W error -m "$p.capture" --verify
python -B -m unittest "$p.test_pair_capture"
python -B -m "$p.capture" --trial l202-4293383343-capture-d2-pi-4-hold-current-full-0
node model/candidate_laws/reciprocal_seam/openwave/row_02/pair_inertia/capture_replay.mjs /path/to/large-defect-collider
```
