# Charged-family recoil with the electron mass withheld

Two simulated observers used charged-daughter records to distinguish three anonymous roles. They set the energy unit with the middle role at level 12, then weighed both other roles on the supplied guide. On the fixed level-13 addresses, the light-role recoil gave **0.50472 and 0.50467 MeV/$c^2$**. When the two address samples were independently reoriented under all 60 proper rotations, the same instrument gave **0.51078 and 0.51086 MeV/$c^2$**. The experiment uses one muon standard for all three preparations. Each observer independently compares its own counts with that standard. [Frozen measurement protocol](PROTOCOL.md) · [Source, daughter, spin, charge and recoil records](results.json)

| Sphere input, finest mesh | Light role A / B, MeV/$c^2$ | Middle A / B | Upper A / B |
| --- | ---: | ---: | ---: |
| Level 12, fixed chart | 0.50796 / 0.50805 | 105.65838, anchor | 1776.10254 / 1776.09844 |
| Level 13, fixed chart | 0.50472 / 0.50467 | 105.72187 / 105.72156 | 1776.03815 / 1776.03143 |
| Independent uniform proper charts | 0.51078 / 0.51086 | 105.60776 / 105.60750 | 1776.14835 / 1776.14440 |

For the fixed level-13 light role the 99% simultaneous counting intervals are [0.50412, 0.50532] and [0.50407, 0.50527] MeV/$c^2$ (rounded outward). Both exclude the experimental electron value 0.51099895069. The independent-chart intervals cover it. Both level-13 upper lines and the independent-chart upper lines miss the experimental tau, 1776.93 ± 0.09 MeV/$c^2$. The middle input is 105.6583755 ± 0.0000023 MeV/$c^2$ and its relative uncertainty carries into every physical prediction. The [holdout comparison](../atlas.json) is produced after the source and meter receipts. The apparatus inherits a historically studied balanced lepton reader. Reversing its calibration provides an independent energy input to this run. Historical selection, spatial sampling and source assumptions remain relevant to the physical interpretation. [PDG measured lepton masses](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) · [Earlier three-arm study](../../charged_leptons/mass/README.md)

## How a measured address changes the resting line

Two independent singleton draws interrogate one tip and the two endpoints of an adjacent icosahedral seam. Their exclusive-or probabilities are 0.22232359 and 0.22245410 in the fixed charts of the level-12 and level-13 archives. The proper rotation group sends each address to every vertex five times. Rotating the two readouts independently makes their probabilities $1/12$ and $2/12$, hence the exclusive-or probability is exactly $2/9$. This is an observer choice of spatial sampling. The instrument uses the fraction as an angle in radians, books the native three-arm selector with independent SWAP comparisons, and measures its Fourier addresses. The sector and charge-spin inputs are fixed before physical units enter.

One path applies the real Mamenas–Visser seam turn $W$ and two paths hold. The same beam splitter is used for all three tags. If $p_j$ is the observed selector probability, sending tag $j$ through the circuit and returning it to $j$ gives the occupied circular amplitude
$$z_j=1+p_j(e^{-ig}-1),\qquad |z_j|^2=1-4p_j(1-p_j)\sin^2(g/2).$$
The complementary outcomes account for all of the missing probability. The axial material host returns with amplitude one. The phase of the active service relative to its idle reference is part of this extended instrument. Both observers read that phase on an axial pilot. A planted 0.1 radian change preserves every ordinary direct-channel probability but changes the inferred upper/middle gap ratio from about 16.82 to 16.88. In the direct-service control every tag receives $W$ and the three resting frequencies coincide. [Native selector and common service](detectors.py) · [Finite identity](MatchedPort.lean)

A **single equality flag** preserves coherence between different charged tags during evolution. Its reversible reference forgets which tag was used after a successful return. The launch tag and final daughter tag are observed. Persistently writing down the intermediate tag produces a different measurable intervention. With coupling amplitude $\lambda=0.04$, the probability of ever reaching a different tag after $T$ units on mesh $N$ is bounded by $4\lambda^2 T/N$ for that intervention. Each resolved-tag interval has transition amplitude at most $2\lambda/N$ by the norm bound on the tag-changing generator, and a union bound covers all $NT$ opportunities. This gives at most 3.84% at the longest coarse exposure, below the 12% role threshold.

## How observers identify the three roles

The charged spinor and its conjugate have supplied opposite electric link phases. Independent clockwise and anticlockwise loops compare them to unit charge and a neutral control. The spatial half-turn commutator has the minus sign of the supplied spinor, and the scalar control returns with a plus sign. These check the added charge and spin instruments on the same preparations.

A common off-diagonal interaction connects every pair of charged addresses with identical amplitude. A cold finite reservoir provides 256 positive-frequency neutral-pair modes. At each tick the actual matched return amplitude multiplies the charged tag both before and after a pair is emitted. The code retains final charged address, emission-energy bin and every refused history. Both observers found one role with zero resolved daughter links, one with one, and one with two. Every accepted edge exceeds 39% across meshes and preparations, and every reverse edge stays below 4.4%. A lowest-role source does emit a resolved pair ending on another tag in roughly 4.3–4.6% of trials. Thus the graph establishes a finite-threshold ordering. The cold pair reservoir and the supplied spinor do not establish a physical weak decay, an electron lifetime or generation identities in the free-running sphere.

The other copies go to a momentum splitter and a host-referenced interferometer. Two held spatial windings, the independently timed speed-one test pulse and two clock durations determine the recoil and resting energies. A source-specific mass is only converted after the daughter graph has been measured. Accepted appointments are timed by periodically replaying each observer's independently recorded Interval Echo word. The 99% counting bands are conditional on the observed booking and chart. [Kinematic mass identity and source scope](../../rest_mass/README.md)

Reproduce from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service
~~~

