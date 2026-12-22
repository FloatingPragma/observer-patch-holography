# Charge and invariant mass of the emitted packet as a whole

OpenWave lists OW-09 as 🚧 on the pinned Interval Echo law. **The Mamenas–Visser same-emission result is locally Partial and on HOLD for filing.** At recapture, the receiver gains the packet's energy and the electric flux comparison resolves its charge change within ±0.0042 elementary charges. If the recorded branch preserves sharp total charge and the two partners carry all of it, the equal enrolled charges at the donor and daughter force the whole packet to have charge zero. Independent calorimetry and a charged recoil standard give an upper mass bound of **105.220 MeV/c²** at L13. A single packet almost as massive as the parent satisfies every present observation. [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L111) · [Design and chronology](DESIGN.md) · [Source hashes, computed laws and simulated counts](results.json)

## A charge measurement gated by an actual decay and recapture

The parent leaves its emitted mode in a common reservoir. A fresh, lowest-level probe absorbs that specific mode on 4.099% of original starts at 192 local clock units. A coherent switch places the **same calibrated electric-flux loop** before or after absorption. After both paths reach the middle charged level, the observer reads their X or Y interference. Reversing the flux measures the signed phase. The two owners decode the signed comparison only on trials where the donor fell and the receiving tag rose. The vacuum-replacement control preserves the donor readings and eliminates that coincidence. [Same-reservoir energy and vacuum controls](../recapture/README.md) · [Original unit charge and conjugate loops](../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/README.md)

| L13 charge transfer, in units of the calibrated charged loop | Lab A, simultaneous 99% | Lab B, simultaneous 99% |
| --- | ---: | ---: |
| Original two charged levels | [−0.00391, +0.00416] | [−0.00407, +0.00399] |
| Positive unit control | [+0.99587, +1.00394] | [+0.99613, +1.00420] |
| Negative unit control | [−1.00401, −0.99594] | [−1.00341, −0.99535] |
| Replace the reservoir with vacuum after the donor read | Zero captures | Zero captures |

For the original L13 forward X bank, A drew 2,749,927 positive signs and zero negative signs on captures among 67,108,864 starts. B drew 2,752,621 and zero. The forward and reverse Y banks determine the signed part of the result. All four L12 and L13 original counting intervals lie within ±0.0042. The actual two-path amplitudes give the exact transfer `q_middle − q_low = 0` for the original common charge attachment. The unit controls compute ±1. Previously acquired charged-tag loops, using separate counts, bound the same original difference within ±0.000029. The reader uses the principal phase branch on the enrolled range. These are seeded draws from finite channel probabilities. The control changes the charged attachment, which is supplied alongside the passive decay vertex. [Full tag, sign and refusal banks](results.json) · [Explicit matrix order check](test_packet.py)

## When transfer charge equals packet charge

Let \(K\) be the accepted, nonzero emission branch and \(Q\) the total additive charge of both partners. The sharp-charge implication requires \(QK=KQ\) on the enrolled input. The initial parent and vacuum have sharp charges. Projecting the output onto the sharp daughter label then fixes the **whole packet's** charge to the parent charge minus the daughter charge, even if its reservoir charge operator mixes other modes. The two-body inference requires both partners to exhaust the current. The OPH fixed-observable theorem gives conservation of the mean under the complete channel. A sharp zero input can produce equally frequent \(+1\) and \(-1\) readings with mean zero, so a mean comparison alone leaves the branch charge undecided. The separate OPH port gauge theorem gives a continuity equation under its charge and seam-reading premises. [Sharp accepted-branch implication](PacketCharge.lean) · [Finite mean-charge equivalence](../../../../../../Lean/Dynamics/ProtectedCharge.lean) · [Gauge and port-current conditions](../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

The order experiment winds flux around the absorber. It leaves a possible coincident electric current in the stationary support unmeasured. The finite alternatives test this directly. Each emits exactly one packet with the measured positive energy. Its charge can be 0 or +1. The latter deposits −1 in an energy-degenerate support. Each can have zero rest mass and momentum +E, or rest mass E and zero momentum. A freely chosen initial support momentum +E/2 changes to −E/2 on the moving completion, preserving its energy and conserving total momentum. All four conserve total charge, momentum and energy. Their source, refusal, empty-probe, charged-loop and recapture operations agree on the observed sector. A direct calibrated packet flux would give a Y mean of 0 versus √3/2. Omitting the compensating current from the +1 completion produces a one-step charge commutator of 0.00003884. This proves which additional current reading discriminates the completions. The alternative support is an explicit counterexample to inference from the available records; no such support was detected. [One-packet operators and conservation tests](__main__.py) · [Finite word and effect intertwiners](../product_intertwiner/RecordTransfer.lean)

## An independent mass cap

For a positive-energy packet with causal four-momentum in the charged guide's chart, `M²c⁴ = E² − p²c²` implies `0 ≤ Mc² ≤ E`. The energy is the conserved calorimeter interval of the same decay. The unit comes from the earlier L12 middle-role **moving** mass measurement, anchored once at 105.6583755 MeV/c². The two laboratories determine that scale from independent recoil counts. [Mass implication](PacketCharge.lean) · [Recoil calibration and roles](../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/README.md) · [Emitted energy intervals](../recapture/results.json)

| Donor | Upper bound at the central anchor, either lab | E divided by measured lowest / middle / highest charged mass energies, both labs |
| --- | ---: | --- |
| L12 | 105.153 MeV/c² | 206.72–207.25 / 0.99517–0.99522 / 0.059201–0.059205 |
| L13 | 105.220 MeV/c² | 208.21–208.74 / 0.99520–0.99525 / 0.059241–0.059245 |

The bounds propagate the source-energy upper endpoint and the independent recoil-anchor lower endpoint. The reported standard uncertainty of the dimensional input contributes up to 0.00000230 MeV/c² to the quoted upper endpoint separately. The result inherits the recorded clock and recoil enclosures and the same-chart, positive-energy hypothesis. The exact mass can range from zero to the emitted energy on these records. In particular even a direct measurement of zero packet charge would still admit the heavy neutral completion. A measured same-product recoil or a theorem forcing a lower bound on its momentum would sharpen the mass conclusion.

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_09.packet_charge --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09/packet_charge
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/packet_charge/PacketCharge.lean)
```
