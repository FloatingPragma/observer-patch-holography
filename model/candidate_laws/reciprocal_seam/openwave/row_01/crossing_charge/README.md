# What charge can a neighbouring station resolve during a quiet contact?

At Level 202, station 1597149967 read the weak component of its newly formed pair with station 1597149965. On the upper outcome the other endpoint carried the charged component. On the lower outcome it carried the neutral component. Station 1597149962 then shared a native quiet contact with that endpoint while its own stock was vacant. The addresses are offsets from the base in the receipt. The formation and later service are archived events. The following meters are added to new simulated copies. [Source history](../../row_02/staged-motion.json) · [Design, prior knowledge and controls](DESIGN.md)

The peer applied one calibrated port turn on one arm of a two-path reference. Each pointer returned a sign. Combining the signed readings for twelve turns and their inverses in the calibrated weak unit gave −0.51351 for the charged herald and −0.00033 for the neutral herald at the staged write. After undisturbed return it gave −0.00450 and +0.00629. Parking the stock at its original address for quiet writes gave +0.02608 and +0.01716. The six simulated estimates have simultaneous 99% halfwidth 0.04804. Each setting used 4,096 fresh draws and kept both pointer signs and both blank-return flags. [All pointer counts](results.json) · [Exact contraction and replay](probe.py)

## Reading the square

Two signed commands on the same pointer arm, both while the peer's stock is staged, give a second moment in the square of the same charge unit. The meter was also run against a calibrated sharp half response. Every turn command has its own simulated readout. The first and second moments use separate copies.

| Staged preparation | Mean charge | Mean square | Predicted mean, square |
| --- | ---: | ---: | --- |
| Charged herald | −0.4940 | 0.5043 | −½, ½ |
| Neutral herald | 0.0107 | −0.0052 | 0, 0 |
| Sharp negative half reference | −0.5090 | 0.2483 | −½, ¼ |

The simultaneous 99% halfwidths over these six estimates are 0.04804 and 0.03923 respectively. The small negative estimator for the neutral square is compatible with its exact zero. The calibrated reference has the same predicted mean as the charged crossing. The distinct squares separate those two response models. [Signed-word counts](squared-charge.json) · [Second-moment experiment](second_moment.py)

On the staged quiet write the source has equal weight at the two participating logical ports. For a unitary peer turn $U$ that fixes vacuum, contraction against the blank input columns gives $K=(I+U)/2$ on the original two weak levels. The executable checks all 49 blank columns, both source levels and both operand orders on each of the two laws. For $u=\langle s|U|s\rangle$, the pointer's Y signal is $\operatorname{Im}(u)/2$. The unconditional failure rate of blank recovery is $(1-\operatorname{Re}(u))/4$ for this controlled probe. Since $|u|^2\le1$, certain recovery forces zero Y signal. There were 3,320 failed blank returns among 196,608 pointer trials on the charged staged arm. The neutral staged arm had 3,277 failures. After completed quiet return and in the parked control all blank returns succeeded. [Lean bound and charge-square comparison](CrossingCharge.lean)

**Row 1 remains open.** This is a direct test of a unit response at one temporary crossing against a fixed half response. The topological interpretation needs an enclosing measurement on the released excitation with an invariant response under changes of the enclosing path. An outcome showing the same response on an empty enclosure would defeat that identification. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#L101) · [Enclosure controls](../README.md)

From the research repository root:

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.probe --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.second_moment --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_01/crossing_charge/CrossingCharge.lean)
```
