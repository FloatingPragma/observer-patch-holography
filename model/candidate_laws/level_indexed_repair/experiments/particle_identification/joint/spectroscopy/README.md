# Two measured line phases predict a later spatial population

On the mounted bounded Level 202 chamber, Ada and Bea each received two optical phase measurements and an aperture calibration. Those readings predicted how much of a prepared two-mode wave each observer would later report inside radius 16. The aperture probability moved from 0.847 to 0.430 and back, while a dephased preparation with the same mode populations stayed at 0.638. [Registered comparison](PLAN.md) · [Original books](books.json.gz)

| Preparation and hold in chamber appointments | Forecast for unchanged and reversed phase | Paid aperture reports | Forecast uncertainty per probability |
|---|---|---|---|
| Original, 27 | 0.42987302, 0.84643790 | 0.42987251, 0.84643841 | ±0.0000074 |
| Original, 54 | 0.84566830, 0.43064262 | 0.84566975, 0.43064117 | ±0.0000138 |
| Extra quarter turn, 9 | 0.81700734, 0.45930454 | 0.81700706, 0.45930386 | ±0.0000037 |

Two peaks of the earlier dipole spectrum suggested holds near half a beat and a full beat. Each peak admits unresolved s and d contributions. Here two dedicated balanced analyzers select the third and fourth s modes, each against the same lowest p reference. Both optical quadratures are read at nine appointments. A separate spatial aperture measures the population in the first 256 of 4,095 radial bins. The upper preparation weights come from projecting the original dipole excitation onto this selected pair. [Earlier spectral bands](../../../../openwave/MEASUREMENTS.md) · [Dipole calibration](../../../energy_closure/optical_sum/README.md)

For the two optical readings $z_3,z_4$, set $w=z_4\overline{z_3}$. The shared lower-state phase cancels. At zero hold measure the aperture for the unchanged and reversed fourth mode. Their mean $A$ and half-difference $C$ fix the spatial forecast for the real preparation. In the follow-up, measure two more aperture settings, with fourth-mode phases $-\pi/2$ and $+\pi/2$. Their half-difference $J$ supplies the other quadrature. The forecast after $9m$ appointments is

$$
P_\pm=A\pm\operatorname{Re}[(C+iJ)w^m].
$$

In the quarter-turn control the first two zero-hold readings agree at 0.63815594. The other two, 0.84669495 and 0.42961597, predict the sign and size of the later separation. The dephased reading stays at 0.63815594 in every arm. With a normalized two-mode preparation $\rho$, a fixed aperture effect $0\le E\le I$ and a selective sign reversal, the observed difference has magnitude $|4\operatorname{Re}(\rho_{34}E_{43})|$. Since $\|E-I/2\|\le1/2$, the original contrast gives $|\rho_{34}|>0.20853$, including rounding. Coherent classical waves can also give the reported probabilities. [Follow-up books](quarter.json.gz)

Each observer decodes the numbers independently from its own paid book. The 13 original reports use 247,414 transfers. The four optical words and initial sign contrast were available by Ada’s credit 14,317 and Bea’s 29,514. Their last original reports came at 27,253 and 55,218. The follow-up used 164,614 transfers and ended at 18,013 and 36,858 on a fresh bank. The two receivers share the numerical instrument and carrier encoding. The rational scorer propagates half a code at gain $2^{20}$ plus a $5\times10^{-8}$ numerical allowance per input and allows the same reporting tolerance on a held word. [Independent reader](read.py) · [Acquisition](native.py)

The chamber supplies the binding operator, eigenmode selection, relative phase plates, appointment duration and probability readout. The comparison establishes spatial coherence tied to **differences** of both measured line phases on that preparation. No counted quantum leaves an independently tracked charged emitter here. A free emitter and absorber with the same internal transition would allow a recoil-corrected frequency test against separately measured transition work. [Reciprocal line prediction](RECIPROCAL.md)

Run the reader and the optional numerical reacquisitions from this directory.

```sh
python3 -IBS read.py
python3 -IBS reciprocal.py
python3 -IB native.py
python3 -IB native.py --quarter
```
