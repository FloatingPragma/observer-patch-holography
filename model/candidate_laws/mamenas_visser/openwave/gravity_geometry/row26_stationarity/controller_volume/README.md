# The source work and its clock volume need separate calibrations

On the same conditioned twelve-tag source, two independently counted renewal clocks give opposite changes of enclosed volume. Both clocks reproduce the same ordinary seam lengths within the reference calibration. Work meters triggered by the same matched positive sign give opposite work changes when one pays for a retained word and the other pays for a refused word. The source, veto, store and range records isolate the controller term a physical pressure measurement needs. [Design](DESIGN.md) · [Joint count banks](records.json)

## The original decisions and the work meter

Reproduce the six ordinary veto decisions on the original fair starts. Keep all 63 nonempty veto masks, including simultaneous vetoes. Starts with no veto keep the selected seam, its native SWAP sign and the admission bit. This gives 120 intervention bins. Two independent simulated stations count the full bank on $2^{36}$ fair starts at each strength. The computed frequencies reproduce the original retained word distribution and agree with a separate 65,536-start commissioning record of vetoes, admitted words and intervention signs. A fair replacement sign changes admission but leaves the emitted word distribution unchanged. [Original source and veto counts](../../row19_overlap/equilibrium_charge/README.md) · [Acquisition](measure.py)

For each flagged event use a supplied resonant three-register exchange. The supply loses one independently clocked rung and the pointer gains one. The reset returns the rung to the supply or deposits it in a separate dump. Each trial restores the pointer to zero. The program verifies conservation and reversibility over all states of the supply, pointer and dump. In one test, record these rungs for every ordinary veto and on every later negative sign and final refusal. In two held controls, write a rung only on the matched positive sign, paying for admission in one menu and refusal in the other. All menus share the same original-start tape. The source program specifies flags and random decisions. Its records contain neither calibrated supply readings nor the work of refreshing the retained decision memory.

For $b=0$, the ordinary reference gives a positive sign with probability $(7+\rho)/12$ on each matched seam, where $\rho=2/71$. The probabilities of keeping positive and negative signs are $1/2+a(5-\rho)$ and $1/2+a(-7-\rho)$. Their weighted mean is exactly $1/2$. The other seam class also admits one half. Thus the contrasting strains have the same original-start emission probability, about 0.226783, and use the same conversion from all-start controller work to work per emitted word.

Let $c_{y,j}$ be fixed calibrated net controller work on matched sign $y$ and disposition $j$, averaged over those six seams. Vetoes and crossing-seam events have the same distribution in the two arms. Between $+a$ and $-a$ the controller work per emitted word changes by
$$
 2a\,\frac{(7+\rho)(5-\rho)}{12}
 \left[(c_{+,mathrm{kept}}-c_{+,mathrm{refused}})
       -(c_{-,mathrm{kept}}-c_{-,mathrm{refused}})\right].
$$
A charge per recorded negative and a common refusal charge therefore give exactly zero contribution. This identity applies to costs fixed on the recorded flags across the strains. A dependency on unrecorded operations or on the programmed strain itself requires a direct work reading. With the measured store interval at $a=\pm1/32$, a signed cost contrast exceeding 0.00050 chart energy units in magnitude would resolve the sign of the combined work difference. [Finite identity and work-error implication](ControllerVolume.lean) · [Independent store-work calibration](../conditioned_stress/TRANSPORT.md)

## Two volumes on the same emitted stocks

Run fresh renewal comparisons on the source's six matched and 24 crossing seams. The source's recorded active codes 1, 3 and 5 define one clock. In the other, stop on codes 0, 2 and 4. The two instruments use the same native comparison probabilities and independently counted half-rate ticks. An independent ordinary-source bank assigns a positive conversion for each of the two seam classes of the changed instrument, letting it match both ordinary lengths. Infer the volume on each arm from the same convex shell reconstruction. Each bank keeps all eight sign counts and both equal/unequal tag strata. [Convex shell and conditional clock calibration](../ordinary_equilibrium/README.md)

At $a=\pm1/32$ the bounds across both stations give:

| Measured quantity on the two arms | Original stop rule | Changed stop rule |
| --- | ---: | ---: |
| Volume difference $V(+a)-V(-a)$, cubed ticks | [0.0061452, 0.0067708] | [−0.0055589, −0.0031029] |
| Negative work secant, dump on matched-plus admission | [−1.8685, −1.6639] | [2.0263, 3.7012] |
| Negative work secant, dump on matched-plus refusal | [1.6639, 1.8686] | [−3.7012, −2.0264] |
| Negative work secant, all vetoes, negatives and refusals | [−0.0255, 0.0264] | [−0.0522, 0.0504] |

The slopes use chart energy per cubed tick. The recovery control includes zero on both clocks. The half-size strain resolves the same opposite signs of the volume difference and of the selected dump controls. Count intervals include the independent clock and pointer calibrations. The bounds use a simultaneous Hoeffding family for the controller events and each calibrated pointer quadrature, the inherited stopped-clock Bernstein bounds with active probability above one quarter, and interval arithmetic through the convex volume and the slope. The independent store bounds and the finite ensemble denominator enter the work interval.

The level-13 formation logs provide sector, comparison and detector records on their own preparation. Their gateway bytes identify reciprocal ports. Transferring those records to the conditioned source would require its veto, work and ruler readouts on the same trials. [Formation record format](../../../../../../../model/experiments/mamenas_visser_formation/README.md)

The full work on the original source requires measuring the signed difference of kept and refused controller costs with its own physical registers. The volume sign reversal shows that a choice of which sign words stop a clock, even after an ordinary-unit match, cannot establish a shared proper volume. A pressure inference needs a separate strain ruler on the same material and identification of its measured secant with the mechanical work derivative. The finite entropy and area result for the enrolled conditional source continues to apply on its stated clock chart. The Einstein implication needs proper-ball stress and geometry on that same construction. [Gravity Theorems 2.1–3.1](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L151)

From the repository root, replay the independent counts and check the finite implications.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.controller_volume.measure
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/controller_volume/ControllerVolume.lean)
~~~
