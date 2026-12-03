# Can an exterior observer weigh a compact source?

Bernhard's enclosure observers read the same quiet boundary when a compact weak charge is prepared at either of two stations. Opening a local probe changes what they can learn. On all six registered graphs an exterior number meter distinguishes the two preparation addresses at exchange exposure 12. It also distinguishes preparations at the **same address, charge and exchange energy**. In a separate experiment, 38 source observers change their measured internal energy while near and far observers compare clock rates. Homogeneous exchange gives zero source-dependent rate change on those clocks. [Enclosure records](source.md) · [Exterior phase probe](enclosure.md) · [Clock measurements](clocks.md)

## What the boundary observer can record

Here equal charge means equal total weak down-tag number in the exchange preparation. Reciprocal Seam also records signed electric current at a material write. Relating that current to the exterior count would require reading both instruments on the same preparation. [Native electric comparison](../../row_01/closed_cut/NATIVE_READOUT.md)

The outer endpoint of the first registered cut launches one extra weak tag. At readout the observer counts zero, one or two down tags among its twelve material ports. All three possibilities enter the measurement. Denote the local number projectors by $P_k$, the launch by $V$ and the exchange evolution by $U$. On the two-dimensional space of center preparations the detector effects are $E_k=V^\dagger U^\dagger P_k UV$. A preparation $\rho$ gives outcome $k$ with probability $\mathrm{Tr}(\rho E_k)$. The positions used to set up the experiment are port addresses. A terminal count measures local occupation and gives no intervening path or velocity. [Instrument and preparation](scattering.py)

Four preparations determine the two diagonal elements and the real and imaginary parts of the off-diagonal element of $E_0$. Its extreme eigenvalues bound the zero-count probability for every mixture and coherent superposition of the two compact modes. A matched reference puts the same compact energy at the ring-three station. Both sources have frequency three on their own and mean energy six with the probe at launch. Each fixture supplies independent simulated counts on $2^{20}$ copies per setting. Simultaneous 99% intervals under the declared sampling model propagate individual frequency errors through the two-dimensional reconstruction. [Full-graph counts and intervals](scattering-full.json)

| Registered contacts opened | Exposure 12 | Exposure 24 |
|---|---|---|
| All 1,437 seams on each 552-port graph | The center raises the zero-count probability for every compact center preparation on all six graphs. The smallest certified increase is 0.0069338. | None of the six comparisons resolves a common sign for the entire center family. On four graphs the calculated family range spans the ring-three reading. |
| Three connected cells, with the remaining gateways held | Every compact center preparation raises the zero-count probability. | Every compact center preparation lowers it. Parking the center connection removes the source contrast. |

On all six full graphs, two center preparations with the same energy differ in zero-count probability by at least 0.0076616 at exposure 12. The complete exchange calculation retains all 152,076 two-tag port words. Independently, a local phase pointer with a held stock distinguishes the source preparations at exposure six. Disabling the interaction between tags removes that phase signal. These records establish sensitivity to a local exchange contact and to the chosen preparation. Assigning a gravitational mass to this contrast would require a calibrated relation that accounts for both effects. [Full graph evolution](scattering_full.py) · [Three-cell controls](scattering.json) · [Independent phase reader and precision](enclosure.md)

## Which experiment supports a gravity claim?

OpenWave row 26 asks for attractive inverse-square behavior between masses through the gravitoelectromagnetic weak-field limit. OPH can test the attraction by what observers weigh, time and range. A source observer measures the energy or work difference between two preparations. Calling that difference a mass requires an independently calibrated mass measurement or a derived conversion on the same preparation. A ranging observer can timestamp the emission and return of signals reflected by a freely responding probe. In a calibrated weak-field radar chart, half the round-trip clock interval times the measured signal speed gives a radar range, dated at the midpoint. Repeated readings at several initial separations, with matched initial motion and a source switch, test whether the fitted inward acceleration scales as the inverse square of the measured range. An uncertainty interval admitting both zero response and the predicted attraction leaves that comparison unresolved. Crediting the specified field mechanism and the strength $G$ also requires deriving their connection to these records. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion) · [Existing optical records and their timing ambiguity](../collider_ranging/README.md)

On this apparatus the two clock observers can compare their detector phases directly at matched appointments. All 38 source stations resolve a relative hand change under either imposed signed coupling. Zero stations resolve one under homogeneous exchange. These counts establish what the clocks can discriminate. A freely responding probe with dated range readings would supply the missing motion observable. [Clock-to-clock comparison and angular bounds](clocks.md#what-can-the-two-observers-compare-directly)

The clocks ask a different question. An interior observer switches between two measured energy levels at fixed weak charge. Two other stations read their own internal frequencies on matched preparations. The clock analysis tests a rate shift proportional to source energy divided by enrolled hop count. Two opposite imposed couplings give resolved rate shifts of the intended sign. The measured exchange rates admit zero gain at all 38 source addresses. Hop count has no proper-distance calibration here. A gravitational interpretation requires a measured source coupling and its relation to ranged motion or proper clock comparisons. OW-26 remains open. [Clock protocols and finite bounds](clocks.md) · [Independent work and geometry on an ordinary repair](../WEIGHED_SOURCE.md)

Bernhard's tagged-formation experiments compare a tagged formation's fringe against independently read local clocks and check the rail work. Those clocks and that preparation have their own calibration. The source-switch acquisition uses calibrated interior compact-mode clocks on separate copies. [Collider run log](https://github.com/muellerberndt/large-defect-collider/blob/07cbee9e6e0e5c94cdf2b09d776673e2adf0bf70/science/COLLIDER_RUN_LOG.md) · [OPH simulation data](https://floatingpragma.ai/experiments/lss202-data.html) · [Collider instruments](https://ldc.floatingpragma.ai/)

Run the complete stored measurement checks from the OPH root.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe
for meter in source scattering scattering_full enclosure; do
  python -B -O -W error -m "$pkg.$meter" --verify
done
python -B -O -W error -m "$pkg.clocks" --reacquire --verify
python -B -O -W error -m "$pkg.paired_clocks" --verify
~~~
