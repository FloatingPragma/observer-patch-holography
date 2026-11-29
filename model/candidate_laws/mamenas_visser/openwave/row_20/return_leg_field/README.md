# The directed return clock predicts the original emitter’s field

**On the cell and all three intact federations, the expected time from a receiver back to the original emitter predicts the voltage differences without fitting an amplitude or a zero.** The source is port 0, the marker uses the original retained comparison register, and the field observations are the original Ramsey and sharp-sector counts. All 14 distinct near/far voltage differences satisfy both laboratories’ measurements. The deductions use the directed return-leg means already archived before this analysis. [Frozen retrospective design](DESIGN.md) · [Return times and every field interval](results.json) · [Original detector counts](../comparison_green/results.json)

| Cells | Near shells | Predicted near drops to third shell | Far shells | Predicted far drops to third shell |
| ---: | --- | --- | --- | --- |
| 1 | 1, 2, 3 | 0.06666667, 0.01666667 | 1, 2, 3 | 0.06666667, 0.01666667 |
| 20 | 1, 2, 3 | 0.39243046, 0.26698020 | 3, 5, 6 | 0.20755852, 0.06318579 |
| 80 | 1, 2, 3 | 0.40992516, 0.28068251 | 8, 12, 16 | 0.27366329, 0.10649885 |
| 320 | 1, 2, 3 | 0.41537910, 0.28502407 | 16, 24, 32 | 0.24270295, 0.10400059 |

For example, the 320-cell far receivers give mean inward times of 50,066.940, 55,393.111 and 59,386.734 home offers. Dividing the last-minus-first difference by 38,400 predicts **0.24270295**. The two calibrated Ramsey readings give **[0.238968, 0.247466]** and **[0.238837, 0.247334]**. The separate sharp-sector readings give **[0.241401, 0.243961]** and **[0.241354, 0.243913]**. These intervals use the common uniform-reference expectation of the existing meter. The stored comparison also reproduces the original separate-reference analysis. [Both laboratories, near and far](results.json)

## Why the directed clock fixes a voltage difference

A remote station prepares one retained marker at \(y\). Home counts every comparison offered on an incident seam through the first detected arrival, including idle offers and the terminal offer. The remote launch and home counter start require an agreed preparation event. The earlier round trip only stamped departure and the acknowledged return at home. A remote-start timing trial isolates the inward leg directly. [Actual remote-start records](TRAJECTORIES.md) · [Earlier round-trip apparatus](../return_rod/README.md)

If \(K\) is the number of uniformly chosen comparison matchings, a home opportunity has probability \(d_s/K\). The measured half-transfer on unlike stocks gives the one-marker kernel \(P=I-L/(2K)\). The expected home count \(H_y\) satisfies \(H_s=0\) and \(LH=2d_s\) away from the source. The same connected graph has a unique mean-zero Green column \(V\) solving \(LV=\delta_s-\mathbf1/N\). Substitution and grounded uniqueness give \(H_y=2d_s N(V_s-V_y)\). Uniform enrollment within each detector shell therefore gives

\[
   \overline V_A-\overline V_B =
        \frac{\overline H_B-\overline H_A}{2d_sN}.
\]

The arithmetic means use exactly the original target IDs. The home degree is five on all four boards. On the cell the exact incoming times 22, 28 and 30 give voltage differences \(1/15\) and \(1/60\). [Finite proof](ReturnLeg.lean) · [Independent timing and detector tests](test_return_leg.py) · [OPH Green theorem](../../../../../../Lean/Screen/DiscreteCoulombGreen.lean)

## What the records establish

- **Finite exposure.** The field receiver averages injected markers from age zero to \(T-1\), giving \(V_T=V-P^T V\). The correction to a drop is bounded by the range of \(P^T H/(2d_sN)\) across starting ports. The receipt propagates an independent grounded-equation residual, floating-point bounds and this finite mixing correction. The largest finite-age allowance is \(2.393\times10^{-9}\) in the original voltage units. The companion uniform-reference calculation checks the absolute readings. [Numerical enclosures](./__main__.py) · [Uniform-reference calculation](uniform_reference.py)
- **Sampling and reuse.** For each laboratory the receipt compares the finite prediction to the original 99% calibrated field and tag intervals. It also forms a 99% simultaneous Clopper–Pearson comparison of the two active-source readings after their common blank cancels. Both Ramsey analyses propagate the measured gain. Every one of the 128 displayed intervals encloses the full predicted range. This count includes reuse of the same data by the two interval methods and the identical near/far cell window. The original voltage banks comprise simulated draws from the configured meter. The exact return means are predictions of the ideal calibrated transfer. [Raw-bank interval reconstruction](../far_field_audit/README.md)
- **Direct paths and their tail.** In separate remote-start experiments, 24,576 individual markers were followed from the actual far shell populations. The home detector recorded 12,216 arrivals and 12,360 explicit timeouts. All 24 lab/shell cohorts agreed with the independently predicted stopping-time distributions at the three test cutoffs. At 32 hops on the largest board, 223 and 249 of 1,024 starts reached home by 15,360 home offers. The remaining 801 and 775 are recorded as timeouts. These observations test the arrival law through the cutoff. The unrestricted mean of 59,386.73 follows from the finite hitting theorem. [Individual histories, controls and uncertainty](TRAJECTORIES.md)
- **Spatial claim.** The independent inverse-hop and inverse-round-trip tests on these same federations still miss the held far voltage. This packet preserves both residuals for every original lab and window. The return-time theorem fixes a native potential difference on the original emitter. Establishing an inverse physical distance and elementary electric normalization for that field remains open. **OW-20 remains local Partial.** [Recorded earlier residuals](results.json) · [Source-centering audit](../far_field_audit/README.md) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L124)

The absolute-voltage test extends the same time conversion to every source-centered shell. All 484 detector intervals contain its predictions, including 452 on the three federations. [Uniform-reference results and finite exposure](UNIFORM_REFERENCE.md)

From the reverse-engineering-reality root, run

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.return_leg_field --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/mamenas_visser/openwave/row_20/return_leg_field/test_return_leg.py
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_20/return_leg_field/ReturnLeg.lean)
~~~
