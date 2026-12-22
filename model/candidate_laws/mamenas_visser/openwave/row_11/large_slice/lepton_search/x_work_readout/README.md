# Read the transverse contribution before the X crossings

Nineteen signed face circulations at launch determine the work at every booked X crossing on the committed finite field instrument. Eighteen leave at least two faces unread. For each such pair an explicit launch gives the same reads on the other eighteen faces and different work on each of the two route orders. Six independent linear contrasts suffice if the observer can directly measure combinations of face circulations. An independent phase read on supplied launches distinguishes the Coulomb-only control, the commissioned zero-work control, and a field that differs only on the two hardest faces to distinguish by their work. [Executable](__main__.py) · [Exact coefficients and counts](receipt.json)

## Commission a phase reader without fitting the work

Use the X mark at owner 6,396,870 port 8 and the archived routes through ports 1 and 9 in sweeps 1, 2 and 1,000. The replay checks 1,488 captured sign bits and 240 captured terminal bits. The held sweep repeats the timing of sweep 2 with different posted signs. The prepared comparison keeps the finite Ampère step $h=1/4$, unit charge, uniform compensating load and zero initial magnetic field. Its field and reference coupling are supplied in model units. [Archive and dressed X returns](../persistent_x_loop/README.md) · [Field and preload preparation](../x_gauss_work/README.md)

The observer uses separate matched replicas of each launch for a unit-charge route phase comparison before moving X. Orient all triangular faces consistently and compare the loop to a bypass over the first field interval. The electric circulation $y_f$ produces relative phase $-hy_f$. The plus-read probabilities on separate cosine and sine references are $(1+cos(-hy_f))/2$ and $(1+sin(-hy_f))/2$. Recover the signed angle on its calibrated branch. Every offered phase is away from the branch cut. The closed cell gives a single exact relation, $\sum_f y_f=0$. [Finite oriented seam transport](../../../../../../../../Lean/Screen/HolonomyInterference.lean) · [Winding and reversed-charge controls](../dressed_flux/README.md)

Propagate transverse unit launches through the zero-current field update to construct the appointment coefficients independently of the launched field. Their midpoint pairing with the booked seam displacement gives $D_{if}$, the response per unit circulation at face $f$ for crossing $i$. For a charged launch the work forecast is the known Coulomb-initialized trajectory response plus $\sum_f D_{if} y_f$. The replay constructs this map from the signed incidence and booked timings. It separately evolves the sourced fields on the three routes and evaluates the work from the before and after electric meters. The finite balance theorem equates each such pairing to the staggered field energy increment. [Finite hopping work](../../../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

## Verify the work and the observation bound

The six crossing rows from the two route orders have rank six. The three rows of either order alone have rank three. The finite observation theorem makes membership in the linear span of the measured forms both necessary and sufficient for determining each linear output. The work offset is fixed by the source preparation. Thus any set of fewer than six scalar linear forms leaves a differing work vector on this family of both routes. For raw local faces, assign extra circulations $+1$ and $-1$ on the two missing faces. The exact incidence inverse constructs the corresponding divergence-free launch. The remaining eighteen reads and all Gauss loads agree. For every one of the 190 omitted pairs, at least one work reading changes in each route order. Across both orders the weakest maximum change is $1/30$ model units, attained by faces (0,5,11) and (4,5,11). The receipt records the full coefficients and orientation conventions. [Finite decoder and invisible perturbation theorems](../../../../../../../../Lean/Geometry/SourceTemporalObservation.lean)

The decoder omits face (0,10,11), selected by minimizing the maximum sum of absolute decoder coefficients over the six work readings. Its maximum amplification of the raw circulation error is $85/48$. Each station uses $2^{24}$ simulated offers per quadrature per face per arm. A simultaneous 99% bound on the plus probabilities gives a bound of $\arcsin(2\sqrt{2}\epsilon)$ on the angle error when the plus-probability radius is $\epsilon$. Applying the finite decoder error theorem gives a work half-width of 0.01133 model units across both stations and all arms.

| Supplied launch on held sweep 1,000 | Exact first-crossing work | Station A forecast | Station B forecast |
| --- | ---: | ---: | ---: |
| Coulomb-initialized reference | $19/60$ | 0.31639 | 0.31689 |
| Commissioned transverse field | $0$ | 0.00033 | −0.00032 |
| Commissioned field with the weakest hidden face pair | $1/30$ | 0.03336 | 0.03286 |

The commissioned and altered forecasts have disjoint intervals at both stations. All three crossings on the held route agree with the separately evolved field comparisons within the stated radius.

The work comparison inherits the supplied field clock and independent phase-reference preparation. The ordinary native tape records load, overlap signs and orbital terminal intensities. The proof of phase invariance for those readers applies to any scalar seam phase in the tested candidate coupling, including the phases induced by the tested launch profiles. The matched phase probes supply the extra information in this experiment. A physical native work claim requires source-linked phase records and a clock transfer on the free donor. [Scope of the ordinary archive comparison](../dressed_flux/README.md)

From the research root, verify the receipt.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_work_readout
```
