# What does the surrounding contact exchange with the released material?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

On the two Level 13 bound-pair circuits, independent phase comparisons at the fixed side contact account for the measured change in the sine of the guide translation phase. A separate moving-support control also closes a material-plus-support ledger by independently detecting each side's recoil. Its exact closure is **modulo the ring length**. The ordinary signed sum fails on directly recorded events. Neither comparison yet supplies a native mechanical momentum or a rest mass. [All detector banks, source identifiers and controls](support-recoil.json)

## A fixed contact with its own comparison

Use the same weak singlet bound-band preparation and the distinguishable colour stock. Reuse both authenticated circuits, the 18-port release from 1002002 and the 30-port release from 1014048. Open only the side link found in the previous experiment. Select a source with joint ring bin 3 on fresh copies and leave the third stock and both weak stocks free under the declared exchange. This selection is part of the apparatus. It is not a native preparation or a zero-momentum rest state. [Bound-pair collision and underlying station receipts](BOUND_PAIR_COLLISION.md)

Let $T$ be the signed joint shift of the material, fixing the side site, and $P=(T^\dagger-T)/(2i)$ its sine observable. In the closed ring $H$ commutes with $T$. The newly opened link contributes the native local operator

\[
V=\tfrac12(I-S)+8D,
\]

Here $S$ is the full exchange and $D$ projects onto unequal occupation at the two endpoints in this sector. Put $Z=I-2D$. The exact finite equation is $\partial_t\langle P\rangle=i\langle[V,P]\rangle$. This predicts a comparison at the open seam.

\[
i\langle[V,P]\rangle
=\tfrac12\operatorname{Re}\langle ST-ST^\dagger\rangle
 +4\operatorname{Re}\langle ZT-ZT^\dagger\rangle.
\]

Acquire those four real parts with separate controlled-order phase pointers on replicas at each time. The $S,Z$ operations act on the added contact. $T$ is a separately commissioned whole-ring pointer. This reconstructs the contribution from *measured side-contact effects* without using the initial and final guide readings to define it. Integrate over the exposure and compare against separate beginning and end quadratures of $P$. Shift-centred sparse propagation agrees with a direct full-interval propagation. The integration error bound uses the maximum absolute Hamiltonian row sum and a degree-31 Taylor bound on each Gaussian quadrature interval. The following intervals primarily reflect simulated detector counting uncertainty.

| Circuit | Change in guide detector | Integral from the side-contact pointers |
|---|---:|---:|
| 18 ports | −0.83633 [−0.83741, −0.83524] | −0.83602 [−0.83743, −0.83462] |
| 30 ports | −0.46334 [−0.46442, −0.46225] | −0.46351 [−0.46526, −0.46177] |

The load-contrast term accounts for about 90% of the integrated reading over the full history. In separate interventions, retain either exchange or contrast on the side. **With contrast alone, no stock can enter the side port.** The guide detector nevertheless changes by −0.72303 and −0.45989. Exchange alone gives −0.35161 and −0.15599. These interventions change the intervening history and do not add linearly. A fixed support has no freely recoiling material register. The integral measures a force-like observable on $P$, whose units and addition law belong to the guide.

## Let an independent support carry recoil

Supply a new $N$-state mobile mount. A location $s$ attaches the side contact after shifting the ring part by $T^s$. Neighbouring mount positions exchange with amplitude 0.35 in exchange units. For simultaneous translation of the material and mount, the open controller

\[
H_{\rm full}=\sum_s |s\rangle\langle s|\otimes T^s(H+V)T^{-s}
 +0.35(2I-U-U^\dagger)\otimes I
\]

is invariant, where $U$ shifts the mount. At fixed total angle $k=2\pi J/N$, the lift is $N^{-1/2}\sum_s e^{iks}|s\rangle\otimes T^s|\chi\rangle$. This reduces the calculation to $H+V+0.35(2I-e^{ik}T-e^{-ik}T^\dagger)$. A direct application of the full coordinate operators checks the block reduction and energy conservation. The contact positions at varied $s$ are supplied here. The archived side port physically links to only **one** tested point of each ring, so rotating this support is not an unmodified native mechanism.

The source reads a zero-bin mount and a material bin of $2$, $3$ or $-3$. The receiver first Fourier-reads the support on its own register and independently interrogates the material's full three-stock word. It retains the full joint histogram, with the intact bound-pair component and all other outcomes. An entirely separate phase pointer on $U$ measures the new support's kinetic energy. The support count is never inferred as the difference between the matter's two readings. Closed-contact controls produce no support recoil, and reversing the signed launch reverses the mean sign of the independently read recoil on both fixtures.

The held late comparison of launch bin 3 uses 2,097,152 fresh simulated trials per bank.

| Circuit | Nonzero support recoil | Both a bound-pair click and support recoil | Failures of the ordinary signed sum, excluding events with a Nyquist label |
|---|---:|---:|---:|
| 18 ports | 81.60% | 50.31% | 50,962 |
| 30 ports | 67.61% | 53.51% | 8,348 |

The closed controller comparison and every open trial satisfy $j_{\rm matter}+j_{\rm support}=J\pmod N$. That is a measurable recoil with ledger closure in the supplied controller, not an equality in real-valued momentum. A wrap of either integer label leaves the cyclic character invariant. Taking the sine instead also fails additivity on the same records. For example, the independently read sum of the two sine variables on the 18-port circuit changes from 0.8660 initially to 0.5336. There is no nonzero additive homomorphism from a finite cyclic group to real momentum. A physical continuum approximation would instead need a low-momentum regime with a separately validated spatial ruler, error bounds and a real native reference. Neither the fixed pin nor the mobile simulation supplies those premises. Independent full-cell momentum obstruction (recorded LDC path `science/OPEN_CELL_AND_CONTOUR.md`)

We can now account for the change of guide shift without crediting leakage or arbitrary fitted mass. We cannot carry that calibration over to physical rest energy. A further branch would need an observer-readable, independently surveyed reference with which the same excitation exchanges real additive momentum and passes held energy predictions. Fitting an entropy mass to these cyclic labels would skip that comparison.

The [low-momentum follow-up](LOW_MOMENTUM_LEDGER.md) uses independently counted displacement and hand records on the comparison tracks. Limiting the incoming bin reduces wrap events but does not remove them, including in a test with the side contact already open and zero switching work.

Replay from the RER checkout:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.support_recoil --verify
```
