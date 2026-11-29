# What travels with a pair of printed records?

Two writers each release one doubly occupied port. The two observers can read where both doubles arrive and whether they touch. On fresh copies they can also weigh everything inside the same aperture. Changing the coincidence of the printed bits at fixed single-bit rates changes how often the doubles share an edge. Sharing costs less energy. The mounting that reduces contact consequently gains energy, with the same two material units in every trial. [Native counts](records.json) · [Calorimeter and ordinary reference](../README.md)

## What the energy meter reads

At the native mismatch coefficient eight, let $N_A$ be the enclosed expected number of doubles and let $B_A$ credit half an occupied bond to each of its endpoints. $K_A$ is the sum of the local odd-exchange weights, with boundary seams shared between owners. For each crossing seam let $n_o,n_i$ be the occupancy indicators of its outside and inside endpoints. Counting loads and weighing swap parity predicts the independent regional calorimeter,

$$E_A=192N_A-64 B_A+K_A+S_A,\qquad S_A=16\sum_{\partial A}(n_o-n_i).$$

For the complete board $S=0$ and $B$ is the contact probability. Calibrated sharp words have 10, 11, 11 and 10 allowed exchanges on the 80-owner board. Their generator columns give the exact launch energy variance and a bound valid for every release time. Write the generator after its common offset as $K-64P$, where $P$ reads contact and $0\le K\le12I$. For a launch with $b$ possible moves and contact bit $p$, the exchange mean is $k=b/2$ and the energy standard deviation is $\sqrt b/2$. The conserved energy residual and the exchange bandwidth give

$$64\|(P-p)\psi_t\|\le\max(k,12-k)+\sqrt b/2.$$

Squaring bounds the probability that a later contact read differs from the launch bit. Combining the four bounds at the measured publication contrast $51/1024$ gives a facing-mount excess contact probability between 0.0472907 and 0.0507001 at every time. At time 12 the acquired 99% simultaneous interval is [0.0497495, 0.0497525]. Reversing one rail reverses the population contrast. These statements concern a statistic that can be measured at any appointment. [Proof and records](analysis.json) · [Finite proof](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/PublishedSourcePopulation.lean)

## Is the measured energy a conserved mass carried by the doubles?

Suppose the radial profiles represent a single, ordered flow with positive mass attached to the conserved double count. Its enclosed mass is then a common nondecreasing function of enclosed count, even with different masses per tracer and unknown radial speeds. If the later aperture encloses fewer tracers than $q$ and the earlier aperture more than $q$, positive energy implies that the energy gain on the material surface at $q$ is at least the later aperture energy minus the earlier one. No placement within the unresolved shell enters this inequality. A resolved gain excludes the proposed comoving mass law for these ensemble profiles. Shell crossing, another current, or an angularly structured ensemble changes the physical premise.

The ordinary four-word calibration looked for seven enclosed counts before exposure 16. Two lay inside the common calibration range of apertures zero and one. Fresh simulated count banks, with $2^{48}$ trials per setting, yielded the following results in the reversed sparse population. The bounds include every comparison in the registered 99% family. Assigning the diagonal seam cost to the occupied endpoint gives the meter $E_A-S_A$. The last energy column also bounds every common interpolation $E_A-\lambda S_A$ for $0\le\lambda\le1$.

| Enclosed count $q$ | Early and late exposure | Later minus earlier count | Minimum gain, symmetric meter | Minimum gain, all tested allocations |
| --- | --- | --- | ---: | ---: |
| 15/8 | 2.388336, 12.603180 | between −0.00006020 and −0.00005948 | 5.17274 | 0.05279 |
| 31/16 | 1.845566, 8.524063 | between −0.00006062 and −0.00006010 | 4.56043 | 0.02272 |

At 15/8 the measured difference in the surface assignment is [5.1199306, 5.1199526]. The increase in enclosed exchange work is [0.0644694, 0.0645037]. Counting the boundary accounts for most of the first energy change. An excess survives both assignments. At the prespecified integer appointments the primary symmetric meter alone resolves at least 1.54093 units. A frozen launch yields no resolved reversal. Exchange alone can give a smaller one. The ordering test detects energy transport relative to the tracers. [Selection and independent counts](matched.json) · [All controls](analysis.json) · [Protocol](PROTOCOL.md)

## What would two light signals have to do?

On any spherical screen of areal radius $R$, the two opposite radial light rates normalized to the screen clock have product $s_+s_-=(\partial_\tau R)^2-(\partial_\ell R)^2$. Thus $X=R(1+s_+s_-)$ is twice the Misner–Sharp mass length. Suppose the native energy inside each material surface supplies this mass at the ordinary calibration $\mu=GE/195$ with $G=1/4$. At 15/8 the two instruments above force $\Delta X\ge0.01326345$ and $\Delta X\ge0.00013536$, respectively. The energy and ordering premises are measured on the native board. The identification of its energy with this geometrical mass is the additional physical premise. [Misner and Sharp](https://doi.org/10.1103/PhysRev.136.B571)

A homogeneous contracting sphere realizes the conditional prediction. It assigns the captured energy linearly in count within each unresolved layer, starts at radius 20, and lets the square root of the enclosed mass length vary linearly between the two observations. Independent ingoing and outgoing light paths and the material screen are read to a radius tick of $2^{-48}$. At 15/8, the symmetric meter predicts [0.01329476, 0.01329572] for $\Delta X$ from the measured load and parity components. The two light signals give [0.01329339, 0.01329725]. Midway, material acceleration gives $4\pi Gp$ in [8.36760, 8.36908] × 10⁻⁶. Holding the initial mass fixed gives zero within resolution. The interpolation and pressure history specify this worked geometry. The two lower bounds above hold without either choice. [Light and pressure records](optics.json)

## Does static pressure supply the missing galactic signal?

At 291.07 kpc, all four isolated galaxy stacks of Mistele et al. exceed the most favourable isolated static prediction of this fixed material sector. The comparison doubles the catalogue baryon ceilings and lowers each optical acceleration by two statistical errors plus the full systematic error. It allows any radial energy distribution, pressure magnitudes up to the density, exterior support by the entire mass, compactness and exterior lapse gradient at most 0.001, and vanishing applied traction at infinity. The required total masses are **4.22, 4.08, 5.19 and 3.68 times** the universal native ceiling, in ascending mass bins. Even a further 25% reduction of every optical mass leaves all four above it. With the actual ordinary two-double reference the required factors are 6.92, 6.70, 8.52 and 6.03. An astronomical source with a different inventory or effective stress requires its own observer calibration and radial prediction. [Data](https://arxiv.org/abs/2406.09685) · [Optical assumptions and source reduction](../../../../../../../../code/cosmology/rar_deep_regime/compensation/pressure_budget/README.md) · [Both error conventions](lenses.json)

![Native energy gain on material screens and astronomical lensing requirements](material_flow.svg)

## Reproduction

From the research root use its Python environment. The modules below verify the count banks and their reductions against the deposited results.

```sh
export PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model.candidate_laws.interval_echo_published_records.spherical_dust.source_population.coverage.release.material_flow
for part in measure matched analyze optics lenses; do .venv/bin/python -Bm "$pkg.$part" || exit 1; done
```
