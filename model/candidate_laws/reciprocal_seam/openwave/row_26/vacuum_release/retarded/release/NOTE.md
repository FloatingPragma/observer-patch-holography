# Reading the landing positions

[Design](DESIGN.md) · [Derivation](../ASYMPTOTIC.md) · [Recoil calibration](../RECOIL.md) · [Two triples](readings.json) · [Stopped packet](recoil.json)

At the receiver, six owners record which corner the tag reaches. Repeat on fresh copies, counting every landing. Compare how quickly the mean position starts to bend when the source owners change their opening work. Preparations, field appointments and the probe release hand are specified in the [comparison](../ASYMPTOTIC.md#the-measured-comparison). These are simulated probability means on the regular chart. The [small sphere](../pair/NOTE.md) checks propagation between switches separately.

## Recover the reading

Number the corners cyclically. Let $L_j$ be the change in real two-path visibility through corner $j$, differentiated at zero source exposure rate. The two paths together contribute twice at their common landing and subtract once at each start. The resulting changes of probability curvature and the initial acceleration contrast are

$$
 D_j=(2L_j-L_{j-1}-L_{j+1})/12,
 \qquad a=\sum_j D_j v_j=\sum_j L_j v_j/12 .
$$

The six $D_j$ sum to zero. The equality for the position uses $v_{j-1}+v_{j+1}=v_j$. This is a difference of initial second derivatives with respect to probe exposure. The two triples store the $L_j$ as **through** and $D_j$ as **landing**. Divide by the independently read work gap $F_A$. The coherent packet stores **response** already per work after retuning its rest kick. Its **work** records hold three axes each with twists $0,\pi,-\pi,2\pi$. The difference of the middle two divided by four measures projected velocity. The last minus the first divided by eight gives directional mobility. The kick is chosen by velocity alone.

## What doubling the range does

For the stopped probe, the numbers below are the inward component in face pitches per squared release exposure, per source rate and source work gap. The last column compares with the independently predicted leading term over **all seven** positions. No slope, intercept, power or clock conversion is fitted.

| Field comparisons | 32 pitches | 64 pitches | Far / near | Observed / predicted |
|---:|---:|---:|---:|---:|
| 334 | 3.41577 × 10⁻⁸ | 8.56453 × 10⁻⁹ | 0.25073 | 0.99566–1.00278 |
| 392 | 3.41589 × 10⁻⁸ | 8.56755 × 10⁻⁹ | 0.25082 | 0.99569–1.00280 |

The predicted coefficient is $3.51298177\times10^{-5}$ in these units. For the four-site source at $h=-1/4$ relative to zero multiply by $F_A/16$, then by the source rate for the linear term. At 32 pitches the slope before the rate factor is about $2.05\times10^{-9}$. A doubling would retain one half for a pure inverse-distance law and one eighth for an inverse cube. The sign and strength refer to the average over prepared orientations. A fixed contact need not pull radially.

## Resolution and controls

* We chose the sustained schedule after exploring transient windows and finite-period errors. In each band the same smooth start and two common release times apply to every radius and bearing. The alternate triple launch also tests 16–32 pitches, with maximum fractional discrepancy below 0.018. At 32–64 pitches the two launch protocols agree to within 0.000001 in units of the leading prediction.
* The [mesh calculation](mesh.py) uses a periodic regulator only to prepare the electric and covariance kernels. It combines periods $n,2n,4n$ at $n=512,1024$ respectively. The scalar potential uses $(4E_{4n}-E_{2n})/3$. With $G'_n=2G_{2n}-G_n$, the covariance uses $(8G'_{2n}-G'_n)/7$. At the first release time replacing it by $G'_{2n}$ changes the ratios by less than 0.00061. These differences are convergence checks. They do not bound the error of either extrapolation.
* Evolution uses a shrinking real-space patch large enough to contain the complete dependence cone. The electric pilot vanishes before arrival. A [grounded graph inverse and independent mode sum](test_kernels.py) check the sublattice offset and propagation. The [work-matched controls](../source/NOTE.md) test what the source actually writes. The [rest check](inertia.py) includes the change of the stopping kick when the source rate changes.
* No finite-count resolution is claimed. The means determine the derivative on this apparatus. See the [rate bound](../ASYMPTOTIC.md#7-finite-nonzero-exposure) for the order of limits. The large-chart proof has its own refinement conditions. These meshes do not certify that remainder at a named sphere level.

From this directory with NumPy, SciPy and pytest installed, run

```sh
python mesh.py --verify
python inertia.py > /tmp/retarded-recoil.json
diff -u recoil.json /tmp/retarded-recoil.json
python -m pytest -q test_kernels.py test_release_records.py
```

The full replay can differ in final floating-point digits across libraries. The [record checks](test_release_records.py) reconstruct the results from the saved means without calling either simulator.
