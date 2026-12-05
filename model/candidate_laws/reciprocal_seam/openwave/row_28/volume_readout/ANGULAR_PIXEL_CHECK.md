# Does one native address mark one equal piece of the horizon?

**Not if the physical directions use the native midpoint map as drawn.** The middle child of each original icosahedral triangle has the same number of descendant addresses as a corner child. On a round sphere it subtends about **20.31% more solid angle** than a corner child. This difference holds at Level 13, Level 202 and every other refined level. A single gain cannot repair it.

| First-level region inside one original face | Fraction of all addresses | Solid angle | Relative to an equal share |
| --- | ---: | ---: | ---: |
| Middle child | 1/80 | 0.17985350 sr | 1.144983 |
| Each of three corner children | 1/80 | 0.14948834 sr | 0.951672 |
| Equal-share target | 1/80 | 0.15707963 sr | 1 |

The [registered unit-direction geometry](../../../../../experiments/mamenas_visser_formation/lss202_geometry/topology.py) joins adjacent vertices with normalized midpoints. The same geometry certificate supplies the [Level 201/202 native port comparison](../../../refined_patch/level201_202_wiring.py). Write $s=1/\sqrt{5}$ for the dot product of any two vertices at the corners of a root face. Any two midpoint directions of that face then have dot product $d=(1+3s)/(2+2s)$. By the spherical cosine rule the middle child's interior angles have cosine $d/(1+d)=s$. Its solid angle is $M=3\arccos(s)-\pi$. The strict inequality $M>\pi/20$ follows from

$$
\cos^2(7\pi/20)=\frac{1-\sin(\pi/5)}{2}>\frac15,
\qquad \sin^2(\pi/5)=\frac{5-\sqrt5}{8}<\frac9{25}.
$$

The latter inequality reduces to $53^2<5\cdot25^2$. The three corner children are congruent and the original face has solid angle $\pi/5$, so each corner has $(\pi/5-M)/3<\pi/20$. All descendants of one first-level child partition that child under the same great-circle refinement; finer subdivisions cannot redistribute area between these four regions. The displayed decimals are illustrative. The strict inequality and equal descendant counts do not rely on floating point.

**What observers would have to compare.** Fix observer 0's proposed round horizon and direction map. Compare two complete direction apertures corresponding to one original face's middle child and one corner child, using the same independently calibrated solid-angle or proper-area instrument. The angular ratio can be tested on any one independently established round cross-section if the same directions are carried radially to it. If the aperture covers coincide with these native directions, observer 0 must recover the two different area shares. A reader that assigns the same proper area to each native address predicts equal shares. The comparison requires neither an elapsed-time measurement nor an enumeration of fine addresses. It is a theorem about the proposed map and round metric, not an acquired physical direction or area reading.

This does not exclude a different observer-calibrated, area-preserving map, nor does it exclude a pixel calibration that specifies **only a mean**, rather than each address's proper area. In the native angular map, the correct relative area marks of a round cross-section would be $N_L\Omega_i/(4\pi)$ per address, with $\Omega_i$ the address's native solid angle. They sum correctly but do not fix the unknown physical scale or show that the cross-section is the horizon. Assigning the proper mean $P_\star\ell_P^2$ directly to that horizon would need the same-domain attachment in [the amplitude theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean). A degree-one bridge to the abstract support alone does not give that metric attachment.

From the repository root, run:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout.angular_pixels
```

The script checks the exact root dot products from the geometry literals, cross-checks the 20 root and 80 child solid angles with the registered triangle generator, and prints the source digests. It does not open any stored simulation runs or alter the flux-enabled candidate law.
