# Does the heavier opening bend and delay the same ray?

**Across Y the higher-work sample returns later and turns less far outward. Along Y it returns earlier and turns farther outward.** In both directions the two samples beat the clear travel time. On this calibration the apparently favourable sign across Y comes from reducing an existing advance. It fails the rotation test for an ordinary attractive source.

[Paths and control readings](readings.json) · [Replay](measure.py) · [Independent checks](test_rays.py) · [Sign algebra in Lean](Signs.lean)

## Which part is measured?

* **Selection and work.** The [two common flashes](../LISTEN.md) select four masks at owners 59 and 58 on Level 1 and at 22 and 28 on Level 2. The response banks are simulated on release 20261203-electric-seams-v1 with [these manifest digests and electric histories](../listen.json). The local Y work predicts the weights below. No angle or travel time is used to choose them.
* **Directional propagation.** The [regular periodic comparison](../SPEED.md) supplies one-step signed pulse transfers in ordinary face pitches. This test reads additional group velocities from those records at the oblique normals required along each predicted path. The charts have periods $L=4,8$.
* **Conditional prediction.** For each retained mask repeat its pattern throughout a large diamond with a regular exterior. Take the long-wave description separately in each part and use transmitted geometric optics across the interfaces. The patch shape, periodic repetition of one mask per trial, matching across a boundary, exterior length standard and clock convention are supplied. The small spheres have no such surveyed diamond. No new macroscopic flight or physical proper-clock measurement is claimed.

The test uses the distribution of the mask at one shared birth. Independent offers at every site would define a different region. The replay takes the average after solving every path. It does not fit a refractive index, bend, delay or source strength.

## Fix a range and one clock

Let $R$ be the half-diagonal of the diamond in regular pitches. In units of $R$ the diamond is $|x|+|y|\le1$. Sender S at $(-2,1/2)$ and receiver T at $(2,1/2)$ use unchanged ordinary exterior stations. A clear one-way trip takes $4R/c$ field comparisons, $c=1/\sqrt6$. Keep this ruler when switching the interior. T identifies the incoming ray and sends it back along its reciprocal path with a known relay dwell subtracted. S counts both events on its own c3/c6 comparison record. The sender and receiver also compare the outgoing and incoming forward bearings against the line ST. A positive net turn points away from the centre for this upper passage. A change in turn and a turn toward the centre are distinct comparisons.

The recovered tensor for a single lost bond of unit direction $u$ is

$$
 D_u=c^2\left(I+\frac{2uu^\top}{N-1}\right),\qquad
 M_u=c^2 D_u^{-1}=I-\frac{2uu^\top}{N+1},\qquad N=L^2 .
$$

Here $u$ is the line joining the two old face centres. The bond directions for Y, B and C are $0^\circ,60^\circ,-60^\circ$ up to reversal. The open mask uses $M_0=I$. The ray travels in the direction of group velocity, which can differ from its wave normal. The dispersion relation $\omega^2=k^\top D_u k$ gives velocity $D_u k/\omega$. Its dual travel time over displacement $Rd$ is $(R/c)\sqrt{d^\top M_ud}$.

## Predict the same path and its turn

Minimize over entry and exit locations $P,Q$ in the diamond,

$$
 F(P,Q)=|P-S|+\sqrt{(Q-P)^\top M_u(Q-P)}+|T-Q|.
$$

The measured quantities would be the change of the round trip per $R$, $2(F-4)/c$, and the angle of $T-Q$ minus the angle of $P-S$. A reciprocal return doubles the time. No record of a moving diffraction maximum enters.

The functional is convex. For any path touching the diamond, take its first and last contacts. All intermediate displacements cost at least their $M_u$ lengths, including any excursion outside since $M_u\preceq I$. Their sum is bounded below by the straight interior chord length. A path missing the diamond costs at least four. The computed solution enters on the upper left face and exits on the upper right, and realizes the lower bound.

For an explicit check define $a,b,d$ as the three gradients of the segment lengths with respect to segment displacement. For the two ordinary parts they are unit direction vectors and for the middle part $b=M_u(Q-P)/\|Q-P\|_{M_u}$. The replay solves continuity of tangential momentum. The [tests](test_rays.py) also check

$$
 (a-b)\cdot(V-P)\ge0,\qquad (b-d)\cdot(V-Q)\ge0
$$

at all four vertices $V$ to numerical precision. These are supporting-plane certificates of the global minimum. On the upper faces they imply $b_y-a_y\ge0$ and $d_y-b_y\ge0$. All exterior directions have positive horizontal component, so the net turn is outward or zero. The change in propagation time is nonpositive since the original straight chord is admissible and $M_u\preceq I$. It vanishes when that chord is perpendicular to $u$, since even applying the faster metric to the entire displacement then costs four.

The time obstruction extends to other periodic lock patterns on a regular patch. Each lock restricts the admissible periodic correctors in the [quadratic energy minimum](../SPEED.md#derive-the-long-wave-response). Corner weights still sum to the original area. A more constrained pattern can only increase the effective squared-speed tensor, provided its winding problem remains admissible. Its inverse decreases in quadratic-form order. Under this same geometric-optics prescription and exterior clock a fastest transmitted path cannot acquire a positive delay from introducing such locks into a clear region. This conclusion leaves other sources of delay, including a change of the clocks, untested.

## Compare the two work banks

Write $p=(16W-27)/245$ for the conditional probability that Y is missing, and $k=31/287$. The open, Y, B and C weights are $(1-p)(1-2k),p,k(1-p),k(1-p)$. The replay checks these against **both** flash selections in both surroundings at each centre. It uses the first three [spare-stock preparations](../listen.json), with mean Y work approximately 1.86497, 1.92019 and 1.97501. The comparison below subtracts the first from the third. Each time is in field comparisons per patch radius in pitches. Angles are in radians.

| Period | ST relative to Y | Higher minus lower return | Higher minus lower turn |
|---:|---|---:|---:|
| 4 | Along | −0.00219584 | +0.00079978 |
| 4 | Across | +0.00037400 | −0.00013890 |
| 8 | Along | −0.00052836 | +0.00020907 |
| 8 | Across | +0.00009031 | −0.00003596 |

At period 4 across Y, lower and higher work give respective travel changes of −0.051440 and −0.051066 against clear, and respective net turns of +0.019104 and +0.018966. The transverse Y closure is transparent for this chord. B and C each give an advance and an outward turn. Raising the chance of Y takes probability from both. The difference looks like a delay and inward change while each ray remains at least as fast as clear.

For any observable with zero clear contrast let $y,b,d$ denote the three individual changes. The higher-minus-lower contrast is $\Delta p[y-k(b+d)]$. On averaging over three rotations of the lock axes relative to the diamond it becomes $\Delta p(1-2k)(y+b+d)/3$. Since $1-2k=225/287>0$, this average advances and turns outward in the replay. The 90° comparison uses the same diamond by its symmetry. [Lean](Signs.lean) verifies the conditional weighting, signs, rotational identity and addition of the interface inequalities. The chart physics and the variational construction are separate.

## Held optical check and limits

On the [original signed transfer blocks](../angular.json) the replay differentiates the Bloch phases at each predicted local wave normal. For the lowest normalized eigenvector $v$, eigenvalue $\mu=2(1-\cos\theta)$ of the Hermitian matrix $A$, the group velocity is $v^*(\nabla_k A)v/(2\sin\theta)$. The derivative acts only on known period offsets. The new phase steps are 0.06 and 0.03 per period, with the leading quadratic error cancelled. The C orientation reflects the B data by regular lattice symmetry. The oblique normals test directions beyond the original four.

Across 32 paths the recovered directions differ from the predicted segment directions by less than $7\times10^{-11}$ radians in this replay. Summing segment lengths divided by the recovered speeds gives the one-way time per radius within $6\times10^{-10}$ field comparisons. These checks reuse the signed means. They test local group propagation conditional on the predicted entry and exit points. They do not measure interface phase, reflection, transmission probability or a full flight. The geometric prediction assumes wavelengths large against $L$ and small against $R$, transmission through both faces, and no additional leading interface delay. A common proper clock calibration and a geometry supplied by the actual weighed source remain open for OW-27.

From RER with NumPy, SciPy and the Lean project available run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area/rays
python -B "$d/measure.py" --verify
python -B -m pytest -q -p no:cacheprovider "$d/test_rays.py"
f="$PWD/$d/Signs.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
