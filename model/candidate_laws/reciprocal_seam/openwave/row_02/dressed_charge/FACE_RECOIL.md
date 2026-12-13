# Does the other charge's measurable field make a lower recoil?

**Two charged singles compare directly on the face camera.** Their primary contact records zero current. On matched replicas with active face evolution, changing the second birth changes the first birth seam's mean electric reading by $-1/27$ in thirds after two field comparisons. The material contact keeps both singles at their apertures on all four placements. The electric signal and the material response can be separated without an exchange guide.

[Camera and calculation](face_recoil.py) · [Independent checks](test_face_recoil.py) · [Field and material law](../../../SPEC.md) · [Storage experiment on these same sources](EDGE_CAMERA.md)

## Which observer holds which record?

Use the Large Defect Collider release `20261203-electric-seams-v1`, `level202-r3000`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [source checks](frame_camera.py) bind the camera manifest and `face.json` with SHA-256 `b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4`. Three oriented contacts use these camera offsets.

| Reading | Outward direction | Rank | Recorded material | Electric transfer in thirds |
| --- | --- | ---: | --- | ---: |
| $a$ | 1597173462 to 1597173463 | 10 | Vacancy and double to lower and upper | $-3$ |
| $b$ | 1597173417 to 1597173422 | 20 | Vacancy and double to lower and upper | $-3$ |
| $s$ | 1597173462 to 1597173417 | 29 | Two lower singles, both retained | $0$ |

The endpoint service words, ranks and signed changes agree in reverse. The ranks order dependencies. The archive contains no elapsed time or intervening wave measurements for this experiment.

On fresh copies, prepare the same two strict inputs with the same incoming field. Record a bit for each former vacancy, 1 for a lower, 0 for an upper. Each of the four words $\alpha\beta$ has probability $1/4$ after summing the private collar outcomes. Code checks all 16 branches. Read the placements through the material records, leaving the field unmeasured. Use the same other stocks, currents and clock settings for all branches. Apply both writes before the first field step, with the other material contacts held. On the continuing record program of 1597173462, take one field step per matched comparison of the participating readers. On separate copies read each of $a,b,s$ after one or two steps, subtracting its own $00$ mean. Repeat the ordinary $s$ service on matched replicas at these delays. The preparation and release times are supplied.

## What survives an unknown exterior?

The [native face walk](../../row_31/loop_phase/loop_phase.py) crosses a seam and takes the slot after its reverse, modulo three. From both directions of $a$ and $b$ it gives four distinct unmerged hexagons on 19 enrolled seams. Each boundary closes after six corners, so each area is one. Both faces of $s$ are among them.

Let $C$ be the oriented seam by face matrix, $A$ the diagonal face areas, $L=CA^{-1}C^\mathsf{T}$ and $h=1/3$. The difference at release is $d=-3\alpha e_a-3\beta e_b$ with the magnetic mean unchanged. The c2 updates are $B'=B-h A^{-1}C^\mathsf{T}E$ and $E'=E+h C B'$. By linearity they propagate these differences in the means under c4. Thus
$$
d_1=(I-h^2 L)d,\qquad d_2=(I-3h^2 L+h^4L^2)d.
$$

Every nonzero entry of the three rows of $L$ lies on the 19 seams. The corresponding block of $L^2$ consists of their pairwise dot products. In the order $a,b,s$ the two blocks are
$$
\begin{pmatrix}2&0&-1\\0&2&1\\-1&1&2\end{pmatrix},\qquad
\begin{pmatrix}14&1&-7\\1&14&7\\-7&7&14\end{pmatrix}.
$$
The [exact rational step](../../../electric.py) gives the same table as the matrix calculation. The results apply to the mean contrasts for every exterior completion preserving these faces, given matched initial conditions outside the two writes.

| Placement | $(a,b,s)$ after one, times 9 | $(a,b,s)$ after two, times 81 |
| --- | --- | --- |
| 00 | $(0,0,0)$ | $(0,0,0)$ |
| 01 | $(0,-21,3)$ | $(-3,-123,60)$ |
| 10 | $(-21,0,-3)$ | $(-123,-3,-60)$ |
| 11 | $(-21,-21,0)$ | $(-126,-126,0)$ |

The two contributions cancel at $s$ for 11. At $a$ the second charge changes the two-step reading by $-1/27$ with the first held fixed. One more step depends on the exterior. In the four-face calculation the $01$ contrast at $a$ is $-31/243$ at step three. Opening the adjacent enrolled hexagon from 1597173419 towards 1597173416 gives $-32/243$. These are two boundary controls, with other faces held.

## What does the material detector see?

The completed ordinary gate on two singles is identity with amplitude $+1$. Its electric increment is zero for every incoming field reading, so the gate acts as identity also on a superposition with a field reference. The earlier births can correlate the field and the material. This gate contributes no extra interaction phase.

Replace the quiet service by full exchange on the same enrolled contact. Its signed change is $3(\alpha-\beta)$, distinguishing the two unlike controls. On 11 an exchange of identical lower labels gives exactly the same material reading as holding. A claim about individual identities crossing on 11 would exceed the records. The zero transfer conclusion concerns the specified material gate. Neither the force in physical units nor a transferred mechanical momentum is measured, so this test infers no inertial mass.

## Would counting error hide the electric signal?

This forecast assumes the c5 transverse vacuum, a fixed longitudinal preparation, charge-dependent displacements, ideal single-seam quadrature readings and independently repeated trials. Sharp material heralding and an electric quadrature on a separate read avoid assigning sharp electric and magnetic values together.

For a positive eigenvalue $\lambda$ of $A^{-1/2}C^\mathsf{T}C A^{-1/2}$, take the normalized electric mode and the corresponding mode of $A^{1/2}B$. Their commutator is $i\kappa\sqrt\lambda$, $\kappa=18$. With $x=h\sqrt\lambda$ their conserved quadratic form has diagonal entries 1 and off-diagonal entries $-x/2$. Completing the square gives the ground covariance
$$
\frac{\kappa\sqrt\lambda}{2\sqrt{1-x^2/4}}
\begin{pmatrix}1&x/2\\x/2&1\end{pmatrix}.
$$
The step preserves this matrix. The [sphere bound](../../../SPEC.md#electric-seams) $\lambda\le9$ limits each electric variance to $18\sqrt3$. A seam's squared projections on the orthonormal transverse modes sum to at most one, and displacements preserve covariance.

Set $n=2^{22}$. Run $8n$ independent trials per setting for three seams and two delays. Retain all heralds and take the first $n$ readings of each word per setting. Report a shortage if any of the 24 groups has fewer. Each count has mean $2n$, so a multiplicative Chernoff bound gives shortage probability at most $24e^{-n/4}<0.001$. Conditional on sufficient counts, each difference of two sample means has variance at most $36\sqrt3/n$. A Gaussian tail bound and union bound over the 18 contrasts give simultaneous coverage above 99% including shortages, at half-width
$$
\sqrt{72\sqrt3\log(36/0.009)/n}<0.01571<1/54.
$$
This budget concerns the calculated mean contrasts on the specified replicas. The camera archive provides the births, contacts and wiring.

~~~sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.face_recoil ../large-defect-collider/docs/LSS/data/player-electric
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_face_recoil.py
~~~
