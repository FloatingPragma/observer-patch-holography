# Which bearings are compatible with the seven reports?

[Order and scalar construction](../README.md) · [Station data](receipt.json) · [Range proof](Bearings.lean) · [Control](control.py)

**2b · Shared observation.** Observer 0 (C) and B have the very same ordered slots 10, 3, 1 in the Level 202 material registration. Their neighbours' reports preclude using identical equiangular bearings at both ends in the common clock reconstruction. The conclusion holds in every Euclidean spatial dimension. The registration is a property of the apparatus. Whether its ports actually give physical bearings is the hypothesis being tested.

The observations are on v5 shot 0, job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. [Archive extraction](read.py) verifies the full keys, neighbour and port files, takes their eight-byte keys at the seven panel offsets, and checks the addressed slot against the supplier report. Use C's three neighbours $A_0,A_1,A_2$ and B's first two $B^-,B^+$. The [journal comparison](../certificate.json) is reciprocal.

| Pair | First count in either direction |
|---|---:|
| $C,A_i$ and $B,B^\pm$ | 1 |
| $A_i,B^-$ for every $i$ | 3726 |
| $C,B^+$ | 3729 |

[Independent station clocks](clocks/README.md) extend the icosahedral exclusion to arbitrary affine rates and origins and a specified class of nonuniform clocks. Only three within-station cadence comparisons are required for that result.

## Bearing inequality

Assume stationary positions in a Euclidean conformal chart, speed one, the same strictly increasing conformal clock $T(n)$ with nonincreasing increments, and equivalence of the full measured order with the chart's causal order. The counts start at each receiver's home. Matching their epochs this way is a hypothesis. Put $h=T(3728)-T(3727)>0$. Shift C to the origin and divide lengths by $h$. Put $t=(T(3726)-T(0))/h$. Write $x=B^-$, $y=B^+$ in those units. From the **absence** of the earlier C report at $B^+$ and the three **present** $A_i$ reports at $B^-$,
$$
 \|y\|>t+2,\qquad \|x-A_i\|\le t.
$$
The local radii about C and B are all at most one. Apply the one-hop order to versions 3727 and 3728. All chains reach these versions. If $T$ is affine we may even add arbitrary constant offsets to the seven clocks. In either direction the successful upper bound uses the smaller of the two gaps and the unsuccessful lower bound uses the larger.

Let $u_i$ be the unit bearings from C, $A_i=r_i u_i$, and $g_C$ the mean of their three pair cosines. Let $g_B$ be the cosine between B's two rays. Set
$$
 k=\|(u_0+u_1+u_2)/3\|=\sqrt{(1+2g_C)/3}.
$$
At least one $\langle x,u_i\rangle\le k\|x\|$. Since $0<r_i\le1$, projection of $x-A_i$ onto $x$ gives $\|x\|\le t+k$, also true at $x=0$. Therefore $d=\|y-x\|>2-k\ge1$. Order the B radii as $s\le r\le1$. Then
$$
 d^2=r^2+s^2-2rsg_B\le r^2+rs(1-2g_B).
$$
The last coefficient must be positive. Thus $d^2\le2-2g_B$ and
$$
 \boxed{g_B<1-\tfrac12(2-k)^2=g_C-2(k-1/2)^2\le g_C.}
$$
[Lean](Bearings.lean) proves the projection, chord and separation inequalities under the stated range and cosine inputs. The translation from clock windows to those inputs and the formula for $k$ are given above. No isotropy, continuum dynamics or null assignment of individual links is used.

**Magnitude.** The [orientation calibration](../../band/orientation.py) evaluated at corrected rows 30 and 31 gives cosine $-1/\sqrt5$ for each port pair in this triad. The port graph independently places each pair two edges apart. Importing a regular icosahedral calibration from the smaller apparatus is a supplied choice. At that value of $g_C$, B requires $g_B<-0.6424$, whereas the offered value is about $-0.4472$. If each long upper and lower bound is relaxed by $e$ and each short radius by $e$, the conflict persists for $0\le e\le0.028$ in units of $h$. Indeed $k+\sqrt{2-2g_B}<1.89$ at the offered angles and $1.89(1+e)<2-2e$. This tests errors in the range inequalities, with exact angles.

## Does the reader ever accept the proposed angles?

Yes. Keep both regular angle assignments. In a **control only**, change the C to $B^+$ threshold and its reverse from 3729 to 3728. The [explicit construction](control.py) takes C at zero and B at $(3727.121,0,0)$. Give the $A_i$ radius $0.996$, first component of unit bearing $k$ and azimuths $0,\pm2\pi/3$. Put $B^-$ at displacement $(-0.945,\sqrt{0.995^2-0.945^2},0)$ from B. Rotate this displacement about the third axis through the regular angle to obtain $B^+$. In the upper half of the first two coordinates take the extra home $X$ at distances $6278.804$ and $4394.08$ from C and B. Its fitted time label remains 3000.

Interval arithmetic with 160-bit precision checks all 28 windows. Every range has margin greater than $3/1000$ inside the required unit window. All events fit the parent diamond. The [static and weakly expanding examples](../README.md#one-chart-for-the-records) therefore both work on this control. One changed unordered station threshold is necessary and sufficient in this class. This one threshold would add **16,737** comparable event pairs. The actual journal retains 3729. The previous fitted positions satisfy that journal by allowing unequal bearings. Nothing in this test requires a change to the receipt charts.

## Replay

Run from RER with Python assertions. The optional `OPH_V5_OBSERVATIONS` directory of the mounted campaign adds a full array digest and extraction check. The portable check validates the compact record against local manifests and reports. It cannot authenticate an arbitrary subarray without the originals.

~~~sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.diamonds.bearings
d=model/candidate_laws/reciprocal_seam_v5/research/holography/diamonds/bearings
.venv/bin/python -B -m "$pkg.control"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_bearings.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Bearings.lean")
~~~
