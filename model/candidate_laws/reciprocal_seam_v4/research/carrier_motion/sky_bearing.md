# Which way does a catalogued electric pulse travel?

**In both windows the earliest face changes and a conserved transfer select the same in-plane direction.** Two detectors at fixed centre and different separation also give a measurable third delay. The formula for that delay limits which sky directions it can describe.

[Signed source and windows](sky_signal.md) · [Stock calibration](sky_orient.md) · [New records](sky_bearing_tapes.json) · [Decoder](sky_bearing.py) · [Results](sky_bearing.json) · [Checks](test_sky_bearing.py) · [Finite identities](SkyBearing.lean)

## 2a · Arrival and transfer

Use release `20261203-electric-seams-v1`, run `level202-r13952`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The placements and original three-thirds writes come from the archive. The two receivers at each window, starting with the first endpoint, are as follows.

| Source | First endpoint | Next endpoint |
| --- | ---: | ---: |
| 1358954742 to 1358954748 | 1358954730 | 1358954733 |
| 3740017086 to 3740017087 | 3740017061 | 3740017069 |

All measurements after launch are simulated follow-ups. Take the same ten faces, fixed exterior, held charges and zero magnetic change as the original [four receivers](sky_signal_arms.json). Match four written comparisons per receiver to the four field updates. Keep a blank trial and a reversed trial. The electric reports on the original apertures agree exactly. There is no supplied physical duration per stop.

**Calibration before the pulse.** In separate trials compare a booked single transfer with parking the stock. Prepare a unit transfer on each seam. Signed sums of the six outgoing electric readings around each face measure the seam by face matrix $C$. After one write the initial transfer minus the new reading, multiplied by nine, gives the corresponding entry of $CC^\mathsf{T}$. This is a calibration apparatus on the finite patch. The [comparison of zero responses](compass_map.py) registers the neighbours’ opposite arms. The three incident faces are those opposite the three arms ordered by increasing peer number. The slots on the first end come from the [stock survey](sky_orient_tapes.json). All positions are computed without the launch readings.

Take one material comparison as unit length. Use the rank-three stock vectors $P_i$ with mutual product $-g=-1/\sqrt5$. Under reciprocal matching the face opposite arm $i$ has its six-corner mean at $S/2-P_i$ for $S=P_0+P_1+P_2$. For example its successive corners are $0,P_j,P_j-P_i,P_j-P_i+P_k,P_k-P_i,P_k$. Continue these regular triangles of centres by reflection. Every adjacency agrees with the independent unit transfers. In the resulting coordinates

$$
 r=S/2+\sum_i x_iP_i,\qquad x_0+x_1+x_2=-1.
$$

The coordinates, in units set by this rule, depend on the measured contacts and stock Gram matrix. Using these unit steps and centroids as physical baselines is a calibration hypothesis. Each centre lies at the same height in this chart.

**First change.** Record the local sum $b^t=-\sum_{q<t} C^\mathsf{T}E^q/3$ through each stop. These sums are the magnetic changes inferred from the electric records. In both windows the opposite faces first respond at $(2,2,3)$. The unique affine interpolation in the centre plane is $T=2-x_2$. It predicts five other stops. Two faces with $x_0=-2$ arrive one write late. This sector was identified by inspecting the responses. The spare comparisons are retrospective checks.

Writing $A=6I-C^\mathsf{T}C$, the face recurrence adds one adjacency factor $A/9$ at each new step of the leading front. A sole source face has unit first magnitude, so a face of graph distance $d$ has magnitude equal to its shortest path count divided by $9^d$ at stop $d+1$. At stop three the leading magnitudes include $1/81$ and $2/81$. A common translated waveform at equal gains fails even where the arrival times agree. Each first magnitude is at least $1/243$. Exact rational records need no sampling allowance. With a uniform additive error below $1/486$ in the inferred magnetic comparison, thresholding at $1/486$ preserves these face times. This does not bound clock, contact or link error.

**Independent check with the field transfer.** For a seam of incidences $+1,-1$ at faces $f,h$ the signed amount crossing from $f$ to $h$ is

$$
 J^t_{fh}=(E^t+E^{t-1})(b_f^t+b_h^t)/12.
$$

For each face add $b_f^t b_f^{t+1}/2$ to the sum of $(E^t)^2/4$ over incident seams, counting an exterior seam twice. The change of this quadratic comparison is exactly minus the outgoing transfer. The [test](test_sky_bearing.py) checks every balance at four writes on each trial, with total $9/2$ on either sign and zero on the blank. This gives no conversion to calorimetric energy.

At both ends in either window, exactly two transfers on the receiver triangle at stop two have size $1/2916$. Weighting the directed centre differences by these amounts gives a positive multiple of $P_0+P_1-2P_2$. This is the direction of the planar gradient $s$ measured from the arrivals. Its components against the arms are $(1,1,-2)/3$. Its norm is $.678716$ writes per material unit. Reversing the source flips the magnetic signs and preserves the transfer. The blank gives neither.

## 2b · Two ways a third delay arises

**Which reading did the holder time?** The first nonzero electric report at a holder, relative to the first endpoint, gives delays $(0,0,-1)$ at its three neighbours. The resulting three-component gradient predicts both further holders across the next endpoint. With $c=\sqrt{(1-2g)/3}$ and $n=S/(3c)$, it equals $s-n/(3c)$. The normal component is $-1.776901$. Compare instead each holder's mean of the first arrivals on its three incident faces. The same four holders give exactly $s$. The normal term depends on the detector. The [held comparison](sky_orient.md) along a physical baseline independent of the reporting link remains distinct.

**A pair at fixed centre.** Apply the [centre and extent rule](DESTINATIONS.md) to two face reports at common $p=x_0$, with $x_1-x_2=y\pm z$. Sort the endpoints. Matching by order minimizes the mean squared distance between two pairs and gives

$$
 D^2=\frac{1+g}{2}(3(\Delta p)^2+(\Delta y)^2+(\Delta z)^2).
$$

At each matched write compare $uv(u+v)$ for the two signed readings $u,v$. In these four writes its first nonzero value occurs exactly when the later report arrives. Reversal flips this signal. In the sector $p\ge-1$ the later stop is $(5+p+y+z)/2$. Four independent pairs determine this affine rule. Three further pairs agree. The eighth lies outside and arrives one stop late. The earlier stop has the opposite extent slope within the sector and the mean loses it.

A further comparison along $x_1=0$ holds the centre fixed. Take $x_0-x_2=\pm1$ or $\pm3$. Both pairs have positive separation. The first joint readings at stops three and four have magnitudes $1456/531441$ and $98908/129140163$ respectively. The earlier stop stays at two because the wider pair includes one face outside the affine sector.

## How much sky does that measure?

For a common orthonormal pair chart $X,Y,Z$, take one affine front $\tau+uX+vY$ at both endpoints $Y\pm Z$. The later time is $\tau+uX+vY+|v|Z$. Its unit gradient satisfies $n_Z=|n_Y|$. This occupies parts of two great circles. With representative directions on those circles and chord mesh at most $d$, the corresponding sky cells lie within two belts of combined area at most $8\pi d$. The [bounded response estimate](RECONSTRUCTION.md#which-maxwell-pulses-survive-refinement) then forces a vanishing smeared Maxwell response as $d$ tends to zero.

If the separation direction $e$ can rotate in the plane while keeping the same extent axis, an affine front with planar gradient $q$ has extent derivative $|q\cdot e|\le |q|$. The normalized gradient satisfies $|n_Z|\le1/\sqrt2$. This weaker restriction permits positive area but excludes both polar caps. A separately calibrated tilt of the extent axis would need a new analysis.

This restriction concerns the same planar front, common axes and a later-arrival rule. Neither the measured in-plane direction nor the extent slope identifies a bulk bearing in Theorem 20.3. Test a proposed independent delay by changing the separation at fixed centre and keeping both endpoint histories. A joint response with a gradient outside the two circles and an independently predicted spare arrival would distinguish it from this rule. A different angular calibration or endpoint law must supply its own comparisons.

## Replay

From the research checkout run the following.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_bearing_tapes.py --rer . --verify
.venv/bin/python -B -m "$m.sky_bearing" | cmp - "$d/sky_bearing.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_bearing.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SkyBearing.lean")
~~~
