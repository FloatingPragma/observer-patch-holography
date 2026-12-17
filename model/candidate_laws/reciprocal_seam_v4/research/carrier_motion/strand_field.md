# Signed transmission from one marked pair to another

**2a · The receiving pair reads a signed retarded moment using two source drives.** With B upper and C lower the same local electric reading gives \(+.1185193\) at AD, zero to \(10^{-10}\) at CE and \(-.3690995\) at DE. Turning the source to CB doubles the magnitude and reverses the sign. Reordering the receiving marks leaves the reading unchanged. Dropping the local echo reverses the prediction at AD.

[Calculation](strand_field.py) · [Receipt](strand_field.json) · [Tests](test_strand_field.py) · [Finite algebra](StrandField.lean) · [The earlier range comparison](drift_angle.md)

## What supplies the signal?

The [opening](opening.json) is Level 202 radius 3,000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Stop two independent [strict releases](BIRTH.md) after the unbooked visits, one for the source and one for the detector. Use the record at one stop on each copy. The archive supplies the mounted contacts. The continuation, independent stopped preparations and optical probes are calculated follow-ups.

The upper mark has zero net charge. At that mark the [two-ended incoming and outgoing electric reports](free_pair.json) in path orientation agree. Use their common value divided by three as the local drive \(J\). For upper and lower holders \(i,j\) indexed from 0 to 4 this gives \((i-4\mathbf1_{j<i})/3\) on all twenty reports. The source reads the adjacent flux directly. The lower tag supplies a unit reference with either sign. No orientation, table of ranges or source coordinates enter the receiving instrument. The common direction along the guide orients the electric reading.

The apparatus assumes linear retarded planar propagation, matched launch delays in a common unit, positive stable arm gains, transduction of the measured electric reading, and independent repeated probes at both pair stations. The fixed elementary apertures are the cumulative signed pilot vectors divided by two, as in [the ordered comparison](birth_surface_signs.json). Single-arm offsets enter only the evaluation of the planar pulse integrals. No displacement is booked, no two-birth material sector is inferred and no pulse emission by a lone unassisted birth is claimed.

## Fixed local measurements

Write \(a\) for a single squared arm delay and \(R_a(t)=\mathbf1_{t>\sqrt a}/\sqrt{t^2-a}\) for the normalized planar impulse. All elementary delays are below three. The two internal delays exceed a half. Supply one time weight for a desired function \(f\) of the arm square. Average the following over \(9\le b\le16\), with value zero for \(v\ge b\).

\[
 W_b(v)=f(b)/\sqrt{b-v}-\int_v^b f'(y)/\sqrt{y-v}\,dy .
\]

The integral of the average weight at \(v=t^2\) against \(2tR_a(t)\,dt/\pi\) gives \(f(a)\). Indeed substitution of \(v\) reduces each inner integral to \(\int_a^y ((v-a)(y-v))^{-1/2}dv=\pi\). Averaging bounds the endpoint singularity, and all input times are at most four. The local filters are \(1,v/9\) and, on each internal leg, \(\sqrt v/3\) extended constantly below \(1/4\). The computation evaluates the exact weighted means by quadrature after removing both radicals. The integration variables depend on the singular front in the simulation. The filter itself never uses that front.

Call the two internal echo readings divided by unit readings \(z_s,z_r\). These are measured by the two pairs separately. At either receiving mark the two incoming squares \(a,c\), gains \(g,h\), upper drive \(q\) and lower sign \(\pm1\) give

\[
 U_\pm=qg\pm h,\qquad V_\pm=(qga\pm hc)/9.
\]

Use products of means on independent copies. Divide the two differences \(U_+^2-U_-^2\) and \(U_+V_+-U_-V_-\) by the first difference at unit drive. The gain factor \(4gh\) cancels, leaving \(M(q)=q\) and \(N(q)=q(a+c)/18\). Average across the two receiving marks. With \(F\) the mean of the four cross-arm squares, the fixed reading is

\[
 \overline M(J)-9\overline N(J)+\tfrac92z_r\overline M(Jz_s)
 =J(1-F+\tfrac92z_sz_r)=J(1-D).
\]

Here \(D\) is the centre and positive half-separation square by the four-arm identity of [the turning-pair proof](drift_angle.md). This gives exactly \(4\pi J\int_0^3 t(1-t^2)G^{\rm ret}_3(t,\sqrt D)\,dt\), extended by continuity at coincidence. This comparison concerns the retarded moment. The raw timing of the two planar records can differ from \(\sqrt D\), and the observer also needs time to collect and compare them.

All 400 ordered settings agree with the separate colour ruler within \(2.51\,10^{-11}\) in the replay. Of these, 120 have disjoint holders, 72 of those with nonzero drive. Across all settings there are 160 zero drives and 240 nonzero drives. Omitting the local echo fails in all 240 live cases. With the original pilot retained, removing the lower reference during transmission gives zero throughout.

**What must be measured inside a pair?** On a second aperture calibration, put both centres at zero and take orthogonal half-vectors. For radii \(1/\sqrt2,\sqrt{3/2}\) or \(1/3,\sqrt{17}/3\), all four cross-arm squares are two. Even their complete histories for the same drives and gains coincide. The paired squares are \(2-\sqrt3\) and \(2-2\sqrt{17}/9\), on opposite sides of one. The fixed unit-drive moment reads above .73 and below −.08 in the [independent control](test_strand_field.py). Thus a reader limited to the cross-arm traces with unchanged inputs lacks information about the internal apertures. This example uses different geometries to test the instrument, separate from the five mounted settings.

## A second test using the held scalar response

Use \(f(v)=\exp(-xv/36)\) for \(x>0\). The normalized square difference at one mark with drive \(Jz_s^n\) times that at the other with unit drive gives \(Jz_s^n e^{-xF/9}\). Sum with detector weights \((xz_r/2)^n/n!\) and average both assignments. The result is \(Je^{-xD/9}\), a Gaussian retarded moment. The same local transducer is repeated, with no axial alignment. For a menu of distinct echo values the correction matrix \(\exp(xz_i z_j/2)\) has full rank. Its series is a positive Gram sum of monomial vectors and the first as many as the menu size are independent by Vandermonde. A fixed finite sum of separable station weights cannot supply that factor exactly on arbitrary menus.

Integrating against \(e^{-x}\,dx\) gives the independently calculated simultaneous turned kernel \(9J/(9+D)\). Use twenty Gauss–Laguerre nodes and powers 0 through 38. The quadrature error on the full exponential is at most \(1/\binom{40}{20}\). Indeed Hermite interpolation at the nodes with multiplicity two bounds the pointwise error by the squared monic node polynomial divided by \(40!\), since \(0\le D/9<1\). Its norm squared is \((20!)^2\) by integrating the Rodrigues formula by parts. The omitted exponential tail after attenuation is at most \((x/2)^{39}/39!\), whose positive quadrature sum is \(2^{-39}\). Reversing the unequal gains and lowering the angular integration order from 48 to 28 changes the answer by less than \(3.70\,10^{-12}\).

## Error and independent home checks

Assume absolute error \(\epsilon=10^{-8}\) per signed mean and normalized echo, with gains between one and two and the echoes clipped to \([0,1]\). Each product difference has error at most \(\tau=2\epsilon(8+\epsilon)\), each ratio at most \(\rho=2\tau/(4-\tau)\). The moment allowance is \(14.5\rho+9\epsilon\). For the integrated test the sums of the positive coefficients and of the coefficients times \(n\) are each at most two by polynomial exactness. The noise allowance is \(2(2\rho+\rho^2)+4\epsilon\), before series and quadrature errors. These are conditional resolution bounds. The replay uses rounded calculated means.

**2b · Independent predictions.** At home 1597171498 use [blind colour frequencies](birth_colour_signs.json) for the source, and at 1597171516 for the detector. The [stop order](birth_beat_signs.json) comes from separate timing copies. For the signed held matrix \(H\) predict \(\hat p H\hat q^\top\). The comparison uses independently drawn copies with the separate terminal count distributions and the transmitted response above. The two marginals are multiplied even for equal labels. These are calculated means, without a new batch of joint trials.

For either measured inverse \(R\) without the normalization column, the difference to a terminal count vector has form \(Ru+v\), where \(\|u\|_\infty\le2e,\|v\|_\infty\le e\) and \(e=8\,10^{-8}\), from the [earlier calibration](birth_track.py). For each first-order contribution with row \(m=\hat q H^\top\) or \(m=\hat p H\) allow \(e(2\|mR\|_1+\|m\|_1)\). Bound the mixed term by the product of the two vector error bounds \(e(2\sum|R_{ij}|+20)\) since the held matrix entries have magnitude at most one. Include the response allowance and \(10^{-10}\) for the held kernel. The largest total allowance is below .0000266. All 64 signed means agree within \(3.44\,10^{-7}\), with 23 positive and 41 negative. The unturned product misses 63, the echo-free variant 62 and the missing reference 64.

## Replay

From the research checkout run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.strand_field
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_strand_field.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/StrandField.lean")
```
