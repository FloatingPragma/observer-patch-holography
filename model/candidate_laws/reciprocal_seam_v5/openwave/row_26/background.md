# Does a third aperture distinguish a uniform excess?

**2a · The available records.** Use the same [neutral experiment](ENCLOSING_PLAN.md)
on the eight homes of v5 World fork 204, Level 202 job
`20261216-v5-r13952-02`, shot zero. [The receipt](enclosing.json)
contains the manifest digest, route words, odd counts, clock calibrations
and public reports. The [check](background.py) uses those aggregate
simulated follow-ups only. The three cuts rule out a simple way to rescue
the changed loading reader, even allowing an unknown uniform term.

**2b · OW-19 and OW-28.** A third cut separates an arbitrary **compact**
variation from one uniform density coefficient. Other extended sources can
give exactly the same three readings. Interpreting them geometrically
requires a common spherical region, physical fixed-volume stationarity,
radius and entropy calibrations as in
[the spatial inversion](../../research/holography/common/settled/scatter/CUTS.md).
None follows from this inversion of report frequencies.

## A direct test for extended support

Put $z(r)=\sqrt{1-r^2}$, $R_i=(3/4,7/8,15/16)_i$, $z_i=z(R_i)$.
In the reference units of CUTS write the scaled area contraction as
$$
 Y_i=R_i C_i=\int [1-z_i/z(r)]_+\,dm(r).
$$
The bracket is truncated before integrating, even for signed changes.
Take $w=(z_2-z_3)/(z_1-z_3)$ and form $D=wY_1+(1-w)Y_3-Y_2$.
The weight of each unit shell in $D$ is
$$
 K(r)=
 \begin{cases}
 w(z_1/z(r)-1)&R_1<r\le R_2,\\
 (1-w)(1-z_3/z(r))&R_2<r<R_3,\\
 0&\text{otherwise.}
 \end{cases}
$$
It is strictly positive throughout the open annulus. Thus $D=0$
excludes **every one-sign excess** there. A compact change below the
inner cut can have either sign. On $[27/32,29/32]$ the weight exceeds
.10. Under nonnegative annular change, the loading clock counts then
bound the added mass coefficient in this narrower band by **.092**,
and the transfer counts by **.098**. These are upper bounds on a slope
in the calibration units. Signed redistribution in the annulus can be
invisible even at all three cuts, as the test shows.

## A uniform alternative to a compact source

Let $m(r)=m_{\rm compact}(r)+\lambda r^3$, with all compact variation
inside $R_1$. In $f=1-r^2-2\epsilon m(r)/r$ the uniform term has the
spatial signature of $a^2\delta\Lambda=6\lambda$ for fixed reference
scale $a$. The absolute cosmological term remains undetermined. With $M,Q$ the compact total and its
$1/z$ moment,
$$
 Y_i=M-z_iQ+\lambda B(R_i),\qquad
 B(r)=r^3-z(r)J(r),\quad J(r)=\tfrac32(\arcsin r-rz(r)).
$$
Indeed $J'=3r^2/z$. Also $d^2 B/dz^2=3r>0$, so three distinct cuts
uniquely identify these three coefficients. Two leave a free parameter.
At the enrolled apertures,
$$
 D=0.03128668816\,\lambda,\qquad
 I=\frac{z_1Y_3-z_3Y_1}{z_1-z_3}=M+0.67871726277\,\lambda .
$$

For each cut use its measured public nonblank slope in place of $C_i$.
The equality to the entropy slope in bits uses the symmetric
three-answer law $(p/2,p/2,1-p)$ with $p$ affine about $1/2$, so the
binary entropy term cancels. This sharpening is specific to that
calibrated family. The last column further assumes the independent odd
price reads the **compact term alone**, with no unpriced change or
background contribution to that meter.

| Change and reader | $\lambda$ from $D$ | $\lambda$ from $I$ and odd |
|---|---:|---:|
| Transfer, clock | [−.29479, .31176] | [−.04984, .04968] |
| Loading, clock | [−.31448, .29207] | [−.04944, .05007] |
| Loading, offset | [−.29134, .31521] | [.31883, .41834] |

The two intervals in the last row are disjoint. Each interval adds the
[simultaneous](test_enclosing.py) public active and calibration
half-widths. The last column also adds .01856 for the odd price.
Sharing the outer counts requires no independence for this check.
The sampling failure bound is below $2.1\,10^{-8}$ conditional on the
instrument. The result tests the changed receiver and the stated
source convention. It supplies no bound on geometric identification error.

## What three cuts miss

For $\lambda=1$, replace the uniform term in each successive interval
$(u,v)$ between $0,R_1,R_2,R_3$ by a positive shell of weight
$v^3-u^3$ at $z(r)=(v^3-u^3)/(J(v)-J(u))$. Monotonicity of $1/z$
places it strictly inside. The radii are .601274, .821278 and .909696.
All three $Y_i$ **and all three enclosed masses** agree. The same
construction works for any finite cut list. Smooth profiles supported
away from the stations work too. Take two narrow positive bumps bracketing
each shell and mix to match its $1/z$ mean.

With [the extra lapse condition](../row_27/exterior_clocks.md)
$N^2\propto f$ even the three proper clock ratios agree. A release at
just one station discriminates these two profiles. In the same units,
the additional outward areal acceleration slope is $(m/r)'$. After
subtracting the compact term it is $+2R_i$ for uniform density and
$-R_i$ between the concentrated shells. This control grants a particular
pressure law. It does not assert that ordinary matter has that law.
Another route would independently measure all three enclosed masses
and require density monotone on the annulus. If the two consecutive
means $\Delta m/\Delta(r^3)$ agree, monotonicity forces constant
density almost everywhere between the cuts.

A uniform vacuum-like stress can still be assigned to the cosmological
term or to the stress side of the same equation. OW-28 needs an
independent clock and distance inference of expansion or a calibrated
causal horizon. OW-19 needs the unfitted amount and profile of the
excess for an ordinary source and the corresponding motion and light
predictions. A response to the chosen loading supplies neither.

From RER run

```sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_26
.venv/bin/python -B -Werror "$d/background.py"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d/background.py" "$d/test_enclosing.py"
```
