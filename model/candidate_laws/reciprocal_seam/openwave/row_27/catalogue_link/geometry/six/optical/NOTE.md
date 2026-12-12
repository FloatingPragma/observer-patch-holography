# A timing comparison with two independent directions

**The first arrival hides both directions. The next reading separates them.** Six exchange contacts on the powered assembly give a two-by-two response with determinant $361/324$, after removing independent launch and detector filters. Reversing every path gives its transpose. The comparison can detect a change in propagation. On this free instrument the stored work leaves the whole comparison unchanged.

[Calculation](read.py) · [Exact means and errors](readings.json) · [Independent advances](test_optical.py) · [Lean](Optical.lean) · [Six observer frames](../NOTE.md)

## What to compare on the powered cut

Use the [six-station preparation](../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/strain/scale/NOTE.md), with the same extra charges and all delivery signs. Change **which** contacts send and listen. Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to short names. These are simulated mean readings on archived contacts. The six contacts are two arrays of three antennas, distinct from the six timelike directions of the regional theorem.

| Index | Send array | Signed write | Receive array | Write on reversal |
|---|---|---:|---|---:|
| 0 | 1240 → 1572 | −4 | 1235 → 1232 | −4 |
| 1 | 1223 → 1221 | −1 | 1544 → 1220 | −3 |
| 2 | 1581 → 1578 | −3 | 1599 → 1596 | −1 |

On a new copy after the delivery, exchange one sender's stocks. Split the [two hands](../../rates/interval/NOTE.md) once and allow free comparisons. No sender or receiver touches a hand electrode or changes the enclosed charge. The two monitors keep their phase advances $-1/27,-1/36$ per paired local count. Use the same c3 correspondence of c6 records. The hands check the unit at the monitors. They do not establish a common proper time at all stations.

At counts one and two, read each receiver's signed electric mean minus its matched no-launch mean and divide by the write. Use separate assay copies. Repeat with senders and receivers exchanged. There is no instantaneous reflection assumption. Write $h_{ij}=Y_{ij}(2)/Y_{ij}(1)$, senders in rows. Form the four contrasts
$$
M_{ij}=h_{ij}-h_{i0}-h_{0j}+h_{00},\qquad i,j\in\{1,2\}.
$$
Any scalar linear time-invariant filter at an endpoint with first two taps $f\ne0,g$ changes the ratio by $g/f$. Keep the first two taps starting at each actual onset. Separate delays can also be removed this way. All such additions cancel in $M$, even with different transmit and receive responses. This requires the same local filter across a station's partners. A path-dependent change, including a change of spatial launch pattern, can survive.

## The measured contrast and its cause

For a unit exchange, the c2 electric response at distinct contacts is
$$
 Y(1)=-K/9,\qquad Y(2)=-3K/9+K^2/81,\qquad K=CA^{-1}C^\top .
$$
Only the specified off-diagonal entries are used. Each tap sees face 77339 of weight 19 with sign $+1$ and a private face with sign $-1$. The complete rows needed for $K^2$ are therefore available without filling the exterior. All nine normalized first outputs equal $-1/171$. In the second outputs the shared-face square is common and its cross terms depend on just one endpoint. The three private sender circulations have dot products $\mathrm{diag}(0,-1,-1)$ with the three private receiver circulations. Their weights are $(1,1,1)$ and $(1,2,2)$. Thus
$$
 M=\frac{19}{18}\begin{pmatrix}1&0\\0&1\end{pmatrix}.
$$
These two additional connections are outside the [one shared face](../../rates/contact/port/NOTE.md) that carries inside changes. Only sender 0 lies inside that cut. The two exterior sends test the instrument independently. Keeping a single common route eliminates both entries. Adding a path-specific unit change to $h_{12}$ produces $M_{12}=1$ in the control. Reversal follows from symmetry of $K$. All launches miss the confined oscillation and free linear propagation leaves each launch-minus-blank mean independent of the stored displacement. No assigned positions or angles enter this calculation.

### Is the effect peculiar to throwing away all later waits?

There is a finite certificate for a signed timing moment of the whole train. With $z=10^{-4}$ take the excess over the onset in the $z^n$-weighted mean count, divided by $z$. Equivalently put $F(z)=\sum_{k\ge0}Y(1+k)z^k/Y(1)$ and take $F'/F$. This is a signed moment, not a positive arrival probability or an elapsed flight time. Its mixed difference cancels the logarithmic derivatives of separate filters at every regular setting.

The [conserved quadratic bound](../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/strain/range/NOTE.md) gives $\|E_n\|\le\sqrt{3/2}$ for a unit impulse. Hence all coefficients have magnitude below 214. With $|h|\le4$, $t=214z^2/(1-z)$,
$$
 |F'/F-h|\le\frac{214z(2-z)/(1-z)^2+4(4z+t)}{1-4z-t}<0.046.
$$
An absolute error $1/25000$ per **subtracted and normalized** mean costs less than 0.035 on $h$. Thus each mixed entry costs less than $1/3$ in total and the determinant stays above $2/5$. This resolution requirement concerns the original instrument, before any extra filtering. No trial bank is assumed.

## What would convert an optical survey to the area needed by the theorem?

Here is a conditional route in a **static** weak region. It explains why the two independent responses above are useful and why rank alone does not calibrate an angle.

1. Time a reversible direct ray between small arrays on one smooth branch. Use half the prompt round trip in one central clock unit. Compare rates first so different times have the same unit. A mixed derivative $H=\partial_x\partial_y T$ of travel time in the two pairs of transverse coordinates removes additive endpoint delays. The first derivative at launch is minus the transverse direction covector by stationarity of path length in the optical metric. Differencing at receiver displacements removes any fixed launch bias. With physical orthonormal aperture coordinates normal to the ray and the centre lapse normalized to one, $|\det H|$ is the solid angle at emission per **proper** transverse area at reception. This follows by differentiating the two direction components at normal incidence. For oblique planes correct both projection cosines. Small tilts from a normal blank enter only at second order.
2. At fixed optical radius $R$ take $s$ to be the fractional first variation of total **proper** area reconstructed by integrating $1/|\det H|$ over launch solid angle. In a matched experiment unknown constant area gains of the two arrays cancel in the ratio of determinants if both physical aperture areas stay fixed. Let $u$ be the angular mean fractional lapse change at that rim relative to the centre from intervals between identified marks. Keep the same clock reference for all radii.
3. To leading small-ball order the desired fractional area variation is
$$
 \boxed{\frac{\delta A|_V}{4\pi R^2}=\frac{3s-2u}{5}+o(R^2)}.
$$
To see this, let $b$ denote the fractional **optical** area slope at that radius. The physical spatial metric is lapse squared times the optical one, so $s=b+2u$. In a smooth ball about a flat blank both $b$ and the angular mean $u$ start at order $R^2$. The linear part of a lapse gradient averages to zero. Integrating with weight $r^2$ gives fractional proper volume slope $(3b+9u)/5$ since volume has three powers of lapse. Restoring volume subtracts two thirds of that slope from the area slope. The blank sphere is stationary for area at fixed volume, so first-order shape differences between optical and proper spheres cancel here. Equivalently $b=-R^2\delta\mathcal R_{\rm opt}/18$ and $u=R^2\Delta\delta\log N/6$ give the [paper's](../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) sign $-R^2\delta\mathcal R_{\rm proper}/30$. Errors $e_s,e_u$ cost $(3e_s+2e_u)/5$ plus independent expansion, angular sampling, finite-array and ray errors. Lean checks the scalar steps. The optical interpretation and the remainder are analytic hypotheses.

**A finite-radius control matters.** Keep the optical geometry exactly flat. Multiply the spacetime metric by $\exp(2\lambda r^2(1-r^2/R^2))$. The centre and rim clocks, every optical time and every angle there agree at all $\lambda$. But the fractional fixed-volume area derivative at zero is $-12R^2/35$ from the interior volume change. This family depends on the particular radius. It illustrates the need for intermediate clock readings or a uniform bound on higher radial terms before using the leading formula.

### One more radius resolves that ambiguity through fourth order

At first order about the flat blank retain the radial dependence. Write $f(t)=s(R\sqrt t)+u(R\sqrt t)$ with $t=r^2/R^2$. The fractional volume variation at fixed optical radius is exactly the average of $f$ with probability weight $(3/2)\sqrt t\,dt$ on $[0,1]$. A proper shell has the measured proper area and one additional power of lapse in its radial thickness. Consequently
$$
 \frac{\delta A|_V}{4\pi R^2}
 =s(R)-\frac23\int_0^1 f(t)\,\frac32\sqrt t\,dt
 \ \simeq\ s(R)-\frac{7f(3/7)+3f(1)}{15}.
$$
The approximation is exact for every quadratic in $t$, including the invisible bump above, with **one extra survey at $R\sqrt{3/7}$**. The weights $7/10,3/10$ reproduce the first three moments $1,3/5,3/7$. If $|f'''|\le K$ in the variable $t$, the error is at most $16K/6615$. Indeed interpolate at $3/7$ with value and derivative and at 1 with value. The interpolation remainder is bounded by $K(t-3/7)^2(1-t)/6$. Integrating this bound with the factor $2/3$ gives the stated coefficient. No derivative measurement enters the quadrature. The independent bound on higher radial terms still matters. With the rim required and no constraint on the interior beyond these polynomials, the bump proves that one radius cannot suffice.

The contact experiment lacks a demonstrated direct-ray travel time, two surveyed proper apertures and a centre-to-rim clock map. Its first arrival has zero mixed difference and its nonzero signed moment comes from **later** paths. Substituting that moment for $T$ would manufacture a geometry. Neither reversal nor the determinant supplies the missing identification. The static conversion applies to a rest comparison. Applying it in boosted frames would also require reconstructing their own rest slices.

From RER with the adjacent Collider, use the mounted archive for the full replay or drop the full switch for the pinned sample.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_27/catalogue_link/geometry/six/optical
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B "$d/read.py" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Optical.lean")
~~~
