# How often should an exit from H lead directly to I?

**About 6.29% at the reference** if the [individual class reports](class_screen.md)
give the areas of the connected regions on one spatial section. Disjoint small
geodesic balls predict zero direct crossings. This is a prospective geometry test.
The [nine-holder records](nested_screen.json) supply colour comparisons only.

## 2a · Prediction from the colours

Use the [repeated preparation and continuing clocks](nested_screen.md). At a matched
sweep boundary compare H 1549354375, G 1549354373 and I 1549354418 on fresh copies.
Write \(s,p,T\) for the unresolved Z of a single, an adjacent pair and the triple.
Assume \(\eta A=Z\) with a common positive coefficient for the six connected regions
and ordinary cell boundaries. The [overlap identity](overlap_cuts.md) then requires

\[
 f=\frac{A_{H:I}}{A_H}=\frac{2p-s-T}{2s},\qquad
 f(0)=\frac{\ln(27/16)}{12\ln 2}=.06290729 .
\]

Here H:I denotes the shared boundary. The [two-class coefficients](class_screen.json)
give \(f'(0)=-449\ln 3/(62720\cdot 2s)=-.00850982\) per dial unit.
The predicted high minus low change from \(-1/8\) to \(+1/8\) is **−.00212746**.
The analogous F to A change on F–B–A is **−.00332148**. Exits H to G have
constant fraction \(1-p/(2s)\). Absolute errors below .001 per arm would resolve
the first change if they cover all sampling and calibration errors. A derivative-only
stationarity claim by itself fixes neither the absolute ratio nor this finite change.

## 2b · Count every crossing on independently surveyed paths

Freeze regional membership by a ranging procedure independent of the colour score.
On the same three-dimensional Riemannian section draw a start uniformly by proper
volume in a region of volume V covering the entire length-ℓ neighbourhood of
the H boundary on **both** sides. Trace a unit-speed spatial geodesic for marked
proper length ℓ with an isotropic initial direction. Record the ordered region
changes. Include every exit and re-entry, and keep trials with no crossing.
Take the ratio of the mean number of H to I crossings to the mean number of all H
exits, including exits to the exterior.

For piecewise smooth interfaces with junctions of zero area, geodesic flow
preserves the position and direction measure \(dV\,d\Omega\) (Hamiltonian phase
volume on the unit speed shell). Backtracking any crossing to any earlier mark
along the segment lands inside the sampling region. At each mark the outward
flux per unit area is \(\int_0^1 u\,du/(2V)=1/(4V)\), with u the outward direction
cosine. Thus the mean count is **exactly** \(\ell A_{H:I}/(4V)\), and similarly
for all H exits. This ratio needs no short-length extrapolation. With the same
sampling region covering both lengths, doubling ℓ must double both means. Two equal
opposite faces of a periodic slab must give equal counts. A directional bias
with density \((1+u)/2\) changes the positive-face share to 5/6.

## If only the endpoints are recorded

Start uniformly **inside** H with isotropic directions and record the fraction ending in I among
those ending outside H. For disjoint balls of radii a and b, that fraction can
be positive even with zero common area. In flat space for \(0<\ell\le\min(a,b)\)
the sharp upper bound is

\[
 \frac{\ell[20ab-5(a+b)\ell+\ell^2]}{120(a+b)(a^2-\ell^2/12)} .
\]

For equal radii and \(\ell=.1a\) this is below .008. To check both flat space
and a static de Sitter section, use \(S(x)=x\) or \(L\sin(x/L)\), respectively.
For both choices keep \(0<\ell\le\min(a,b)\) and the full paths in the chart. On the sphere also require \(a+b+\ell<\pi L/2\). Write \(r=a+y\) for the endpoint
radius about the H centre. For \(0\le y\le\ell\) the unnormalized exit density
and maximal fraction of that shell inside I are

\[
 w(y)=4\pi S(r)\frac{S((\ell-y)/2)S(a-(\ell-y)/2)}{S(\ell)},\qquad
 h(y)=\frac{S(y/2)S(b-y/2)}{S(r)S(a+b)} .
\]

Reverse the segment at the endpoint. The cosine law gives the cap of directions
that start inside H, multiplied by shell area in w. The second cap is largest
at centre separation \(a+b\). A gap g replaces y by \((y-g)_+\) in the numerator
of h and adds g to the centre distance in its denominator until no hit is possible.
Both changes decrease the cap. Thus \(\int wh/\int w\) is sharp at tangency.
Integrating yields the flat expression above. On the sphere \(h\le\ell/(2S(a))\),
so independent marks certifying \(\ell\le .05S(a)\) give a finite **.025** upper
bound. Neither endpoint test supplies a finite lower bound from contact area alone.

The unprobed H,I marginal is fixed across this dial. No fixed reader of that
pair alone can see the predicted change. The lack of a scheduled H–I link
also supplies no spatial crossing count. These surveys require independent
membership, isotropy, coverage and proper distance marks. A positive contact
would still allow arbitrary partitions inside a ball or the flat prism in
[the overlap control](overlap_cuts.md). It would establish neither curvature
nor gravity. [Checks](test_interface_exits.py)
