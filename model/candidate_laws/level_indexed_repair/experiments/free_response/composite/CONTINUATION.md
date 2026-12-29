# Can another meter follow the paid pair to the exits?

The [meeting](README.md) ends with two payments. X pays K and U.
U pays C, which pays L. K and L were vacant. Call them the catchers.
The sign stays behind. Could a different reader see it continue?

## 2a and 2b · Even two enlarged catchers lose the source reading

Hold the doors fixed and give the observers the full ordinary books
through clearance. Among the 55 ways to place two grants, **40 give
K and L exactly the same books as the pair from W**. This includes
28 neutral launches, seven with the pair's sign \(s\) and five with
the opposite sign. The result holds on each of the six Level 202
guides of level-indexed repair v0.1 in both receiving orders. The
final law remains open.

Include all working stations within the indicated number of contacts
of either catcher. Equality means the same names, directions and order
of payments at every reporter. Compare launches by how their grants
change the [three-valued meter](../../particle_identification/charge/README.md)
from the common cold opening.

| Radius | Launches matching W twice | Different changes that can still agree |
| ---: | ---: | --- |
| 0 | 40 | All three |
| 1 | 1 | Zero with either sign, in separate comparisons |
| 2 | 1 | Zero with \(-s\) |
| 3 | 1 | None on this slate |

At radius one the pair from W is identifiable. Yet W with U agrees
with U with V, tying \(-s\) to zero. W with X agrees with V with X,
tying zero to \(s\). Any function of the three changes that these
readers can always recover must be constant. The
[book comparison](sources.py) checks all the ties. This is a distinction
between recognizing one chosen preparation and measuring a property
across preparations.

The [settled classification](../../particle_identification/charge/neighbourhood/panels/README.md#1--why-three-answers-exhaust-the-class)
strengthens the result. Require a reading of settled holdings and
ready doors to survive **every** exterior grant followed by settlement,
for every settled preparation. Use the same Level 202 bond
33358346 to 33358363 and radius 94 for that exterior. The classification
makes each such reading a function of the three-valued meter. The
opening here is fixed and its three possible changes exhaust all
residues. Thus even a nonlinear protected reading in this class cannot
be recovered nontrivially from the radius-one books throughout the
55 launches. The radius 94 defines immunity. Radius one defines the
reporters. Detectors with retained histories as the property of
interest, fresh probes or different immunity conditions require
separate tests.

## 1 · What if both lanes have arbitrary additive prices?

Drop the exterior condition. Consider any sum of local holding and hand
readings in an abelian group, conserved on every ordinary half-service
under the [classification hypotheses](../../particle_identification/charge/CLASSIFICATION.md).
Each ticket transfers the recipient's stock coefficient from payer to
recipient. Denote the coefficients at W, U and so on by lower-case
letters. Allow both lanes to carry any coefficients.

On the joint W launch, require the entire change to lie within one
contact of X at the meeting and entirely at K and L after clearance.
All exterior changes must vanish individually. Then for some \(d\),

\[
\begin{aligned}
 u=v=a=b=c=\ell &= w+d,\\
 z=n=y=x &= w+2d,\\
 k &= w-d,\qquad 4d=0 .
\end{aligned}
\]

Here is the derivation directly from the tickets.

* The first comparison at V, A, B and C forces \(v=a=b=c=u\).
  The comparison at Z and N gives \(z=n=y\). Y never pays again,
  so clearance requires \(y=x\).
* W has two opening grants, one return and three issues. Its zero
  balance says \(3w=2u+x\). U pays W, X and C and receives three
  times. Its final balance says \(3u=w+x+c\). Thus \(x=2u-w\)
  and \(4(u-w)=0\).
* X receives twice and pays K and U, so \(2x=k+u\).
  C receives twice and pays U and L, so \(2c=u+\ell\).
  Substitution gives the stated prices.

Consequently, in any group where \(4d=0\) implies \(d=0\), **every
used price must agree**. This includes real readings and all finite
groups of odd order. On these tickets such a transferred reading can
only count paid units times a common price. It cannot give an additional
distinguishing sign. The calculation permits a local exception when
a nonzero difference vanishes on doubling or quadrupling. Extending
such prices to a conserved meter on the full sphere is a further
requirement.

The [independent check](continuation.py) builds the two sets of
equations from the recorded tickets, eliminates ten variables with
integer unit pivots and checks the remaining relation. It also checks
the local converse for the allowed differences and the actual ternary
meter's failure at the final cut. Run `python -IBS continuation.py`
and `python -IBS sources.py` here. The exclusions concern these paths,
readers and localization requirements. They leave open a collective
mode identified by a continuing field response.
