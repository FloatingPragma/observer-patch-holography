# One outside contact is sufficient

**A pair outside the source recovers the work variation and an exactly stationary information sum on the same 15-bit channel.** One matched field count after service, observers 1360241594 and 1360241595 read the electric contact between them. They need no voltage or transfer label to recover the work slope. The separate test of the history decoder uses the labels when scoring the predictions.

[Preparation](NOTE.md) · [Replay](one.py) · [Readings](one.json) · [Finite algebra](Budget.lean) · [Six-contact check](../blank/NOTE.md) · [Two-pilot calibration](../../../../row_27/catalogue_link/geometry/echo/NOTE.md)

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The contacts are archived. The preparations and comparisons are calculated. Use the three voltages and mixture of the [finite decoder](NOTE.md). Pair a single free field advance with each continuing local count. No pilot, marked stock or helper is active in flight.

## Why the coefficient is fixed

Add 1360240000 to these addresses. The opening is $1572\to1575$ with initial voltage $v$. Face 77458 returns by

$$
1575\to1573\to1594\to1595\to1592\to1572 .
$$

Let $z$ be the third return voltage. Write $a,c,d,f$ for the charges in thirds at the four intermediate sites and $\tau$ for the voltage from 1592 to 1544. This is the only enrolled side contact. The divergence equations at the four sites and zero initial circulation give
$$
 5z=B-v,\qquad B=a+2c-2d-f+\tau.
$$
On these three preparations $a=1$, $c=d=f=\tau=0$. The two boundary completions in the [source calculation](../../opening/NOTE.md) agree. The unit-area face step sends $-1/3$ to this contact when the opening transfers and zero otherwise. The [six-contact replay](../blank/outside.py) checks the sign. Retain every exit.

Let $M_i$ be the mean change of the squared electric reading on service versus parking at voltage $i$. Include the standing local voltage before squaring. The common blank variance cancels. On the conserved field quadratic the source change per service is
$$
 W_i=\frac{(v_i+3)^2-v_i^2}{72}
     =\frac54 M_i+\frac5{36}+\frac{B_i-1}{12},\qquad
 M_i=\frac{(z_i-1/3)^2-z_i^2}{2}.
$$
Thus at fixed service frequency and constant $B$, **$W'=\tfrac54(\mathbb E Y^2)'$** for the unbinned electric reading $Y$. Here primes are slopes divided by the active fraction. The calibrated mode clock has the same slope since its additional price is common. The work direction gives $7/204$ at the receiver and $35/816$ at the source. Reversing the direction reverses both. The independent zero-work direction gives zero. No strength has been fitted.

The control places the three colours at 1573, 1574 and 1594. Now $B=3$. Ignoring that placement would predict $-35/204$ units per service. The correction $1/6$ recovers the independently priced $-1/204$. The one-contact comparison applies only with the side term accounted for. At least one contact is necessary for a receiver with no source tags, since an empty record ties the two opposite slopes.

## Finite records

The receiver shifts before and after transfer are $(109,41)$, $(102,34)$ and $(88,20)$ in units of $1/204$. The [permutation proof](NOTE.md) applies unchanged with this receiver in place of the source contact. Write $S$ for its code entropy and $C$ for the mean uncertainty of the history given its code. With the same reference and active fraction,
$$
 S'+C'=0,\qquad
 \left|\frac{5s}{2} S'-W'\right|<0.0001 ,
$$
where $s$ is the receiver's neutral blank variance. The equality is exact. The error bound holds for each of the three specified directions.

Here $3<s<11$. The [lower bound](../blank/NOTE.md) uses the unit incident face. For the upper bound, both endpoints have degree two. Subtract the gradient of potentials $+1/3,-1/3$ at the endpoints and zero elsewhere from the unit seam. The remaining squared norm is $1/3$. Gradients make no contribution to the transverse variance, so $s\le9(2\sqrt3)/3<11$. The continuous dilution estimate uses the six shifts above. For the [binning bound](NOTE.md) use $|\mu|<1$ and $s>3$ so the same log-likelihood range applies. Even with $s=11$ the tail beyond 80 is below $2e^{-283}$ and the central score below 28 in absolute value. The wrapping allowance of $10^{-80}$ covers all six weights. Multiplication by $5s/2$ gives the work error in the receipt.

This identifies the response of an outside information reading to a field-work contrast on a specified aperture. An identification of the unresolved history with proper boundary capacity, fixed proper volume, and the full regional stress remains necessary for the Einstein implication.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.budget
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.one" | diff - "$d/one.json"
python3 -B -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Budget.lean")
~~~
