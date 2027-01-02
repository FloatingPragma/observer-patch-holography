# What if 192 and 264 receipts give equal readings?

**2b · Conditional clock comparison.** In the [planned panel](CROSSED_PLAN.md)
write $(L,R,C,D)$ for receipts at 19, 40, 21 and 38. Work separately at
each priority. Assume a common positive function $H$ of count and rank at
most two for columns $(H(L),H(R),H(C),H(D))$. Fixed positive station
gains and a common scale per purchase preserve rank. The books measure
counts. This test asks which squared durations could describe them.

**Claim.** If $H(192)=H(264)=h$, then $H=h$ on 167 of the 170 counts.
Call these 167 the interior, excluding 72, 552 and 648. The
[finite checks](crossed_flat.py), run through [crossed.py](crossed.py),
use only the 1,327 pairs at total 1040 in the [books](crossed.json.gz).
Each $(L,R,C,D)$ occurs with $(R,L,D,C)$.

## Why equality spreads

**Independent first two rows.** Then $H(C)=pH(L)+qH(R)$ and reflection
interchanges the coefficients for $H(D)$. Put $k=p+q$.

* If $pq\ne0$, start $U=\{192,264\}$ with value $h$ and $V$ empty with
  target value $kh$. In $(L,R,C)$ any two memberships in $(U,U,V)$
  imply the third by the equation. When the sets intersect, $h>0$
  forces $k=1$, so merge them and continue. The two sets end equal to
  the interior.
* If $p=0$, $(L,R,C)=(120,216,216)$ forces $q=1$. Joining $R$ to $C$
  for each purchase connects 192 to the entire interior and 552.
* If $q=0$, $(156,396)$ and $(234,162)$ both give $C=324$, so
  $H(156)=H(234)$. At $(156,156)$ we have $C=234$, forcing $p=1$.
  Joining $L$ to $C$ connects 192 to the interior and 72.

**Dependent first two rows.** Positivity and a diagonal pair force
$H(L)=H(R)$. If $H(C)=H(D)$ throughout, the two sets of equality
edges together connect 192 to the interior and 648. Otherwise
$H(C)-H(D)$ is a nonzero antisymmetric row under reflection. The two
symmetric rows $H(L)$ and $H(C)+H(D)$ must therefore be proportional.
Their ratio is fixed by $(192,192,288,288)$ and the endpoint pair
$(192,288)$, giving $H(C)+H(D)=2H(L)$. Starting at 192, propagate
along $L,R$ and fill the last of $L,C,D$ whenever two have value $h$.
With $C=D$ a known $H(L)=h$ also fixes both. This reaches the interior.

## Exactly what remains

Set $(x,y,z)=(H(72),H(552),H(648))$. Only two columns involve these
counts. Subtract the constant column $h(1,1,1,1)$ to obtain
$v=(x-h,y-h,0,z-h)$ and $w=(y-h,x-h,z-h,0)$. There are exactly two
families among positive readings.

* $v=w$ means $x=y,\ z=h$. One additional direction suffices.
* Otherwise $v-w$ is a nonzero antisymmetric direction, so $v+w$ must
  be constant across its four entries. Equivalently $z=x+y-h$.
  This also suffices since both columns then lie in the span of the
  constant column and $v-w$.

Thus even exact rank two permits $x=y=2h,\ z=h$. These are algebraic
possibilities only.

**Three further purchases.** Extend the same function and rank bound
to $(72,240,171,297)$ in the original books and
$(240,72,297,171)$ and $(480,288,648,504)$ in the
[follow-up](crossed_extra.json.gz). Every other count here belongs
to the interior. Subtracting the constant column from the first two
gives $(x-h)$ times the first and second coordinate vectors, forcing
$x=h$ by rank. The third gives $(z-h)$ times the third coordinate
vector. If $z\ne h$, this and $v$ would be independent of each other
and the constant column, by their first and fourth entries. Thus
$z=h$, and either family forces $y=h$. On this extended panel any
nonconstant reading on the 170 counts therefore distinguishes 192
from 264.
