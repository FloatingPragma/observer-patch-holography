# Can the existing area survey read this redistribution?

**2a → 2b.** The [enclosing experiment](ENCLOSING_PLAN.md) and the
[fixed-volume survey](../../research/holography/common/settled/scopes/HELD.md)
use v5 Holographic World fork 204, Level 202 job
`20261216-v5-r13952-02`, shot 0. The latter estimates incidence and an
angular area from independent recordings on its own preparations.
It varies one common scale. Even an arbitrary differentiable scalar
response cannot convey both changes in the enclosing experiment.

## Two independent changes

Use the D, B and blank frequencies after the frozen clock selection
in the [receipt](enclosing.json). Use both settings $t=\pm1/16$, with
the [same preparations, axis clocks and counts](../../research/holography/common/settled/scatter/REDISTRIBUTION.md).
The active fraction in the public register is $x=1/2+st$.
Its entropy in bits is $h_2(x)+x$, so the symmetric secant equals
the derivative $s$ exactly. Arrange the responses in rows by rim
and columns by transfer and loading.

| Rim | Transfer | Loading | Error per entry |
|---|---:|---:|---:|
| 3/4 | .182278 | .268817 | .01256 |
| 15/16 | .076783 | .618812 | .01148 |

The [check](area_reader.py) uses the unrounded counts. For each row
include the mean of the two worst clock weight errors, ticket rounding
and the entropy allowance $3(.67)(.00021)/(\ln 2\,|t|)$.
This uses the simultaneous sampling bound in [enclosing.py](enclosing.py)
with failure below $2.1\times10^{-8}$. It makes no independence
assumption between the two readers sharing offers.

Suppose area at each rim is some differentiable function of **one**
common number near the same reference. Even allowing separate fixed
gains at the rims, its two derivatives form an outer product by the
chain rule. For the proposed stationarity comparison the target in
each entry is $-\delta A|_V/(4\pi L^2)$ in these entropy units.
Write the table as $(a,b;c,d)$ with row errors $e,f$. The determinant
is at least
$$
 (a-e)(d-f)-(b+e)(c+f)>.0782.
$$
Allow an additional mismatch $u$ in each entry. Replacing each error
by its value plus $u$ lowers this bound by $u(a+b+c+d)$.
The determinant remains positive through $u=.0682$. Thus **one
entry must miss by more than .0682**. This applies to derivatives
of a common scalar response. Unrelated nonlinear finite secants need
not have rank one.

## A stronger control on the actual homogeneous family

In the [round survey](../../research/holography/common/settled/sky/STATIONARITY.md)
take the common scale $q$ with $q_0=1/2$. At each rim independently
hold $q^{3/2}B(\chi)$ fixed, where $B=\chi-\sin\chi\cos\chi$.
The normalized area $b=q\sin^2\chi$ has
$$
 \partial_q b=\Phi=\sin^2\chi-\tfrac32\cot\chi\,B.
$$
This is strictly increasing in $\chi$ on the interior hemisphere.
Indeed $\sin^2\chi\,\Phi'=3B/2-\sin^3\chi\cos\chi$ starts at
zero and has derivative $4\sin^4\chi$. At every common $q$, the
larger reference volume has larger $\chi$. Thus a positive finite
contraction from the same two values of $q$ must **grow** with
aperture wherever the two volumes are attainable. Transfer decreases
by more than .0814 even after errors. No common change of $q$ works.

As a control, using the pooled blank fraction as $q$ gives zero
transfer and loading secants .09865, .23772 and .39257 at the three
rims. These are calculated alternatives to the proposed identification.
The existing survey never measured that assignment on these two routes.
In particular its fixed-volume controller regulates its own homogeneous
family. To use a spatial response here, an independent comparison must
respond to the allocation as well as the total, for example by the
[two station intervals](../../research/holography/common/settled/scatter/CUTS.md)
with verified shell support. Reading back the ticket weights would
supply the target. Neither physical area nor a particular gravity
law follows from the register statistics alone.

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.openwave.row_26.area_reader
~~~
