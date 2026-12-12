# How hard must the current push to keep the field still?

**Let the field advance once and omit the return on a copy.** The observers see work spread to neighbouring faces. Its second moment increases by exactly one third of the total work in squared pitch units. On a held copy the corrective current cancels the corresponding outward momentum on every seam. Its inward first moment is one unit of the stored work along **each** chart axis. This reveals pressure even though the readings at successive completed holds agree.

For a single central input the work is $7/2$, the change of the second moment is $7/6$ and the return contributes $-7/2$ along either axis. Missing one central return leaves $5/12$ outward on each. These predictions use the same preparation as the [two-disk weight](../weigh.py). No entropy or distant response enters the calibration.

[Exact comparison](pressure.py) · [Readings](readings.json) · [Controls](test_pressure.py) · [Finite identities](Ward.lean) · [Booked tours](../loop/program.py)

## Measure the work and momentum separately

Use the regular triangular chart, one c2 advance per paired comparison, $h=1/3$, $\kappa=18$, $c^2=1/6$. Write $H=C^\top C$, $E=Cz$ and choose the orientation of the seam between faces $i,j$ so that $e_{ij}=z_j-z_i$. Set $b_{ij}=x_j-x_i$ between their centres, of unit length. A prime means the free update
$$
 B'=B-hHz,\qquad z'=z+hB'.
$$

Compare fresh copies just before the field advance, just after it and after the booked return. Subtract a blank with the same stationary background. With opposite signs mixed equally the linear changes cancel. The expectation of each quadratic reading changes by the value on the displacement times the pulse probability, since c5 fluctuations are the same in the two displaced arms. Quote the slope per unit probability. The calculation uses the transverse increments. Fixed background charges do not contribute to this contrast. The signs need not be announced to the measuring stations.

Each face counts half of the neighbouring electric squares. Its share of the conserved local work is
$$
 w_i=\frac{B_i B'_i+\tfrac12\sum_{j\sim i}e_{ij}^2}{108}
 =\frac{(2/3)B_i^2+\tfrac12\sum_{j\sim i}(e_{ij}+B_i/3)^2}{108}.
$$
The second expression uses only squared quadratures on separate copies and specifies symmetric ordering in the first. A seam reader measures the vector
$$
 p_{ij}(B,e)=-b_{ij}(B_i+B_j)e_{ij}/54.
$$
Both owners get the same vector. Their summed magnetic flux commutes with the shared electric difference because its two incidence signs cancel. Quadrature and product readings are supplied detectors. Multiplying two means from the sign-hidden mixture would lose the signal.

There are two checks on the momentum units.

1. For arbitrary inputs the work going from $i$ to $j$ is
$$
 J_{ij}=-(B'_i+B'_j)(e_{ij}+e'_{ij})/648,\qquad
 w'_i-w_i=-\sum_{j\sim i}J_{ij}.
$$
Indeed $B''_i-B_i=\sum_j(e_{ij}+e'_{ij})/3$ and $e'_{ij}-e_{ij}=(B'_j-B'_i)/3$. Thus $b_{ij}J_{ij}=c^2[p_{ij}(B',e)+p_{ij}(B',e')]/2$.
2. Define $Dz_i=\sum_j b_{ij}(z_j-z_i)/3$. Summing the seam vectors once gives $-B^\top Dz/\kappa$. This is conserved separately by each free shear because each component of $D$ is skew and commutes with $H$. For a travelling wave of amplitude $A$ in $z$, the mean work per face is $A^2\sin^2\theta/(2h\kappa)$ and mean momentum is $A^2\sin\theta\,\nabla_k\lambda/(6h\kappa)$. Here $\lambda$ is the symbol of $H$ and $2\cos\theta=2-h^2\lambda$. Thus $c^2$ times momentum divided by work gives the independently measured group velocity $\nabla_k\theta$ at **every** nonzero wave number on the positive branch. The tests compare with frequency differences at three oblique wave numbers.

This uses the local quadratic work. The [logarithm of the free step](../../SUPPORT.md) gives a different, spatially nonlocal energy at finite pitch.

## Read the pressure

Start with $z=0$ and $B=3F$ for $F=Hf$. The release copy gives $B'=B$ and $z'=F$. Write $W=\sum_i w_i=\|F\|^2/12$. The resulting momentum, the work redistribution and its second moment about any fixed origin are
$$
 p'_{ij}=\tfrac23(w_i-w_j)b_{ij},\qquad
 w_i'=w_i+\sum_{j\sim i}(w_j-w_i)/18,\qquad
 \sum_i |x_i|^2(w_i'-w_i)=W/3.
$$
For the last identity, each face has six unit neighbours and their offsets sum to zero. No assumption about large distances or smooth fields enters. Further steps generally change the redistribution rule.

On the held copy the current $-CF$ changes momentum by $-p'_{ij}$. The [native bookings](../loop/program.py) restore the electric reading with the magnetic sample fixed. The work difference across the return is zero on the local conserved ledger. The bare electric square term by itself drops by $26/9$ on the single central input. The mixed term compensates it. Neither assigns a cost to the apparatus executing the bookings.

With $x_{ij}=(x_i+x_j)/2$, sum over undirected seams once. The six normals at a face obey $\sum b=0$ and $\sum b\otimes b=3I_2$. Consequently
$$
 \sum p'_{ij}=0,\qquad
 \boxed{\displaystyle \sum x_{ij}\otimes p'_{ij}=W I_2.}
$$
This pressure moment is independent of origin. Its trace $2W$ times $c^2$ gives the observed increase in the second moment. The holding impulse has exactly the opposite moment. The program checks the quadratic identities over all 703 independent input pairs on the 37-face support. The largest products are sums of fewer than 600 bounded integers with individual magnitudes below $10^6$, inside signed 64-bit range. The Lean file checks the single-seam balance and six-direction contractions.

An independent interpretation uses **virtual** work at fixed integrated flux. A unit-face magnetic term at relative area $A_i$ is $B_i^2/(108 A_i)$ when $B_i$ denotes the initial integrated flux. Moving the edge outward at normal speed $v$ changes $A_i$ by $2v/3$ and $A_j$ by $-2v/3$, since edge length divided by face area is $2/3$. The negative work derivative equals $p'_{ij}\cdot b_{ij}v$. This tests the area-weighted energy convention. The chart holds its areas fixed during both actual runs.

## What selects this pressure and what remains open?

Putting $-B_i Dz_i/\kappa$ at each face preserves the same total momentum and the same wave calibration. It gives a different first moment. Its trace divided by $2W$ is $1-F^\top H F/(6F^\top F)$, which is $-5/21$ for the central input. The independent second-moment reading distinguishes the two assignments. The shared seam product reproduces the local transport and the work spread for the stated equal split.

The experiment weighs the field's pressure on the two-dimensional chart. The currents are commissioned. Translating the cancelling impulse into a material support stress requires a measured closed momentum ledger for those actuators. If the complete localized apparatus obeys stationary momentum balance with no external traction, the integrated support stress must cancel the field stress by the same first-moment argument. Neither the apparatus energy nor a three-dimensional physical stress tensor is determined here. No spatial area change at fixed proper volume, free body motion or universal gravitational coupling is inferred.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.stress
d=${m//.//}
python3 -B -W error -m "$m.pressure" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Ward.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
