# Can both four-home responses lie in planes?

**2a → 2b · At least one spans three directions** for every common
positive projection of either public World lift. Either response alone
can be flattened without changing any of the seven opening counts.

Use the [prepared star](field_span.md) and the [conditional bend](field_extra.md)
on the same [Level 202 registration](../../cloud/receipts/level202-r13952/manifest.json).
The star supplies stocks, links and isolation. The bend requires fresh
starts passing its guard. The archived shot fails that guard. In each
sharp launch all four terminal positions have positive rates after one
list. We compare the **support of those two forecasts** using one shared
coordinate convention. A list counts each home's further local visits.

## What a receiver can invert

For receiver anchor $A$ and opening $x$ write $y=x-A$. The
[full comparison](../../research/holography/receivers/glue.json)
checks $|y_i|\le t$ for the receiver's own first count $t$, with
$\max_i y_i=t$ at each near receiver and $\min_i y_i=-t$ at each far
receiver. These are the [signed saturation conditions](../../research/holography/receivers/README.md#the-inside-out-map)
on both lifts. In total there are 1,069,414,080 receiver-origin pairs.

Fix $h=(1,a,b,c)$ with $a,b,c>0$. Display the last three entries of
$v=y-y_0h$, so $v_0=0$. Every upper bound on $y_i=v_i+y_0h_i$
gives an upper bound on $y_0$, and similarly for lower bounds. Hence

$$
y_0=\min_i (t-v_i)/h_i\quad\text{near},\qquad
y_0=\max_i (-t-v_i)/h_i\quad\text{far}.
$$

The receiver recovers $x$ and the other six counts. Changing receiver
translates the triples. This argument keeps the lift, ports and loads
fixed. It assumes no clock conversion or physical propagation speed.

## Exact rank and controls

Add 1,597,150,000 to the names. Relative to observer 0 (1118) both
lifts give the same four vectors in order 1113, 1106, 1119, 785.

$$
(1,1,1,-1),\quad(1,-1,1,1),\quad(1,1,-1,1),\quad(0,0,2,2).
$$

For three lifted differences $D$ as rows, the projected determinant
is $\det[h;D]$ by subtracting each first entry times the top row.
Using star order 1118, 1113, 1106, 1119 and bend order 785, 1106, 1118, 1119,
each relative to its first home, gives

$$
d_{\rm star}=4(1-a-b-c),\qquad d_{\rm bend}=4(1+a+b-c).
$$

Thus $d_{\rm bend}-d_{\rm star}=8(a+b)>0$. The official choices
$(a,b,c)=(1,1,1),(1,2,1)$ give magnitudes 8 and 12 on both panels.
Two **additional controls outside the official views** keep all four
positions distinct in each panel. With $(1,1,3)$ the bend satisfies
$Z=X+Y$ about observer 0. With $(1/3,1/3,1/3)$ the star satisfies
$X+Y+Z=0$.

The four lifted vectors themselves have determinant 16. Thus under
**any** one rank-three linear map their pooled images span three
dimensions. For a general map this gives neither individual rank
nor count recovery. The comparison does not cover arbitrary changes
of lift or different projections for the two preparations. It provides
no independently calibrated lengths, steering axes or particle trajectory.

[Exact checks](test_field_planes.py) use both lifts, all seven receivers
and the registered openings. From the repository root run

~~~sh
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v5.openwave.row_04.test_field_planes
~~~
