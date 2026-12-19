# Which rests survive a change of layer order?

**1 · Recorded order.** Homes 0 and 79 compare both endpoints of
each [recorded appointment](../cycles/paths.py). Within one write
let $i\prec j$ mean that the contacts share a station and $i$ has
the earlier slot there. A legal layering respects all these strict
inequalities. Two contacts at one station cannot share a layer.
The layer numbers specify order only.

Every contact in the first occupied layer has no predecessor.
Conversely, given one legal layering, place any predecessor-free
contact alone first and move all other layers one step later.
Discard empty layers. No incoming constraint is broken. Thus the
first layer has zero transfers in **every** legal layering exactly
when all contacts with slot 0 at both ends have zero transfers.
Reverse the order for the last layer, using slot 2 at both ends.
This is [Rest.lean](Rest.lean), theorem **everyFirst**. The
argument permits any number of layers within a write.

## 2a · Two-sided waits

The [reader](read.py) tests the last layer before a cut and the
first after it. In the [straight segment description](../current/README.md)
each layer has positive duration. A signed transfer moves a carrier
along its assigned segment. Other carriers wait at their stations.
Each component of displacement is then a sum of transfers times
route coefficients, zero for unrelated contacts. When every transfer
in the layer vanishes, dividing by its duration gives zero velocity
relative to the comoving stations (**still**). The two-sided test
gives a whole waiting interval around each cut.

This interpretation aligns active writes of different origins, each
with reference interval $\pi/(6\log 3)$. It requires stations at rest
in the chosen frame, no unrecorded motion or impulse at the cut and
no overlap between writes. Slots alone cannot time a layer or exclude
internal motion. A zero net transfer could conceal compensating motion
in a different model.

## 2b · What the moving sector can pay

Use one stationary energy unit. No opposite loss keeps both counts
$n_\pm$ fixed. If kinetic energy vanishes at zero relative velocity,
both endpoints have particle energy $M=n_+m_++n_-m_-$ (**atRest**).
Neither the sign prices nor any intermediate speeds need to be fitted.

Take $W$ positive from particles to field. With net additional supply
$I$, pressure work $P$ and outward loss $F$, the proposed account is

$$
E_1-E_0=I-W-P-F.
$$

Equal endpoint energies imply $I=W+P+F\ge W$ if $P,F\ge0$
(**funding**). These signs require their own
[physical premises](../comoving/BALANCE.md). Supply can include a
decrease in a binding or storage energy excluded from $M$.

For [transfer-first and midpoint work](../cycles/METHOD.md) take
$W=(1-u)W_f+uW_m$ with the same $0\le u\le1$ throughout.
On the simultaneous event that both mean works exceed a lower
limit $D$, the mean additional supply is at least $D$ for **every**
such price (**mixture**, **panel**). This statement concerns the
[eligible intervals](PLAN.md). Use individual simultaneous limits
for a claim about one history. The mean argument allows neither
switching prices per transfer nor choosing a different mixture per
history. Which work convention describes physical exchange remains
open. The proof takes the detector limits as inputs.
