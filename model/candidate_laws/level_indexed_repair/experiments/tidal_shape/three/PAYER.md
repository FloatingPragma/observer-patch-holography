# Which payer produces the apparent mass at 2035?

**2a and 2b · Level-indexed repair v0.1.** Every selected echo
interval contains **one** receipt from the supposed moving target
on each side of the comparison. Two other payers produce the
entire shift. The four-window pattern persists on complete Levels
3, 4 and 5, and the Level 5 preparation transfers to larger
spheres by a local argument. Persistence across levels alone can
therefore keep a false identification alive. The final law is open.

## A check on the original books

The [earlier mass comparison](../../particle_identification/joint/coast_masses/README.md)
deliberately used a fixed link as a control. W = 2035 issues to
S = 2044. Use only replies while S receives exclusively from W
and spends the most recent receipt. The [frequency experiment](../../particle_identification/joint/frequency/README.md)
also has R = 2038 and a third neighbour T = 1940. Take the
original windows, with echo numbers starting at one. Each triple
counts receipts from R, S, T in that order at W, after the first
endpoint through the second.

| Coast label | Opening | Echoes | Between issues | Between replies |
|---|---|---|---|---|
| a | 11/2 | 2 to 3 | (3,1,1) | (3,1,2) |
| b | 10/2 | 3 to 4 | (2,1,1) | (1,1,1) |
| c | 11/0 | 2 to 3 | (3,1,2) | (3,1,1) |
| d | 10/2 | 2 to 3 | (1,1,1) | (1,1,2) |

W and S start with 55 and one. R starts with 55 on 11 and zero
on 10. The suffix sets S's first door. The [reader](payer.py)
checks the bilateral match for all three starting doors of W.
These windows come from distinct preparations, with overlapping
observations on 10/2. They cannot establish a single encounter.

## A family of exact false readings

Let $p,q,r$ be nonnegative receipt weights for R, S, T, fixed
throughout and with positive sum. For each row form the radar
slope (reply interval minus issue interval divided by their sum).
The four slopes in order are
$$
 a=\frac r{6p+2q+3r},\quad b=-\frac p{3p+2q+2r},
 \quad c=-a,\quad d=\frac r{2p+2q+3r}.
$$
Under the collinear elastic interpretation of the earlier
comparison, the incoming fast track reverses onto the slower
outgoing one. For any common slowness $h>\max(|a|,|b|,|c|,|d|)$
the assigned rapidities obey
$$
 \operatorname{atanh}(a/h)+\operatorname{atanh}(c/h)
 =\operatorname{atanh}(b/h)+\operatorname{atanh}(d/h).
$$
The left side vanishes. Thus $b=-d$, or
$(p-r)[2(p+r)+2q]=0$. Exactly the clocks with $p=r$ pass
this equality. If both vanish every slope vanishes. Otherwise
put $s=q/p$. The squared mass ratio inferred by momentum
balance in these symmetric reversals is
$$
 \frac{b^2(h^2-a^2)}{a^2(h^2-b^2)}
 =\frac{h^2(9+2s)^2-1}{h^2(5+2s)^2-1}.
$$
Equal prices and $h=1$ give the known $5/2$. Counting S alone
removes the entire signal. Requiring all four fixed-link slopes
to vanish forces $p=r=0$. Even the absolute rate of W's clock
would leave the identity of the coasts unproved. The [oblique
comparison](README.md) needs actual intersecting tracks and
additional directions.

## How far does the coincidence extend?

Run **python -IBS payer.py** here for the archived comparison.
Run **python -IB settled.py** in the native environment for the
[completion through settlement](settled.py). The latter uses the
three preparations and W's three doors on complete Levels 3 to 5
and on Level 202 collars of radii 12 and 13. Both orders traverse
each preparation. Each settles with identical journals across the
two traversal orders. The 25-service prefix is kept for comparison
only. The detector uses no service dates.

Use the [original hands](../../particle_identification/joint/frequency/acquire.py)
and ordinary ascending priority. Set other local stocks and marks
to zero. Any balancing deposits parked in the original experiment
at remote unused addresses stay silent if their homes receive no
payments. The complete small spheres here omit these deposits.
The digest below covers the level, preparation name, directed
doors, all nonempty compact books and collector count in canonical
JSON order for each of the 36 cases, counting the two agreeing
collars once.

~~~
10c1e69e59dda58a95c0bcd6caec372c9173f0dd911ba3efd24cc9713a11b179
~~~

* On Level 3 W and S keep their original prefixes. W's later
  book changes in each case. The collector takes three units
  with R funded and zero without it.
* Level 4 keeps the W and S books through settlement. With R
  funded the books at 1587 and 1729 change along with one
  physical neighbour each. Without it all books agree.
* At Level 5 all nonempty books, adjacent addresses and the
  zero loss agree with both 202 collars. The funded openings
  have 111 active writers and the others have 56.

For the last statement there is a direct extension check. Every
active Level 5 register lies below $2\times4^5$. For every side
the [neighbour recursion](../../../../../experiments/mamenas_visser_formation/reader.py)
returns the corresponding neighbour without consulting the root
table. The checker supplies an empty table so a consultation would
fail. Adding further leading subdivision digits cannot change any
of those calls. No used home or immediate neighbour falls on a
drain. Keep the same physical hand and priority choices there.
Start every other home empty, with no outside injection. Induction
over the alternating services now reproduces the local history.
An issue to a new home would already have produced another book
on Level 5. All remaining homes stay silent through settlement.
This proves transfer for this sparse preparation on every larger
sphere. The ordinary four-unit opening has other incoming traffic
and falls outside the proof.
