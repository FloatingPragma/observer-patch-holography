# Can a drive balance every intermediate turn?

**Yes, with two supplied weak singles and a controlled operation. The
construction works for every split.** It answers the intermediate-current
question in the [coherent turn comparison](README.md). It supplies an
apparatus, without claiming that repair or a booking provides it.

## Test and controls

On a fresh preparation let A be the station applying the turn. Give
neighbours B and C the sharp labels L and U and give each a link to A.
The [two contacts](../order_stabilizer/README.md) at 1569405423 illustrate
the wiring. This changes the neighbours' preparation. Those archived
stocks do not simultaneously serve as suppliers, partner and receiver.
Compare the two supplier labels and each outward link before and after
the successful turn. Require exact restoration for every final turn
diagonal in U,L. Check both signs, failure for an uncompensated flip
with unequal responses and failure of restoration for a final flip.
Keep the links coherent and park field evolution. Use a neutral path
pointer and project onto the specified success result.

[Exact check](suppliers.py) on the 15 matrix units of the four blocks
(vacancy, three colours, two weak singles, double), with no fitted
numbers or archive input. From this directory run
`python3 -B suppliers.py`.

## What global conservation can select

On all participating stocks, suppliers included, let $C$ count colours,
$W=N_U+N_L+2N_D$ and $K=N_L+N_D$. For a common colour response $c$,
vacancy zero, weak responses $u,l$ and additive double $u+l$,

$$
Q=cC+uW+(l-u)K.
$$

For every operation $T$ commuting with both counts $C,W$,

$$
[Q,T]=(l-u)[K,T].
$$

All unequal splits therefore admit the same globally charge-conserving
operations in this class. The material blocks, repair and full exchange
preserve both counts on their full support. A bare weak mixing turn
changes $K$. Imposing charge conservation on that isolated turn would
force **equal halves**. A driven detector need not be isolated.
[Inventory identity](../settled_exchange/INVENTORY.md) ·
[Registered operations](../../../SPEC.md#material-repair-and-booked-measurements)

## Balancing the links

Order B,C as $s_0=UU$, $s_1=LU$, $s_2=LL$. Apply the same two by two
weak matrix on each ordered pair

$$
(U,s_1),(L,s_0) \qquad\text{and}\qquad (U,s_2),(L,s_1).
$$

On other weak inputs do nothing. On the remaining data stocks use the
original blocks, suppliers unchanged. Every weak flip changes just one
supplier. Write each supplier's own change on its outward link, so A
receives the opposite sum. For $g=l-u$ an initial U flipping to L
leaves $s_0$ and link changes $(-g,0)$. An initial L flipping to U
leaves $s_2$ and changes $(0,g)$. Both suppliers' labels can distinguish
these cases even when $g=0$. The electric changes themselves depend on
the chosen response. For arbitrary real $g$ this assumes a link supporting
those translations. On discrete links require the shifts to be allowed.

Each pair is a copy of the original weak block. The shifts add to the
difference of final and initial supplier responses. Hence the lift
preserves products and adjoints. The code extends the vacancy block to
the four unused weak inputs so that the identity also lifts to the
identity. Physical turns fix vacancy. The check covers 28 material
inputs, 56 transitions, 15 adjoints and 225 products with symbolic
charge coefficients.

Coherent path preparation and projection give a linear sum of lifted
words. All paths contributing to the same matrix element have the
same final supplier and link record. Thus the selected success map is
the lift of the original success map. For example either successful
product sign $(3I+iJ_j)/4$ has squared norm $5/8$ on every unit input
in its four-stock domain. It is diagonal, so the suppliers and links
return exactly, including on superpositions. Four successes still
have probability $625/4096$. No reset is inferred for failures or a
general mixing output. Copying intermediate records or allowing a
field phase can change the interference.

This establishes **compatibility** with local charge balance. The
conditional three-station gates, suppliers, coherence and heralding
are granted. No native trigger, independent absolute calibration or
identity of the material turn with the electric write follows. A
direct read of the link during the turn would use the chosen shifts.
