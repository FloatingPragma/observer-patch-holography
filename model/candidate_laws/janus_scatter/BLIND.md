# Can a panel always recover every opening sign?

**Janus Scatter · 2a · Observer measurements.** On the 20- and 80-home
screens, a panel can recover every opening second sign for **all**
preparations exactly when it includes at least one endpoint of every
contact. Such a set is a vertex cover. Two consecutive receipts then
suffice. If a contact has neither endpoint in the panel, even every
receipt can leave both signs on that contact undetermined.

The readers share the ordered contact chart and align their local receipt
indices. Each supplies just its decoded triple of **incoming** signs at
each selected receipt. The [decoder](reader.py) takes one addressed
sign from each neighbour's preceding word. It discloses no pulse,
verdict, route, forwarded opening or list of origins. The result concerns
this channel of the [law](law.py). The final law remains open.

## A contact can hide two bits

Let a hidden contact use slot $k$ at a home. Set the other incoming
signs $u_{k+1}=-1$ and $u_{k-1}=+1$, with indices modulo three.
The majority is then $u_k$. The [scatter](RETURNS.md) sends

$$
(v_k,v_{k+1},v_{k-1})=(u_k,+1,-1).
$$

Either value returns along the hidden contact. Its two other outputs
are identical in both cases. This defeats peeling a leaf off a hidden
tree, even one consisting of a single edge.

To sustain those inputs, start at each end on its outgoing slot $k-1$.
At every next home turn one slot forward from the arriving contact.
The two circuits visit disjoint sets of homes. The [finite check](test_blind.py)
verifies this for every directed choice on both screens. Put a negative
opening sign on every directed slot of these two circuits and positives
elsewhere. Allow arbitrary signs on the two hidden slots.

Away from the ends, each visited home receives one negative and turns
it forward. At either end the displayed identity continues the circuit.
Every other home remains positive. Thus each step swaps the two hidden
bits and preserves the entire background. All four openings give the
same readings outside the two ends. This ambiguity persists even if
the panel knows every other opening sign. For a control, fixing every
turn positive sends a negative hidden input out on slot $k+1$.

## Two receipts and the smallest panels

For a cover, every omitted home has three panel neighbours. Their
receipts at $r+1$ give its entire outgoing triple from entry $r$.
This triple has the same majority as its input, so rotating backwards
by that majority gives the missing triple at $r$. Together with the
panel's readings at $r$ this fixes the whole array. Undo the contact
exchange and the local rotations to reach the openings, or run them
forward to predict withheld signs. This applies to any consecutive
receipts, including the final pair. One receipt cannot suffice for a
proper subset since the unrestricted opening array maps bijectively
onto the full array at that receipt.

For $N$ homes let $I$ be the omitted set. No two members can be adjacent.
Of the $3N/2$ edges, exactly $3|I|$ meet $I$. Each pentagon requires
at least one of the remaining edges because alternating membership
cannot close an odd circuit. The twelve pentagons use any one edge at
most twice on 20 homes and once on 80. The panel must therefore contain
at least **12 of 20** or **44 of 80** homes. The check exhibits omitted
sets attaining both bounds. Two disjoint covers would force alternating
membership around a pentagon and are impossible.

**2b · Shared records.** The conclusion concerns matching contacts and
local entries. It gives no elapsed time. The obstruction allows success
on particular preparations and makes no claim about full journals.

Run the finite checks from the repository root.

~~~sh
python -m pytest -q model/candidate_laws/janus_scatter/test_blind.py
~~~
