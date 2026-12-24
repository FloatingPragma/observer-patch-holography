# Can the wave correct one lost report about two wrong votes?

[Hinge](../README.md) · [Earlier detector and even-cycle counterexample](../REVERSALS.md)

**1, 2a and 2b · OPH-01 and OPH-18.** Fix the corner tree. The earlier reading of incident reversals loses information on an even cycle. Restrict the unknown opening to zero or two wrong votes at arbitrary corners. The tree then reverses the empty path or one simple path. Test if this restriction alone protects the **locations**. The final law remains open.

Two different paths in one tree can touch at just one corner or share one segment. There are at most three triangles with a side exclusive to each path. Losing one report could conceal a difference only if the sides on which the paths differ contain a closed dual cycle with at most one triangle lacking such a mixed pair. On a refined icosahedron such a cycle needs at least five triangles. Predict recovery on **every** tree, even if an unrestricted history is ambiguous.

* Use Level 0 with root 0 on pilot 14130262, and Level 1 with root 12 on pilot 14130263. The latter is the earlier six-cycle case. Use ordinary priority throughout.
* Settle the pilot by literal Hinge repair. Use its first deliveries for the settled signs. For every unordered pair of corners, reverse an opening path connecting them, preferring a direct side when available. Run the literal repair and free wave from each such opening and from the blank. Require the array replay to agree.
* Withhold the opening, writes, initial counts and final signs. Supply the incidence, tree and correspondence. At each home keep only the low two bits of a single incoming fourth word. Erase one named home in turn. Predict both endpoints or the blank without error, including when a matched control with more wrong votes has indistinguishable histories. Preserve collisions.
* For adjacent corners also compare the sign that each receiver reads from the first packet against the pilot. Predict that the settled sign table returns exactly for the tree sides alone. Compare this with an observer who infers the corrupted side and reconstructs the original signs after receipt. The repair itself is unchanged.
* Check the sharp limits by losing both reports next to a tree side and by repeating the unrestricted six-cycle ambiguity. Do not assign a physical charge or coherent qubit to this classical code.

## Stronger check with two late deliveries

Use [the same Hinge experiment](SYNDROME.md) with fresh pilots 14130264 and 14130265. At home $h$ take a single word at ordinal $16$ or $32$ according to address parity, then the three words at the next ordinal. Supply the ordinal class, the contacts and the tree. Withhold signs, launches and earlier words. Read two bits of the first word and four low bits of each following word. Test if that home can report its own count and its three neighbours' counts.

The fourth-power identity implies the sixteenth power is the identity modulo sixteen. Thus the next words should give the three counts even with unknown orientation. Each difference between messages should now be reported throughout the closed neighbourhood of at least two homes. With no triangular or quadrilateral cycles of homes this gives minimum distance six. Test every pair of messages, and recover every release with five known erasures and separately with two wrong reports and one further erasure. Require ties for the blank against a tree side with all six distinguishing reports removed or three exchanged.
