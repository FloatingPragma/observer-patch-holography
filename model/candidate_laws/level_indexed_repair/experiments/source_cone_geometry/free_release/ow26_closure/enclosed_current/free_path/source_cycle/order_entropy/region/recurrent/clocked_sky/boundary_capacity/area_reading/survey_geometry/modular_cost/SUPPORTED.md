# Which preparations let a signed turn survive deletion?

**2a and 2b.** Use one common probability distribution on the 54 recurrent openings in [the omission runs](omission.json.gz). In each ordered list of distinct buyers from $0,33,7,65$, compare the retained reports with the experiment that omits the other grants. Use single cleared grants, with no restoring payments. A report here is the [accumulated signed turn](PATHS.md), including zero.

**Exactly nine preparations generate every passing distribution by mixing.** Six use a single opening and always show zero turns. Three more each need four equally likely openings and show both signs. The same nine generate all passing distributions for work together with terminal home, even for the entire path of issuing homes without door numbers.

A new comparison distinguishes these preparations. On a leaf grant, ask only whether the final payment used the **second** collector outlet at its issuing leaf. Compare that grant alone and after a grant at 0. For at least one of the three leaf buyers the probability of a second outlet must rise by **at least 1/6** if signed turns pass deletion. No choice of the common preparation can preserve both tests.

## A short list of conditions

Write $O=0$ and $(A,B,C)=(33,7,65)$ in the centre's cyclic order. Rotate these letters together in every assertion. Write $A_{xyz}$ for an opening with next destination $A$ at the centre and next doors $x,y,z$ at $A,B,C$ in that order. At a leaf use 0 for the door to the centre, 1 for the first collector outlet after it and 2 for the second. Thus $C_{102}$ lists the doors at $C,A,B$. Recurrence excludes $z=1$, leaving 18 choices per initial spoke.

The nine preparations are the three rotations of each of the following.

* A point mass at $A_{112}$.
* A point mass at $A_{122}$.
* The uniform law on $A_{012}, C_{102}, B_{110}, A_{212}$. Call this law $U_A$.

**Necessity.** Take only the order $A,O,B$ and its rotations. Compare the two retained signed turns after deleting the indicated buyer. The last column gives probability with the report erased minus probability with its grant omitted. An opening denotes its probability. After each row discard the openings forced to zero by that row in all three rotations.

| Delete | Retained turns | Difference on remaining support |
|---|---|---|
| $O$ | $(1,-1)$ | $B_{210}+B_{220}$ |
| $O$ | $(-1,0)$ | $C_{100}+C_{200}$ |
| $A$ | $(0,-1)$ | $-C_{120}$ |
| $A$ | $(1,2)$ | $-A_{020}$ |
| $A$ | $(0,2)$ | $-B_{202}$ |
| $A$ | $(0,1)$ | $A_{022}+C_{002}$ |
| $A$ | $(1,1)$ | $A_{222}$ |
| $A$ | $(2,0)$ | $A_{000}$ |
| $O$ | $(0,2)$ | $-C_{010}$ |
| $A$ | $(1,0)$ | $A_{212}-A_{012}$ |
| $O$ | $(0,-1)$ | $C_{110}-A_{102}$ |
| $O$ | $(0,1)$ | $B_{212}-C_{110}$ |

[The reader](supported.py) computes each row directly from the archived signed books. The first nine rows remove 36 openings by nonnegativity. The final three equate the four weights in each quartet. Rotation only supplies further experiments. No rotational symmetry of the preparation is assumed.

**Sufficiency.** For a fixed buyer, work and terminal home determine the whole unnumbered path. The issues alternate between centre and leaf. Starting at the final leaf, read the destinations of successive centre issues backwards in reverse cyclic order. If the path began at a leaf, prepend that buyer. This also determines its signed turn.

For either point mass, $O$ always pays through $A$ in two issues. Each leaf collects directly in one. For $U_A$, buyers $B,C$ also always collect directly in one issue. The only order that matters for unnumbered reports is between $O$ and $A$. The entries below give their reports in **buyer order** $(O,A)$, with $4B$ meaning four issues ending at $B$.

| Opening | $O$ before $A$ | $A$ before $O$ |
|---|---|---|
| $A_{012}$ | $(4B,1A)$ | $(2B,3A)$ |
| $C_{102}$ | $(2C,3A)$ | $(2A,3C)$ |
| $B_{110}$ | $(2B,3C)$ | $(2C,3B)$ |
| $A_{212}$ | $(2A,3B)$ | $(4B,1A)$ |

These follow by advancing the doors. Each of $B,C$ that can receive a payment from the centre starts at its first outlet and can collect twice. Either column has the same two individual marginals. If only one of $O,A$ is purchased its reading is the one it gives when first. This proves every deletion, including multiple erasures.

The two columns also give exactly the same joint law for work and signed turns after aligning buyers. The signed pairs are $(1,0),(0,0),(0,-1),(0,1)$ with equal weights. But the joint law with terminal homes distinguishes the orders. The event $(2C,3A)$ has probability $1/4$ versus zero. It never occurs in the other eight preparations. Thus requiring a common law across orders for unnumbered paths leaves just the six point masses and their mixtures.

## A quantitative outlet test

Let $p$ be the probability of a positive turn from buyer $O$ alone. For leaf buyer $a$, let $d_a$ be its probability of a second outlet after $O$ minus that same probability alone. The observer needs only the outlet bit on the retained grant. Under either point mass above, $(d_A,d_B,d_C)=(1,0,0)$ and $p=0$. Under $U_A$ the vector is $(-1,2,1)/4$ and $p=1/4$. Consequently **every passing preparation** predicts
$$
 d_A+d_B+d_C=1-2p\ge 1/2 .
$$
One leaf therefore gives at least $1/6$. Equal mixing of the three quartets attains this bound at every leaf.

Run `python3 -IBS supported.py` here. It checks all 568 erasures on each vertex and the outlet and order contrasts. For work with terminal home the reader also verifies a shorter criterion. Just delete the middle buyer of $A,B,O$ and its two rotations. The integral equations have rank 45 modulo two, hence rank at least 45 over the reals. The nine independent passing measures already span the remaining nine dimensions, proving equivalence.
