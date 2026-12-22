# Four marked homes distinguish a contact map from its mirror

**A comparison at 9 selects between two possible registrations of
the contact graph. The result predicts the held response to a question
at 5–15.** On one test the reader at 19 gives tag 4 with probability
.752427. The opposite local orientation predicts .527968. The
registration survives a change of sign of every probe, a permutation
of the three axis names and a reversal of the convention for ordering
the graph.

[Calculation and full tables](tetrahedron.py) · [Contact inference](forced.py)
· [Polarization calibration](../frames/AXES.md)
· [Archive](../frames/survey.json)

## 2b · Recover the cyclic orders

Start with the 30 undirected contacts [recovered at 5](README.md).
The inputs to the combinatorial calculation are neighbour lists,
without any port labels. The contact inference uses a complete set of
visits, stable names and the degree bound three. The polarization
tests below are separate preparations on the same L0 contact graph.

The checker lists every simple cycle of length five. There are 120
directed lists with a distinguished start, giving twelve pentagons.
Every edge lies in exactly two. Orient one pentagon, for example
0→1→2→3→4→0. Give the other pentagon at each edge the opposite
traversal of that edge. This reaches all twelve faces consistently.
On a passage $a\to b\to c$ the contact to $c$ follows the contact
to $a$ at $b$. This fixes one cyclic order of the three contacts at
each home. Changing the initial sense reverses **all** orders.

Every graph symmetry permutes the pentagons and so preserves all
orders or reverses all of them. The image of one directed edge and
the choice of sense determine the other images by propagation.
Every one of the 60 directed edges works as image in either sense.
Call these two classes proper and reversing. These terms refer to
the oriented contact sphere.

## 1 · A constraint on the possible readings

Test the hypothesis that the contacts admit three common hold types
with one of each at every home, the same type assigned at both ends
of an edge. For a fixed probe sign the three turn axes form one
ordered triple up to proper changes of frame. The
[calibration](../frames/AXES.md) measures the mutual cosines and the
axis correspondence on the tested transfers. The complete three-type
dictionary is a property of [Duet's settings](../../candidate.py).
The inference assumes its form and hides the assignment to edges.

Enumerate proper edge three-colourings by filling one unassigned
edge with each slot still possible at both ends. A slot already on
an incident edge cannot recur. Every complete assignment occurs
once. For each home take the parity of the three colours in cyclic
order. This is well defined since cyclic shifts are even. Exchanging
two colour names globally flips all parities. So does reversing every
cyclic order. Keep just the homes of the less common parity.

The [finite enumeration](tetrahedron.py) gives the following results.

* There are 60 colourings. Each has **16 homes of one parity and
  four of the other**. Each face has exactly one of the four.
  Their six mutual graph distances all equal three. We call the
  four a tetrahedron using these equal distances.
* There are ten possible tetrahedra. Each comes from six colourings,
  accounting precisely for the six permutations of colour names.
* For the four homes identified below, the 60 proper maps give five
  distinct images. The 60 reversing maps give the other five. Each
  family covers each home exactly once. The original four homes have
  twelve proper symmetries and no reversing symmetry.

Thus the marked graph is chiral. A rotation cannot superpose it on
its mirror, even if the names of the three colours are discarded.
This does not single out one origin or name the three axes.

## 2a · A local measurement of the parity

Use the [three-by-three polarization tables](../frames/AXES.md).
At each home form $B=2P(4)-1$ entry by entry from three preparation
columns and three analysis rows. Insert one approved hold on each
contact $j$ to give $B_j$. The turns in the readout coordinates are
$H_j=B_j B^{-1}$. Extract

$$
\cos\alpha_j=(\operatorname{tr}H_j-1)/2,\qquad
L_j=\frac{H_j-H_j^{-1}}{2\sin\alpha_j},\quad 0<\alpha_j<\pi .
$$

In orthonormal polarization coordinates $L_j$ is cross product
with a unit vector. In measured coordinates the matrices are
simultaneously similar to those generators. Hence for contacts
in the recovered cyclic order the local signed triple is

$$
\chi=-\operatorname{tr}(L_1L_2L_3),\qquad
c=-\tfrac12\operatorname{tr}(L_iL_j)=-1/\sqrt5\quad(i\ne j).
$$

The first trace is the scalar triple product with the indicated
minus sign applied to the trace. Its magnitude is the square root
of the Gram determinant, $\sqrt{1-3c^2+2c^3}=.470228202$.
Its sign is the local parity times a common sign. No comparison
of coordinate bases at different observers enters this trace.

For a double the **archived** tables give positive $\chi$ at 0,
1, 2, 3 and negative at 4. Using only these signs leaves two
possible tetrahedra, $\{4,5,11,18\}$ and $\{4,9,12,15\}$.
Each single face leaves one possibility in each family.

**New comparison at 9.** Use the same upper preparation. Start
a double at 9, a vacancy at 13 and singles elsewhere, all hands
$e_4$, reserves 8.5 and edges blank. For each column hold twice
at 9 with the chosen neighbour. Insert the test hold, or omit
it for the baseline. For each row hold three times with the
chosen neighbour. Use all three neighbours for each index. Move
the partner 13→18, then cancel at 9–18. Read tag 4 at 18. The
cyclic order at 9 is 2, 18, 19. The new tables give negative
$\chi$ at 9. The four predicted homes are **4, 9, 12, 15**.

## A prediction without using the test contact for calibration

Repeat at 5 with the partner again at 13. Bring it 13→14→19
and cancel at 5–19. Use columns with no initial holds, two holds
on 5–1, or two on 5–19. Use rows with no final holds, three
holds on 5–1, or three on 5–19. Read tag 4 at 19. This time
only insertions with 1 and 19 enter the calibration, along with
the baseline. No 5–15 question occurs in these calibration words.

The cyclic order at 5 is 1, 19, 15. Let $A,B'$ be the generators
for its first two contacts. Measure $c$ on those two. Since 5 is
outside the selected tetrahedron its triple has the same sign as
0. Use $\chi_0$ for its value. Resolving the third vector along
the first two and their cross product predicts the missing generator

$$
L_{15}=\frac{c}{1+c}(A+B')+
              \frac{\chi_0}{1-c^2}(AB'-B'A).
$$

The native angle is $\pi/6$ on the other settings. Form
$H_{15}=I+\sin(\pi/6)L_{15}+(1-\cos(\pi/6))L_{15}^2$.
The nine predictions are $(1+H_{15}B)/2$ entry by entry. Changing
only the inferred parity negates the commutator term and preserves
both local cosines. It is the local prediction from the other
tetrahedron permitted by the first face.

| No initial holds, three final holds with 1 | Predicted | Native | Other parity |
| --- | ---: | ---: | ---: |
| Double at 5 | .567255 | .567255 | .695598 |
| Vacancy at 5 | .752427 | .752427 | .527968 |

Reversing both opening signs in each experiment negates every
measured triple while preserving the selected four homes. The
checker verifies all eighteen held entries to $3\,10^{-10}$.
This is a numerical tolerance.

### Selection and scope

For the new tables keep the stated contacts on each participant's
list through its last named question. Require both ready, the
settings for the indicated hold or move, and the moving setting
at cancellation. Keep work label 3 and phase tag 4 on the newly
single home of each earlier move. Sum both terminal work labels
and the other phase tag. With upper inputs the filters and the
strict sign are scalar on the relevant blocks. The terminal hands
factor and the unused answers do not change this marginal.
On the displayed test the starting home counts five ready answers
through cancellation, and 19 counts two, arrival and cancellation.
These counts do not prescribe an order for disjoint offers.

The code reports a positive probability for one specified order
of proposals through terminal approval. Across the new panels
these lower bounds range from about $7\,10^{-25}$ to
$8\,10^{-8}$ per supplied opening. No sample precision is claimed.

**What is fixed.** The four homes provide a relative handedness
test for aligning copies of this contact graph. A common assignment
of internal control settings explains it. Allowing an independent
odd relabelling at every home would remove the shared parity
premise. The [bearing and transport comparisons](../frames/CHART.md)
still obstruct a direct interpretation of these axes as spatial
directions. No physical parity violation or absolute spatial
handedness follows.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.tetrahedron
~~~
