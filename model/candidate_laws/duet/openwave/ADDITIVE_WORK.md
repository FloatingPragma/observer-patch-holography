# Does the moving hand carry an extra conserved energy?

**A change that costs exactly the same can give a different work
answer.** In a transfer from 0 to 6, rotate the incoming single at
6 within a single score. The chance of moving and the payments are
unchanged. At 0 the chance of work answer zero changes from .133333
to .171918. Its next clock answer also changes.

There is a restriction on using this signal to weigh a moving body.
Suppose the total is a sum of readings at individual homes and edges,
with any linear quantum observable allowed on a hand. Require its
mean to be conserved for each kind and address of comparison. Within
this class, all such readings reduce to Duet's usual bill up to a
scale and quantities fixed at the opening. Even the measurable
orientation response above adds no independent kinetic term.

[Executable](additive_work.py) · [Receipt](additive_work.json)
· [Pair energy](PAIR_ENERGY.md) · [What the trail costs](COPY_WORK.md).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.additive_work
~~~

## 2a · Rotate the input at fixed probability of a transfer

Start with a single double or vacancy at 0 and all other loads
single. All reserves are 3.5 and all edges are blank. Give the
sign the upper ray $e_4$. At 6 use the score-one plane of the
triplet. Match a transfer on the **first question of both homes**,
keeping every work and phase answer. It consumes one ready tick at
each. Both parties pay half. The sign travels to 6. At 0 the single
arrives, passes through both meters and stays for the next question.

The single's turn on a transfer is $U$. On the score-one plane
take the row $v=(U_{01},U_{02})$. Compare its normalized conjugate
column with a unit vector in its kernel. Both have the same input
score, reserve and readiness. The ground probabilities after the
turn are $\|v\|^2=(2-\sqrt3)6/25$ and zero, respectively.
On the axial edge 0–1 the row vanishes. There use the two coordinate
directions as a control.

| Record at 0 | Maximum ground response | Zero ground response |
| --- | ---: | ---: |
| Transfer per opening, including setting and both ticks | .04209255 | .04209255 |
| Work answer zero given transfer | .17191802 | .13333333 |
| Phase answer 0 or 3 given transfer | .06430781 | 0 |
| Ready on the next question given transfer | .88379737 | .88249690 |

The last probability sums every work and phase answer on the move.
The receiver can compare its two consecutive questions directly.
Each of the two phase answers in the third row prepares half the
weight in the upper block. The other possible tags on these inputs
stay in the triplet. The expected upper weight therefore differs by
.03215390. The same signal appears for both signs, on 0–4 and in
the opposite direction on 6–0. Both axial preparations agree.
These are calculated probabilities for declared orientations.

## 1 · Which accounts does the comparison constrain?

For each home $i$ put $s_i=a_i-1$, the measured load relative to
single. Let $Q_i$ be its reserve in whole units. Consider every
account of the form

$$
E=\sum_i\operatorname{tr}\big(\rho_i H_i(s_i,Q_i)\big)
+\sum_{i<j\ {\rm adjacent}}V_{ij}(e_{ij}).
$$

Here $\rho_i$ represents the preparation or conditional hand
statistics, $H_i$ is any Hermitian matrix and each edge function
is arbitrary. The proof even allows local observables for which
we have no actual meter. Thus it also covers any subset that
observers can read.

Use the [ordinary instrument](../SPEC.md), including its sharp
readout of a new single. Require one account for all blank-edge
openings with independently chosen loads, product hands and
half-integral reserves above or at the floor, and their continuations.
For each given address and kind, average over the native settings
and every detector answer, including waits. Require the mean total
after this one question to equal the incoming total. Conservation
on every record implies this weaker requirement. A balance that
exchanges work with an external apparatus at a given address need
not obey it.

### Stable faces and quiet turns restrict the observables

On any blank face a question leaves the classical readings alone.
Summing its answers multiplies the coherence between two scores
with ready probabilities $p,q$ by a number of modulus at most
$\sqrt{pq}+\sqrt{(1-p)(1-q)}$. This is strictly below one for
different scores. Equal scores are unaffected. Vary just one hand
in product preparations. The change of each local observable must
be constant across inputs, and it vanishes on each score eigenray.
Thus $H_i$ commutes with the score and both filters.

Give adjacent homes equal loads. The accepted quiet turn has no
classical cost and no final meter. Subtract the unchanged comparison
with the same filters. Only the both-ready branch remains. Its
invertible filters can be cancelled on both sides of the operator
identity. For the given port let $U$ denote its positive turn and
write

$$
D(H)=\tfrac12(U^\dagger H U+U H U^\dagger)-H .
$$

Then $D(H_i)\otimes I+I\otimes D(H_j)=0$. Both changes have trace
zero, so each vanishes. The two conjugates have the same matrix
norm as $H$ in the Hilbert–Schmidt inner product. Their average
equals $H$ only if both equal $H$. This holds at every incident port.

At every L0 home the labels are 0, 1 and 5. Each turn has two
distinguished rank-one projectors, with different nontrivial
eigenvalues on the triplet T and doublet D. A commuting Hermitian
matrix has each of their rays as an eigenray. Within a block their
pairwise squared overlaps are nonzero. In T they equal
$((1+1/\sqrt5)/2)^2$, in D they equal $(1-1/\sqrt5)/2$.
Hence the three eigenvalues within each block coincide. The rays
span their blocks. Substitution of the [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
with $c=1/\sqrt5$ gives determinants of the sums
$(1-c)(3/10-c/2)>0$ in T and $3(1+c)/2>0$ in D.
It follows that $H_i$ has just two scalar values for each load
and reserve.

### Payments and sharp answers eliminate the remaining freedom

* Put the receiving neighbour at the floor. One direction can pay
  half a unit, the other cannot. Both settings and joint readiness
  have positive probability. Choose a pure block at each end. The
  decrement of the donor's scalar value must equal the increment
  at the receiver. The donor can have any load, block and available
  reserve. The receiver's load and block are independent. Reversing
  the roles and using connectivity gives one slope $\alpha$ in
  whole units for every home. The residual scalar values depend
  only on home, load and block.
* In the rotation test the incoming totals agree. Waits and the
  hold do not change the account. On moving, only the expected
  block weights on the new single differ. Therefore its two scalar
  values must be equal. A nonaxial port exists at every home.
  With the endpoint orientation chosen for that port the same
  comparison works everywhere.
* At a strict repair of opposite signs both become single. Choose
  either block independently for each input. All failures preserve
  the scalar account and both successful settings give the same
  ledger. Since the single values are now block independent,
  conservation forces both signed loads to have block-independent
  values as well.

The remaining home value is $\alpha Q_i+m_i(s_i)$, with the
constant per home subtracted so that $m_i(0)=0$.

### The edge bill and the opening offsets

Orient one edge from $i$ to $j$ with $i<j$, recording the gain at
$i$. From a blank edge let sign $s$ move from $i$ to $j$. Compare
that bill with a strict meeting of $s,-s$ at the same edge. Both
give $e=-s$. The odd event costs one reserve unit and the strict
event returns one. Failed questions and the odd hold again have
zero change. Subtracting gives

$$m_j(+1)+m_j(-1)=2\alpha.$$

Reversing the experiment covers the other endpoint. Thus
$m_i(s)=\alpha s^2+b_i s$. For an odd move with gain $f=\pm1$,
the measured reserve cost is $(e+f)^2-e^2$. Conservation gives

$$
V_{ij}(e+f)-V_{ij}(e)
=\alpha[(e+f)^2-e^2]-(b_i-b_j)f .
$$

Every outward unit increment of either sign is accessible. Send
one sign around a pentagon through the edge repeatedly, withholding
face repairs by matching only the required load offers. For any
finite number of circuits choose enough opening reserve for both
odd settings throughout. Every matched step has positive probability.
The sign returns to its starting home after each circuit. The next
crossing tests the next increment. This extension uses exact
arithmetic and openings with no common upper price bound.
Numerical probabilities can underflow at extreme prices.

By [the divergence identity](../candidate.py) the sum of the linear
edge terms cancels the change of $\sum b_i s_i$. Up to a constant,

$$
E=\alpha\left(\sum_i[Q_i+s_i^2]+\sum_{ij} e_{ij}^2\right)
+\sum_i b_i s_i^{\rm opening}.
$$

Conversely these accounts are conserved on every branch, including
face releases. If each edge cost must be even then all $b_i$ coincide.
The remaining freedom is proportional to signed excess. Even under
this additional condition a neutral release alone does not resolve
a shift between the individual sign assignments.

## 2b · Finite checks and limits

For each of 30 edges the checker reads four directed odd moves
from blank, two strict meetings and two further moves after one
circuit. The resulting 240 equations use one reserve coefficient,
40 signed home values and 120 edge values at $\pm1,\pm2$. Integer
elimination modulo 101 gives rank at least 140. The 21 independent
null vectors above are checked over the integers and give the
matching upper bound. Doubling the signed home cost breaks 60
bills. Keeping an offset at home 0 without compensating edges
breaks 24. Charging one extra unit on reaching $+2$ breaks 30.

This tests an additional *additive* energy attached to a hand
or edge. Motion could still be encoded in the allocation of
existing reserve, a correlation across observers, histories of
currents or apparatus work. A charge conserved only after averaging
over addresses is also outside the proof. Neither the scale
$\alpha$ nor a mechanical momentum is fixed here.

**OW-02, OW-03 and OW-30.** The [rest-energy comparison](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
needs an independent separation of field and body energy.
The [internal clock result](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
assumes a rest mass and frame. The next comparison needs a calibrated
recoil at fixed measured trail work on the same sign. The signal
in the first table alone cannot discharge that premise.
