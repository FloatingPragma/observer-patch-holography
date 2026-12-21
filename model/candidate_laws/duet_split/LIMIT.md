# Can changing only the transfer give a hand its own kinetic energy?

**The cancellation already rules out a separate additive hand energy.**
This holds even if the transfer between a sign and a single is redesigned.
It explains a limit of the [paid port experiment](README.md) on Duet Split.
The final law is open.

## 1 · What is allowed to change?

Use the L0 graph, registers, lottery and openings in
[Duet's mean conservation argument](../duet/quantum/CONSERVATION.md).
The law can change what happens to a sign meeting a single. Allow any
local instrument on that pair and its edge, including a change to the
price split. Keep all other comparisons, in particular the strict
meeting of a double and a vacancy. The first claim below needs no
further condition on the changed contact. Inputs at the blank opening
are arbitrary legal loads, half-integral reserves and independent
hand rays.

Consider an account with an arbitrary Hermitian table at each home
and an arbitrary charge for each signed writing,

$$
F=\sum_i \operatorname{tr}[\rho_i A_i(a_i,Q_i)]
 +\sum_{i<j} f_{ij}(e_{ij}),\qquad f_{ij}(0)=0 .
$$

Here $a$ is load, $Q$ is reserve in whole units and $\rho$ describes
the hand. Require conservation in conditional mean on the **full**
next lottery, including waits. Requiring balance at every individual
contact would be stronger.

**Claim.** Already on all blank openings this requirement forces
$A_i(a,Q)=(cQ+h_{ia})I$. It prices neither hand orientation nor
triplet versus doublet separately. No assumption that the moving
price is carried intact is necessary.

### Proof using just uniform openings and strict meetings

1. On a sphere of equal loads $a$, the changed contact never occurs.
   Step 1 of the [uniform-load proof](../duet/quantum/CONSERVATION.md)
   applies unchanged. At a maximum for fixed total reserve, waits
   preserve each maximizing space, then quiet turns on the three
   incident ports preserve it. These turns act irreducibly in each
   block. Reserve transfers connect all allocations. Applying the
   argument also to the cross terms leaves two scalars at each home,
   $c_a Q+h_{iaB}$ for blocks $B=T,D$. The slopes can still depend
   on load. The tables are local, so the same form holds in a mixed
   opening.
2. On any blank contact $i,j$ put opposite signs. Fix all hands in
   definite blocks, keeping their rays fixed as the two prices vary
   independently above the floor. Apply a rectangular difference in
   $Q_i,Q_j$ to the total one-question drift. All contacts other
   than this pair drop out by locality. A face touching both is
   stable and its filters keep the blocks. The two directions of
   reserve exchange on the pair cancel in mean since both can pay
   and have equal weight.
3. Only the strict contribution remains. It has the form

   $$
   e^{-(Q_i+Q_j)/16}
   \big[(c_1-c_{a_i})Q_i+(c_1-c_{a_j})Q_j+L\big]\,R .
   $$

   Both outputs are singles. The prices swap and each gains half a
   unit. The resulting block weights, averaged over both settings
   and all detector responses, enter $L$. They are independent of
   price since the ready filters have only an overall price factor.
   The fixed positive $R$ includes the proposal and both ray factors.
   The rectangular difference is zero for every pair of price
   increments. Send both higher prices to infinity through the
   allowed half units. Three terms tend to zero. The fourth must
   vanish for **every** pair of starting prices. Thus $c_0=c_1=c_2$
   and $L=0$ separately for every choice of input rays.
4. Every home has a port 1 contact. On that contact fix the input
   at $i$ to a triplet ray. Switch the input at $j$ between $e_0$
   and $e_1$ in the score basis. Both are in the triplet. The
   strict sign acts trivially. The port 1 turn fixes $e_0$ and
   preserves the excited triplet plane under either setting. After
   exchange the work detector at $i$ preserves these subspaces.
   Its phase analyser gives tags 0 or 3 for the ground ray, each
   carrying doublet weight $1/2$. For the excited plane the weight
   is zero. The output at $j$ is unchanged. Subtract the **two
   zero values of $L$**, allowing different probabilities of
   readiness. This gives $(h_{i1D}-h_{i1T})/2=0$. Reversing the
   roles covers both endpoints. The [operator check](test_split.py)
   sums all successful work and phase branches on these ten
   contacts, both orientations and both settings.
5. The singles now have no block dependence. Vary one signed input
   at a time between blocks. Neither output value changes. The same
   strict identity equates the two constants of each sign at every
   home. This proves the claim.

The argument distinguishes two possible changes. A different strict
instrument that preserves the block label would remove the
half-versus-zero comparison. To price the ground and excited rays
**within the triplet** differently one must also evade step 1.
That requires changing the uniform-load dynamics, restricting the
opening class or going beyond these additive tables. The travelling
phase in the experiment lies entirely in that triplet.

## 1 · What this forces on Duet Split

For this particular candidate one can finish the classification
on all continuations. Write $s_i=a_i-1$, let $D$ be the signed
incidence matrix and set $b=s-De$. The entire class is

$$
F=C+c\left[\sum_i (Q_i+s_i^2)+\sum_{i<j}e_{ij}^2\right]+d\cdot b .
$$

Indeed every split conserves the total bill and $b$ on each branch.
For necessity use the same price difference on a blank sign–single
pair, with both prices at least four. All three splits are funded.
After the first claim the mean change on moving is independent of
the split. Holds have zero change. The same vanishing argument now
isolates the moving branch. Subtract the single constants and denote
the remaining home values for positive and negative signs by $u_i,v_i$.
Moving a double from $i$ to $j$ or a vacancy from $j$ to $i$ writes
$-1$ for $i<j$. Thus
$f_{ij}(-1)=c+u_i-u_j=c+v_j-v_i$.
The strict comparison gives $u_i+v_j=c+f_{ij}(-1)$.
Hence $u_i+v_i=2c$. Set $d_i=u_i-c$ and reverse directions to get
the other edge value.

For larger writings use the pentagon walk of
[step 5](../duet/quantum/CONSERVATION.md). For any finite prefix
choose enough reserve to fund every split. On each passage keep a
joint outcome of the split and detectors with nonzero probability. Its
conditional probability given both approvals is independent of price, since the
question used both ready filters. The new reserve vector is still a
permutation of the opening vector plus fixed shifts. Arbitrarily
large independent increases preserve the prefix. After subtracting
the displayed account only edge functions remain. The next drift
has distinct monomials in $e^{-Q_i/16}$ for the two-home and
five-home actions. Varying each price independently isolates the
coefficient of the next crossing. Every split on a move produces
the same writing. Its positive coefficient forces the residual edge
cost to agree at successive integers in both directions.

## 2b · Can changing transfers alone give a gravitational clock shift?

There is a second obstruction on the same family. Take any settled
all-single record with stable faces and product hands. Compare it
with a blank opening on singles at exactly the same reserves and
with the same hand preparations. This alternative is allowed in
the opening class. Keep signed edge readings, earlier records and
any controller using them out of the **prediction targets and
the choice of probe**.

On either preparation every load question is quiet. A stable face
never releases, reserve offers depend only on local prices and the
same hand filters act in both cases. Applying the same next question
gives the same answer distribution and, on each answer, equal new
prices and conditional hands. The signed records remain different.
Induction gives identical joint distributions for all later neutral
questions, ticks, payments and round trips. An adaptive stopping rule
using those records preserves equality. The changed sign–single
contact is never invoked. The [neutral return experiment](../duet/openwave/echo/README.md)
exhibits two particular comparisons on ordinary Duet.

In particular, after every [paid launch](README.md) one unit of
work remains on 0–1. Its removal in this control changes the total
bill by one and changes none of those future neutral distributions.
The [check](test_split.py) constructs such an opening after an actual
strict comparison and tests all three subsequent question types.
This is a calculation with matched preparations. The earlier records
distinguish the two sources. No observer has to reconstruct a hand
ray to make the mathematical comparison.

This rules out a claim that the stored writing alone necessarily
shifts those clocks at fixed prices and hand preparation. It leaves
active probes crossing the writing, a changing source, a memory of
earlier measurements and a different response of neutral matter open.

## What remains measurable

A work collector can respond to the phase because existing reserve
moves. This theorem concerns an additional conserved total made of
single homes and edges. Energy in correlations, accounts depending
on past currents and a balance restricted to a particular ensemble
remain open. The result gives no independent momentum scale,
gravitational source or elapsed proper time.
