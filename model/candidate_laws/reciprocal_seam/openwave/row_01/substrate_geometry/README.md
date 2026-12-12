# Can a finite set of turns fix a continuous electric response?

[Balancing the drive](SUPPLIERS.md) · Two additional weak singles can balance the intermediate operations and return on each successful diagonal turn. This works for unequal splits too.

**Four private paths remove a phase ambiguity. They leave a choice of
electric direction.** Two observers can synthesize a phase of infinite
order from finite material commands. Even with the same parent phase,
four successful turns give them a choice of whole, quarter or half
shares. The electric comparison selects the whole setting using the
charge assigned at the write.

[Design](DESIGN.md) · [Finite circuit checks](verify.py) · [Proof of phase resolution](Phase.lean)

## What the observers can compare

Use fresh coherent copies of the [Level 202 contacts](../order_stabilizer/README.md).
At A (1569405423) and B (1569405422) the double and vacancy give the
two weak orders U,L. Keep both coins. B reports the partner label.
A and C (1569405421) use their enrolled contact as in the
[two-station comparison](../port_reference/routing/README.md). Split a
full exchange coherently between go and stay, apply the trial at C,
undo the split, then report where the occupied stock went. The moving
branch includes the actual link translation and its inverse. Use a
second preparation with the unsplit parent D. The orders of the
bookings specify the comparison, with no elapsed-time claim.

The turn programs, coherent control, pointer phases, erasure and
stationary field during the test are supplied apparatus. A success
is the pointer returning to its preparation. Every rate below is a
calculated probability conditional on success, with success rates
given separately. The original sharp contact records contain no such
coherent trials.

This calculation supplies the completed diagonal gates. Implementing
every intermediate weak rotation on a charged system would also require
accounting for the current exchanged with the drive. The pulse synthesis
alone cannot establish such a Gauss-preserving implementation.

### A phase with no exact repeat

At one port take the [registered positive pulse](../../../coupled/make_tables.py)
$U$ through $\pi/6$, including the weak determinant on D and identity on
vacancy. Prepare sixteen paths of equal amplitude, control the following
words and project onto the prepared path superposition. The success map is

$$
K=(9I+U^6+3U^3-3U^{-3})/16.
$$

The minus is a path sign. On pulse eigenvalues $1,e^{i\pi/6},e^{-i\pi/6}$
this gives $10/16,(8+6i)/16,(8-6i)/16$. Hence success is **25/64** on
every input. Conditioned on success the colour line takes
$z=(4+3i)/5$, the weak line and D take $\bar z$ and everything else
stays fixed. Colour and weak determinants cancel. Reversing every
pulse gives the inverse. Keeping a separate copy of each path reduces
success to 1/16. The checks cover all twelve ports on all seven stocks.

For $z=e^{it}$, let $a_n=2\,5^n\cos(nt)$. Then $a_0=2$, $a_1=8$ and
$a_{n+2}=8a_{n+1}-25a_n$. No positive index gives zero modulo five.
Thus $\cos(nt)=1$ is impossible for a nonzero integer $n$.
[Lean](Phase.lean) proves this and the two-angle consequence below.
The powers of this pulse are dense in its material circle. This is
a closure statement. A prescribed real angle need never be attained
at a finite number of commands.

**Which winding ambiguity disappears?** The [determinant twists](../port_quotient/LIFTS.md)
fix every original command, hence also every path in this synthesis.
Suppose a proposed action must agree both with performing the circuit
and with applying its determinant power $D$ to the successful gate.
On the double this requires $\bar z^D=\bar z$, hence $D=1$.
For example, $D=361$ predicts a relative return of about 0.842039
against the synthesized answer of one. This excludes that extension
through coherent control. Merely changing a generator upstream of the
old commands leaves the actual circuit results identical. The
[finite menu theorem](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L403-L435)
concerns products of commands. The successful sum of paths here is
an extra capability.

In fact this fixes **any continuous action agreeing on the enlarged
menu**, in the same frame and on the same stocks. The closed subgroup
of material gates already contains $SU(3)\times SU(2)$ by that theorem.
The kernel of the colour determinant on $G=S(U(3)\times U(2))$ is exactly
that subgroup. The new determinant powers are dense in the circle, and
the determinant image of a closed subgroup of the compact group $G$ is
closed. Thus the enlarged closure is all of $G$. A continuous group
homomorphism agreeing with the material representation on the generators
agrees on the closure by continuity. This also holds after quotient by
$SU(3)$ on the weak block. No assumption of injectivity was needed.

### A comparison in the product frame

Use the [two sign settings](../port_reference/CHART.md) calibrated
separately at 17 and 14 on Level 1. On the vacancy, U, L and D sector,
$J_L$ marks L and D by a minus sign. The opposite lift $J_U$ marks
U and D. On the replica, use three idle paths and one with $iJ_j$.
The map $(3I+iJ_j)/4$ succeeds with probability **5/8**, independently
of input. Relative to the blank it applies $(3-i)/(3+i)=\bar z$ to
the marked inputs. Call that gate $V_j$. This circuit is restricted
to these four stocks. It makes no assertion about the colour arm.

Run $V_U^aV_L^{4-a}$. On U,L,D the exponents of $\bar z$ are
$a,4-a,4$. Success on all four trials has probability **625/4096**.
For contrast, keeping every path label gives success 1/256, then
parent return 17/32 in the material comparison. The labels remove
interference between paths within each turn.

| U calls | Home after material turns on U, L, D | With the deployed link compensation on U, L, D |
|---:|---|---|
| 0 | 1, 49/625, 49/625 | 1, 1, 1 |
| 1 | 9/10, 81/250, 49/625 | 9/10, 9/10, 1 |
| 2 | 16/25, 16/25, 49/625 | 16/25, 16/25, 1 |
| 4 | 49/625, 1, 49/625 | 49/625, 49/625, 1 |

The [parent reference](../primitive_character/README.md) has an
outgoing change of 3 raw units. Apply a link phase of $4t$ per parent
on the same path. For a delivered share $s$ and material exponent
$4r$, the home probability is

$$
(1+\cos(4t(s-r)))/2.
$$

In the quarter writer, the second row returns perfectly and the first
gives 9/10 for both products. In the half writer the third row returns
perfectly. Neither modification changes any entry of the material
column. Each control uses complementary real transfers with the same
parent and the inverse exchange. Conjugating all phases leaves the
probabilities unchanged.

There is an exact implication for the first row. On another copy apply
$J_L$ and compensate the link at $\pi$ per parent. Perfect return implies
$s-r=2n$ for an integer $n$. The other perfect return then gives
$\cos(8nt)=1$, forcing $n=0$. This fixes either real share exactly
with no sign or range assumption. For example the split $(-6,7)$
passes both earlier settings, $\pi$ and $2\pi/3$. At $4t$ its two
weak return probabilities are each about 0.017315. The proof uses the same sharp
share, calibrated phases and coherent inverse on both preparations.
The first row's whole and quarter predictions are 1/10 apart. Errors
less than 1/20 separate these two alternatives. Arbitrary real shares
can be arbitrarily close. Finite precision cannot certify the exact
equalities.

## What remains independent of the apparatus?

Even inside one faithful material group, choosing the electric
subgroup is separate from representing the whole group faithfully.
For example $\operatorname{diag}(1,z)$ and
$\operatorname{diag}(z,z^3)$ each give an injective circle in the
weak block. Their powers permit the two four-call settings above,
with equal double phase and different product phases. Any common
scalar colour lift on the real angle parameter can compensate the
weak determinant. A full turn of that lift may close only modulo
colour. No change of the material representation is needed.

The [registered seam](../../../SPEC.md#electric-seams) assigns the
electric responses before the experiment. The finite proof gives
exact resolution on the paired instrument. It supplies no reason
for electrical transport to choose the first setting, or for a
physical seam phase to implement one particular primitive pulse
up to conjugation. This leaves the selection premise of OW-01 open.

## Check

The script verifies release 20261203-electric-seams-v1, run manifest
SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a,
the frame and compiler hashes, and the three input receipts. Matrix
checks use absolute tolerance $2\times10^{-12}$. The independent
recurrence uses exact rational arithmetic. From the research root run

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.substrate_geometry.verify
p=model/candidate_laws/reciprocal_seam/openwave/row_01/substrate_geometry
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Phase.lean")
~~~
