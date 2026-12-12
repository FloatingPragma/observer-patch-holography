# Does a common pulse fix which weak product is neutral?

**Design and choices before verification.** This is a structural check
on known formulas. Take A (1569405423) and C (1569405421) in the
[three-owner comparison](../port_phase/README.md).
On matched preparations compare the action of every signed port pulse
against idle on all five levels, the double and vacancy. Allow both
signed twelfth turns and individually selectable fifth turns. Compare
also the predicted sharp transfer into C after using a full double to
calibrate the unit. Keep the port weights fixed. Test trace-preserving
block shifts of 120 and 180 turns per full turn of the command, including
their integer multiples. Change a command or a shift as a failing control.
These are exact predictions with no new simulation inputs.

**A and C can agree on every material pulse and still infer different
electric transfers.** Even the trace of the generator, the connected
group and the charge of each colour can agree. A nonzero weak vector
fixed by the proposed electric turns would resolve the ambiguity.
There is also a sufficient group condition below.

## Same material action

Write $G=S(U(3)\times U(2))$ and let $\Pi_C,\Pi_W$ project on the two blocks.
The [compiled service](../../../coupled/make_tables.py#L17-L35) has
$H_p=P_p\oplus(-Q_p)$ with both projectors of rank one. Consider the
group homomorphism

$$
\Phi_m(A,B)=((\det A)^r A,(\det B)^s B),\qquad
r=120m,\quad s=180m,\quad D=1+3r=1+2s
$$

for integer $m$. It raises both determinants to power $D$, preserving
their product. Its derivative fixes both special unitary algebras and
multiplies the central line by $D\ne0$. The transformed generator
$H'_p=H_p+r\Pi_C-s\Pi_W$ has trace zero and spans the same algebra together
with the other eleven. The kernel has order $|D|$. Indeed for each
$z^D=1$ the unique kernel element with $\det A=z$ is
$(z^{-r}I_3,z^s I_2)$. The image is all of $G$ since the special
unitary factors are fixed and the determinant map is onto.

On the [material menus](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L403-L418)
$G_{12}$ and $G_{60}$ both determinants are sixtieth roots of unity.
The map is the identity there. This gives exact agreement of the
full matrices on every signed pulse and chart word, including their
action on the determinant double and vacancy. Any common reference
or adaptive program built solely from those actions agrees as well.
For comparison, $r=20,s=30$ preserves the double but reverses the weak
sign on a twelfth turn. One seventh of a turn distinguishes $m=1$
from zero. That setting lies outside both menus.

## Different electric predictions

Apply the [same analyzer weights](../../../experiments/neutral_current/q_projection.py#L26-L54)
$w_p=1/12-v_{p,z}/4$ using the unit weak frame. They sum to one.
Their combination of the declared generators is
$\operatorname{diag}(1/3,1/3,1/3,0,-1)$. In the alternative,
the double reads $-D$ before calibration. Normalize it to $-1$.
The resulting candidate for the electric current is

$$
D^{-1}\sum_p w_p H'_p
=\operatorname{diag}(1/3,1/3,1/3,-s/D,-(1+s)/D).
$$

| m | Colour | Product 4 | Product 5 | Double |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1/3 | 0 | −1 | −1 |
| 1 | 1/3 | −180/361 | −181/361 | −1 |
| 2 | 1/3 | −360/721 | −361/721 | −1 |

Thus the primitive integer weights $(D,-3s,-3(s+1))$ on colour and
the two weak levels need no common factor to allow fractional shares.
Their gcd is one since $D\equiv1\pmod{3}$. The shares approach equal halves
without reaching them. A sharp delivery into a vacancy at C distinguishes
these assignments. A's outward change has the opposite sign to the
delivered charge. Only the first line uses the [deployed generator
and electric writes](../../../SPEC.md#electric-seams). The other lines
change both the continuous generator and its assigned electric response.
The recorded signed pulses still give exactly the same clicks when
processed by the [original analyzer](../port_phase/WEIGHTING.md).

The [OW-12 lifts](../../row_12/response_selection/lift/README.md) have
$3r-2s=-12m$. They fix both weak charges by calibration and vary colour.
Here $3r-2s=0$ and the parent alone fixes the scale. The ambiguity
survives a trace constraint and a measured colour third.

## Which independent hypothesis would suffice?

Modulo $SU(3)$ the material action is the weak block $B\in U(2)$.
Suppose the physical response comes from a **faithful continuous
endomorphism** $F$ of this whole quotient that fixes $SU(2)$ in a
common frame. Require its action on a primitive weak turn to give the
electric response up to a change of weak basis and the parent scale.
Every $-Q_p$ is conjugate to the weak block of the untwisted sum,
so this implication needs no choice of weak axis.
For $S\in SU(2)$, applying
$F$ to $BSB^{-1}$ gives $F(B)S F(B)^{-1}=BSB^{-1}$. Thus
$B^{-1}F(B)$ is scalar. These scalars multiply and factor through
the determinant. Lifting a continuous circle character along $e^{it}$
from angle zero gives a continuous additive angle since the discrepancy
is a continuous multiple of $2\pi$ starting at zero. Its slope is an
integer $k$ by periodicity. Thus $F(B)=(\det B)^kB$. Its kernel consists of
$zI_2$ with $z^{2k+1}=1$. Faithfulness forces $k=0$ or $-1$.
The two weak shares $k/(2k+1),(k+1)/(2k+1)$ are then zero and one
in some order.

On the restricted determinant menu of order $M=12$ or $60$, preserving
the determinant requires only $2k\equiv0\pmod M$. Even full matrix
agreement permits every $k\equiv0\pmod M$. The [A1 response and A2
rechartings](../../../../../../paper/tex_fragments/PREMISE_BASIS.tex#L32-L99)
do not identify an electric action with a faithful map of the whole
connected group. They also leave open why one primitive weak turn,
or equivalently its conjugate above, would be the electric response.

Run [the comparison](lifts.py) and [the independent frame and kernel
checks](test_lifts.py) from the RER root.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/port_quotient
python3 -B "$p/lifts.py"
.venv/bin/python -B -m pytest --import-mode=importlib -q -p no:cacheprovider "$p"
~~~
