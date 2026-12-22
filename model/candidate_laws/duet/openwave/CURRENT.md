# Which turns can observer 1 read?

This test ends at cancellation. A [separate calculation](CARRIED_CURRENT.md)
shows exactly which ten components remain visible when the sign
persists. The full 25-component reading uses a sharp final measurement.

**2a · Observer measurements.** Home 0 first meets 6 then 4. Reverse
those meetings, keeping the same detector and number of ticks. At the
end, home 1 gives phase answer 4 with probability **0.030417** in the
first case and **0.016776** in the second. These are conditional
predictions for [Duet](../SPEC.md) on a supplied preparation. The
matching records are rare, about one in a hundred million releases
for each order. There are no sampled frequencies here.

A larger set of such comparisons resolves all 25 real coordinates of
a five-level hand, including coherence between the groups of three
and two. Withhold the phase answers and only 10 remain. The three
turns that actually occur generate a twelve-dimensional Lie algebra
when their generators are inferred from these readings. Can an
observer **perform** all twelve reversible responses? That premise of
the [gauge theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L382)
remains open.

[Calculation](current.py) · [Receipt](current.json). Run
`python -m model.candidate_laws.duet.openwave.current` from the repository root.

## Matching the local records

**1 · Preparation.** On L0 prepare a vacancy at 0, a double at 2,
singles elsewhere and zero seam readings. Give homes 0, 1, 2, 4 and
6 reserve 3.5 and all others 3. Give 0 the law's opening hand and
all others the upper ray $e_3$ in the score basis. Both the opening
and the ray are inputs. This differs from the [single reserve
pulse](row_04/README.md). After release use the unmodified offer
lottery, readiness filter, work meter and phase analyser.

**2b · Event matching.** Read each home's questions from its first
one through its last specified event, including waits. Match shared
contacts. Each ready answer adds one tick on that home's clock.

* At home 0 a letter 0, 1 or 5 means a load offer with 6, 1 or 4
  respectively. Both answer ready. Choice 0 leaves the vacancy at 0
  and turns its hand by $-\pi/6$ at that port. Reserves stay put.
* For the order comparison read the letters 0,5 or 5,0. Append
  letter 1 to both lists. The next contact of 1 is a load offer
  with 2, choice 1. It brings the double to 1. The next contact
  of 1 and 0 together cancels the vacancy and double, choice 0.
  Require both ready at each contact. Home 1 reads work 1 and
  reports its phase outcome on its third tick. Home 0 is on tick 4.
* At cancellation all homes have single loads. The two unit seam
  readings leave every face stable. Compare the lists afterwards.
  No elapsed times or spatial distances are inferred.

Every consecutive pair in the list shares a participant. Other offers
can be ignored if they avoid homes with questions left on their lists.
At each required offer let $F$ be those homes. The probability that
the next proposal touching $F$ is the required oriented load is
$(13/1200)/h(F)$, where $h$ counts touching load, reserve and face
proposals with their lottery weights. For all five homes $h=101/240$.
Drop a home after its last event. This calculation uses no ordering
of remote proposals. The [receipt](current.json) includes selection
probabilities through work 1, summed over the final phase answers.

## A complete five-level comparison

Use all 40 initial words $x$ of length 0 through 3. Insert one
letter $p$, then any of the 13 words $s$ of length 0 through 2.
Append letter 1, move the double and cancel as above with either
last choice. As a reference insertion use the same 0–1 question
with 0 ready and 1 waiting. The sender's clock advances equally.
Its hand receives the ready filter $M$ alone in the reference and
$U_p M$ in an active insertion. Here $U_p$ is the negative turn.
This distinguishes the turn from the change due to readiness.

Form a table $H_p$ for each insertion, columns $x$ and rows
$(s,\text{last choice},\text{phase at 1})$. Use **joint** probabilities
including final work 1. Divide out the proposal factors above and
the independent readiness factors of the other homes. For
$q=\exp[-(3.5-\gamma)/16]$ and $r=\exp[-(3-\gamma)/16]$ those
factors are $q^{|x|+|s|+3}r$ times $q$ for a turn or $1-q$ for
the reference. All partners stay in the upper doublet until their
last relevant action. The double from 2 is upper, so the strict
sign multiplies the upper part of 0's hand by $-1$. The unused
readings at 2 and 0 sum out because the two outgoing hands factor.
The last exchange sends 0's hand to 1. Work 1 multiplies phase
probabilities 0 through 4 by $(2,11,11,2,2)/15$ respectively.

Let $R$ prepare the unnormalised hand matrices after $x$ and $S$
list the remaining detector effects. Write $\mathcal M(X)=MXM^*$
and $\operatorname{Ad}_U(X)=UXU^*$. Then

$$
H_{\rm wait}=S\mathcal M R,\qquad
H_p=S\operatorname{Ad}_{U_p}\mathcal M R.
$$

The [check](current.py) constructs both sides using the specified
instruments and tests 16 boundary cases against `ExponentialRepair.compare`
to $10^{-12}$. It certifies the spans of the 40 source projectors and
130 effects separately. Gaussian elimination in 45-digit interval
arithmetic gives 25 pivots excluding zero on each side. Positive
work factors do not change the rank. Since $M$ is invertible the
tables have rank 25. Any account passing only a $d$-level quantum
memory linearly between these preparations and tests needs $d^2\ge25$.
This bound assumes the matched apparatus. Extra classical memory
would change the inference.

Keeping all work answers and hiding phase gives the nine triplet
coordinates and the upper population. The three noisy work effects
mix the three score populations invertibly. The same interval check
gives ten pivots. All turns preserve both blocks and every work or
ready effect is scalar on the upper block, giving the upper bound.
After settlement the phase meter never fires again. Even an arbitrarily
long future record on this all-single branch cannot resolve the upper
orientation or the coherence across blocks from scratch.

## From three settings to twelve inferred generators

On their common range the assignment $H_{\rm wait}v\mapsto H_pv$
is well defined and similar to $\operatorname{Ad}_{U_p}$. Thus all
three actions are recovered in one basis. This is matrix inversion
in the analysis. The observer never undoes a filter. The known
[Chime carrier](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/PORTS.md) has $H=P\oplus(-Q)$ with
rank-one projectors on triplet and doublet. For the inferred action
$T$, the eigenangles are $k\pi/6$, $k=0,\pm1,\pm2$. Hence

$$
\frac{\log T}{\pi/6}
=a(T-T^{-1})+b(T^2-T^{-2}),\qquad
a=(1+\sqrt3)/2,\quad b=(1-a)/\sqrt3 .
$$

Directly on the joint tables the numerical ranks under successive
commutators are 3, 6, 11, 12, 12. Omitting port 5 from the generators
while retaining the same detector gives 2, 3, 5, 6, 7.

**Independent dimension argument.** The active trace Gram matrix has
diagonal 2 and off-diagonal $4/5$. Each triplet ray is null for the
complex bilinear dot product, since it is an eigenline of a real
skew matrix with nonzero eigenvalue. Three distinct such rays span
$\mathbb C^3$. A totally null plane would lie in its one-dimensional
orthogonal complement. Thus in the plane of any two null lines the
quadratic form is a nonzero multiple of $xy$, with exactly those
two null lines. The three active rays are distinct and pairwise
nonorthogonal in the Hermitian product by the Chime overlaps.

Two nonorthogonal distinct rank-one projectors multiplied by $i$
generate $\mathfrak u(2)$ on their span. In a basis starting on one
ray, the first and second commutators give both off-diagonal directions,
and their bracket gives the diagonal difference. The third ray has
a component inside and outside this plane. Applying the same argument
to its projection line and the ray connects the third dimension,
giving $\mathfrak u(3)$. Two active doublet rays give $\mathfrak u(2)$.
The derived algebra projects onto both simple factors. The kernel of
projection onto the smaller one is a nonzero ideal in the larger one,
so both factors occur independently. The opposite traces supply one
central line. Conjugation on all 25 coordinates loses only scalar
generators, absent from this traceless algebra. This proves dimension
12 for the inferred Lie algebra with positive invariant trace form.

**What FT-CURRENT needs.** Every L0 home sees only ports 0, 1 and 5.
The same proof as [finite pulse words](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L756)
applies to their isolated turns. Their logarithms generate the full
algebra just proved, and neighbouring ports 0 and 1 supply the
infinite-order word in both blocks. The closure of those ideal
turns has $(\det U_3)^{12}=1$, with no continuous central direction.
An actual successful letter also filters the two sectors unequally.
Every nonempty word of these successful letters shrinks the triplet
more than the upper block. The Chime proof uses additional control
of the settings. To use [the four hypotheses](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L259)
on Duet one must identify a complete reversible twelve-port response
and implement the sixty proper turns on that same response.
[Lean's dimension result](../../../../Lean/Screen/SMStructureAdequacySurface.lean#L195)
assumes the classification and centre bounds. A word of calibrated
comparisons that undoes the filtering while varying the central
phase would test the first gap. The [four-tick comparison](CENTRAL.md)
now supplies that phase relative to an equally filtered reference.
It also proves that no finite native trajectory of one full hand
undoes its filtering exactly, even when waits are included.

## A return distinguishes a relative phase

**2a · Charge comparison.** On the same opening replace all initial
letters, including the appended one, by 0–1 exchanges with choices
1 then 0. Each time keep work 1 and phase 4 on the new single.
The incoming seam reads 0 then 1. Move the double and cancel with
choice 0 as before. At 1's fourth tick, conditional on work 1,
compare the phase probabilities. The selected record has probability
$6.53\times10^{-10}$ before the last phase answer.

| Return using the incoming seam | Answer 0 | Answer 4 |
| --- | ---: | ---: |
| Duet $Y=(1/3,1/3,1/3,-1/2,-1/2)$ | .089939 | .016308 |
| $Y+I/2$ | .089939 | .016308 |
| Scalar only | .068046 | .016308 |
| Split upper levels as $0,-1$ | .078655 | .019210 |

The last three are comparison predictions. Duet applies
$L=\exp(i eY/3)$ and $L^*$ on opposite hands. A common shift of
$Y$ cancels identically on **every exchange**, on any input. The
return is sensitive to the relative phase $5/18$ against these
controls. It cannot establish an absolute charge from the link alone.

**FT-MATTER.** The panel resolves the full five-level input. A sharp
phase read leaves one ray conditioned on the answer. Answers 0 and
3 even mix the two blocks. The hand on a vacancy participates fully
in the comparison. Identifying loads with occupations of the
[exterior packet](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1407)
requires a separate argument. Treating the five levels alone as
chiral matter gives $\sum(6Y)^3=3(2)^3+2(-3)^3=-30$.
[Exterior selection](../../../../Lean/Screen/ExteriorSelection.lean#L98)
assumes the allowed components and anomaly cancellation. Look for
shared transport and exchange records selecting the missing sectors,
their conjugates and their statistics on the same code.

**OW-01 and OW-12.** The [whole-charge theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L724)
uses the electric direction with the split upper levels and colour
neutrality. [Descent](../../../../Lean/Screen/Z6Descent.lean#L73)
assumes realized weights. The declared link measures a different
direction. An independent reference must select an electric unit and
a conserved cut reading. Compare separation and recombination on
that cut, exclude free half charges throughout the allowed sectors,
and resolve a third on an identified constituent while predicting
whole charges on distant cuts. The seam integers and link response
supply none of those identifications by themselves.
