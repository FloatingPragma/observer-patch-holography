# Does a price from a separate pair survive coherent exchange?

**OW-13 and OW-14 · 2a.** Six launches test a local conservation law on
*every* superposition of the two end orders. A phase control passes both
sharp-launch tests and fails the full comparison by almost one unit.

[Replay](branch_energy.py) · [Rates in billionths](branch_energy.json) ·
[Tests](test_branch_energy.py)

## Independent prediction

**2b.** Use the [seven receivers' World ten](../baryons/GUIDE.md) and
[polarization pair](../action/polarization.md) in v5 Level 202 job
20261216-v5-r13952-02, shot zero. The receipt pins the manifest.
These are simulated follow-ups. At 1513561408 with 1513561920 the
one-visit lower frequencies on sharp and strict launches are
$p=.499698076$ and $s=.526509806$. Set $r=(s-1/2)/p=.05305165$.
The registered real exchange gives $r=9χ/(2g)$.

Now use [the same six launches as the line comparison](../row_14/BRIDGE.md)
with fresh copies at B and C, counts 2 and 3 including waits. At contact
8, 1557806850 and 1557806862, count only events with $E_7=3$ in thirds.
The gate preserves this flag, which admits just 54 and 45. In this order
let $A=(I-X)/2$ be the supplied flux-dressed odd question and $H$ the
flag $E_8=3$, equivalent here to 45. Ask separately, recording each joint
rate per **total launch**. The prediction from the other pair is
$$
K=A+rH,\qquad D=T^\dagger KT-K=0.
$$
Indeed the [active generator](OUTWARD_WORK.md) here is $2gK$ up to a
scalar. Transferring its ratio and exchange convention suffices even
for unequal exposure on the two guides. The inversion only assumes
the same unknown two-order turn $T$ on every launch, factorized from
the common spectator evolution. It requires the specified lines,
coherent links, relative launch phases and unchanged analyser.

## Inversion and controls

At B write the two flagged components as $x|54⟩$ and $y|45⟩$, with
measured weights $a=.069642,b=.083061$. Also launch $(N+zP)/√2$
for $z=1,-1,i,-i$. Write $O_z$ for the B odd rate and $d$ for the
C minus B rate of $K$. Expanding the two cross terms gives
$$
c=⟨x,y⟩=O_{-1}-O_1+i(O_i-O_{-i}),\quad |c|=.0145803,
$$
$$
D_{11}=d_N/a,\quad D_{22}=d_P/b,\quad
D_{12}=\frac{d_1-d_{-1}+i(d_{-i}-d_i)}{2c}.
$$
Retaining a distinguishing launch record gives $c=0$ and defeats
this inference. A supplied sign flip on $E_8=3$ between B and C
replaces $T$ by $T\operatorname{diag}(1,-1)$, leaving the N and P
rates intact but giving $D=X$. Transferring the opposite electric
sign on the ordinary run gives $\|D\|>.072$.

Allow $ε=10^{-5}$ absolute error per raw probability including calibration.
With displayed estimates, $r,c,d$ have errors bounded by
$ρ=(1+|r|)ε/(p-ε)$, $δ=2√2ε$ and
$e=2ε(1+|r|+ρ)+ρ\max|ΔH|$ respectively. Divide using the reduced
denominators. The operator error is at most
$$
\frac{e+ε\max_j|D_{jj}|}{\min(a,b)-ε}
+\frac{√2e+δ|D_{12}|}{|c|-δ}.
$$
This gives **$\|D\|<.00245$** and **$\|D_{flip}-X\|<.0044$**,
including receipt rounding. Conversely any exactly conserved $A+r'H$
must satisfy $r'=(O_B^N-O_C^N)/H_C^N=.053052±.00060$ by the N
comparison alone, since $H_B^N=0$ by preparation. This necessary
condition also passes the flip. These are precision requirements. The
test fixes a dimensionless balance on one branch. It leaves sweep
conservation, supplier work and the [mass reference](../baryons/REACTION.md)
open.

## A bound on an extra phase

Suppose the only departure is a fixed phase on order 45 after the
B reading point, before a conserving turn. Write
$T=U\operatorname{diag}(1,e^{iφ})$ with $U^\dagger K U=K$.
Only the off-diagonal entries change, by $(1-e^{iφ})/2$ and its
conjugate. Thus $\|D\|=|\sin(φ/2)|$ and the distance of $φ$ to
$2π\mathbb Z$ is **below .00491 radians**, including the calibration
errors above. Both sharp launches alone would allow every phase.

If $U$ instead conserves $K+δr H$, add $|δr|$ to the norm limit
because $\|T^\dagger H T-H\|\le1$. A separate transfer allowance
$|δr|\le.0001$ gives **.00511 radians**. Neither bound constrains
a common phase or distinguishes a phase cancelled by another operation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -W error -m "$p.branch_energy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_branch_energy"
~~~
