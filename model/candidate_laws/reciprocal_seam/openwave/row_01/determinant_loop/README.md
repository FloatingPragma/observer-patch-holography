# Does one turn of the weak double fix the unit?

Imagine two observers repeating a return test on fresh copies. The first
checks whether a double has recovered its starting phase. The second checks
the two single inputs against an unchanged reference. Can the double come
back exactly while **both singles come back with a minus sign**? Yes. A
half of the double's response gives precisely this outcome. Comparing only
the two singles against each other misses it.

**Result.** One independently identified closed electric path with exactly
one turn of the double would force whole weak responses. The [signed
chart records](result.json) supply no such turn. The test isolates a
sufficient premise. It leaves its physical identification open.

## What the observers actually have

In [release 20261203-electric-seams-v1](../../../RUNS.md), observer 5
and receiver 7 use chart 20, while 23 and 20 use chart 31 in the reverse
orientation. The [replay](check.py) reconstructs all 14 completed Level 1
comparisons from the two pointed frames and the
[orientation rule](../../../coupled/coupled_run.cpp#L218-L225). The IDs
and both mouths agree in every case. The counts are 2, 7, 3, 1 and 1 for
IDs 20, 30, 31, 38 and 102 respectively. The chart ID records the frame
operation before the separately booked exposure.
The following inference uses its action on the weak stock.

Each [vertex turn](../../../coupled/make_tables.py#L20-L63) applies two
rank-one weak pulses with angles $2\pi/5$ and $-2\pi/5$. The determinants
multiply to one. The natural interpolation through these signed angles
also has zero net determinant turn. Omitting the second pulse leaves
$e^{-2\pi i/5}$, which the [control](test_check.py) resolves. We check
the determinant exactly as the squared quaternion norm on both lifts of
all 60 maps, including every programmed choice and its inverse. There are
120 distinct certified lifts and 87 distinct weak matrices among the
120 compiler entries. Even the empty word and $[2,2,6,2,2,6]$ act as
$I$ and $-I$ with the same determinant. No electric readings enter.

The [commissioned comparison at 17 and 14](../port_reference/CHART.md)
can resolve the sign against a vacancy. Repeating one positive material
pulse twelve times would trace one negative determinant turn **if**
interpolated along that generator. Its colour action selects one colour
direction. A pure electric operation must treat all three equally.
Finite samples do not specify a winding, and these spatial charts and
driven pulses have no established identity with an electric phase path.

## Exact implication

Assume the electric action modulo colour is a compact circle on the weak
pair. In a diagonal basis write its faithful image as
$H(z)=\operatorname{diag}(z^p,z^q)$ with coprime integers $p,q$ and
$D=p+q\ne0$. The double is the exterior product and reads $z^D$.
Its two single shares are $p/D,q/D$. The integer $n$ counts signed
turns of the double, with no time interpretation.

* Both phases return iff $D$ divides $np$ and $nq$, equivalently $D$
  divides $n$ by Bézout. After one turn this holds iff $|D|=1$.
  Equivalently, the double phase admits a continuous single-valued lift
  into $H$ since the degree of a section would obey $Dk=1$.
* The relative phase returns iff $D$ divides $n(p-q)$, equivalently
  $D$ divides $2n$. A one-turn comparison of rays alone permits $|D|=2$.
* Any closed path in $H$ has determinant winding $Dk$. Coprime windings
  of two paths suffice. Equally, a weak bundle on a sphere with transition
  in this same $H$ and determinant degree $\pm1$ would suffice. Products
  of the recorded $SU(2)$ matrices have trivial determinant. Graph
  records alone specify no continuous surface transition.

[Lift.lean](Lift.lean) checks the integer implications. The circle,
its action and the identification of an electric path are hypotheses.
For the two weak weights relative to vacancy the signed span is
$(1/D)\mathbb Z$. A half belongs to this span precisely for even $D$.
Odd degree alone leaves other fractions. This does not establish
which differences are physically prepared or exclude foreign transfers.

A discriminating comparison would keep a common vacancy reference and
track one calibrated double turn on the electric action. With coherent
paths the upper input then returns home with probability
$(1+\cos(2\pi p/D))/2$. This is 1 for whole shares and 0 for either
half case below. A single home outcome cannot certify probability 1.
Even an exact calculation from the declared electric weights would
check their consequences without independently selecting those weights.

## Controls on the same group

Take a primitive full circle with weights $(c,c,c,u,l)$ in
$G=S(U(3)\times U(2))$. Thus $3c+u+l=0$ and $\gcd(c,u,l)=1$.
The intersection order with $K=SU(3)$ is $m=\gcd(u,l)$, which divides
3 since $m$ is coprime to $c$. In $G/K=U(2)$ use $(p,q)=(u,l)/m$.

| Full $(c,u,l)$ | $m$ | $D$ | Shares of the double |
|---|---:|---:|---|
| Registered $(1,0,-3)$ | 3 | −1 | 0, 1 |
| $(1,-1,-2)$ | 1 | −3 | ⅓, ⅔ |
| $(2,-3,-3)$ | 3 | −2 | ½, ½ |
| $(2,3,-9)$ | 3 | −2 | −½, 3/2 |
| $(4,-3,-9)$ | 3 | −4 | ¼, ¾ |
| $(1,6,-9)$ | 3 | −1 | −2, 3 |
| $(61,-180,-3)$ | 3 | −61 | 60/61, 1/61 |

All leave the framing comparison unchanged. The last circle even agrees
with the registered one on every fifth and twelfth root of unity at the
same raw group parameter. Its three weight differences are multiples of
60. A comparison calibrated to one **double** turn distinguishes them.
These alternatives change the electric coupling and need not reproduce
the released electric cuts. Integrality alone also leaves the zero
assignment undetermined.

For $m=3$ the residual group $R=K\cdot\text{circle}$ is abstractly
$U(3)$. The map $(A,z)\mapsto z^{\pm1}A$ has the required kernel for
$\pm1\equiv c\bmod 3$. Faithfulness of the **actual colour projection**
of $R$ would be stronger. Its kernel consists of the weak elements of
$H$ with determinant one, of order $|D|$. Also $G/R=U(2)/H$ is
$SU(2)/(SU(2)\cap H)$ by determinant surjectivity, so simple connectivity
would force $|D|=1$.

The [gauge derivation](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex)
distinguishes the packet kernel, the native gate closure and the
conditional electroweak branch. The [centre theorem](../../../../../../Lean/Screen/TraceBalancedKernel.lean)
selects no such colour projection or simple connectivity condition.
A [fixed nonzero doublet vector](../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)
would select a zero weight, but its physical realization remains a
separate premise. The [law](../../../SPEC.md#electric-seams) itself
calls for identifying the action of a seam phase on the same code.
Reading off that action from its supplied charges would assume the
selection under test.

## Replay from the repository root

See [design and choice ledger](DESIGN.md). The [receipt](result.json)
contains all source hashes and ordered observer pairs.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/determinant_loop
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.determinant_loop.check
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$p"
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Lift.lean")
~~~
