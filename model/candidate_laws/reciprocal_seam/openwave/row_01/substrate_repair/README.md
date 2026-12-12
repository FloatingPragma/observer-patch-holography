# Does quiet restoration require a phase signal at birth?

**Quiet restoration works for any conserved split.** If each temporary
movement shifts the electric link, a common interaction with that link
which leaves both quiet returns perfect also leaves the strict return
perfect. A reader switched on after a strict decision escapes this bound.

[Plan](DESIGN.md) · [Exact replay](repair.py) · [Record](receipt.json) ·
[Tests](test_repair.py) · [Return bound in Lean](Tradeoff.lean)

## Three measurements on the same gateway

At the [earlier Level 1 contact](../original_flag/readings.json) observer
3 had a vacancy opposite observer 1's double. On fresh copies give 1 an
upper single U or a lower single L instead. The observers compare the
loads, guard and whether their stocks and work seam return to the
original blank after undo. Keep failures. Undo after a strict write is
a commissioned test. Settlement itself keeps that write.

Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3.
The prior record supplies addresses and enrolment. No new procedure ran
in the archive. Each observer orders opening, write and return on its own
record. Compare changes from a common sharp opening. No field step or
sphere-wide absolute Gauss calibration is needed for this local calculation.

## What the actual repair fixes

Let the weak changes at the vacancy be $u,v$ with $u+v=d$, the response
of the double relative to vacancy. The [joined write](../../../../../experiments/joined_seam/replay.py)
has two equally weighted coin choices. A single opposite the vacancy
temporarily stays or crosses. A double gives both weak orders with signed
amplitudes $+1/2,-1/2$ per coin. The guard reads load contrast alone.

The [electric kernel](../../../electric.py) writes electricity on strict
services and returns the identity on quiet inputs. The reconstruction
agrees term by term for all 49 inputs at two openings. The controls
change the electric assignments, preserving the material amplitudes and
unit gain. All 47 quiet inputs and both strict inputs conserve total
charge for **every** split. A nonconserving change fails the sign check.

On a fixed pair of sharp home loads a quiet service writes no current.
In a strict service tracing out the link keeps cross terms within the
same weak order and kills cross terms between orders precisely when
$u\ne v$. Thus every unequal split gives the same completed material
and collar map, even with untouched references. Replay checks all
$(1^2+5^2+1^2)^2=729$ input matrix units allowed by sharp home loads.
The mean product when both ends measure weak X is zero for unequal
shifts and $-1$ for halves. With halves the link cannot distinguish
the orders. These are exact Born predictions with fixed analyser axes.

This extends through primary settlement with sealed priorities, fresh
sharp links and no field step or intervention on written links. The
decisions use the loads. Every strict hit makes both endpoints single
and prevents either from taking another strict service. Later quiet
services are identities. Tracing each unused link therefore commutes
with all later material services, including at a shared endpoint.
The argument stops where a link is read or used again. The
[electric readings](../quiet_currents/README.md) distinguish fractions.

## What if the link also follows temporary motion?

The [specification](../../../SPEC.md#material-repair-and-booked-measurements)
fixes the completed quiet result. As an additional test require electric
balance even during staging. The 102 staged words have disjoint support
between different input columns and norm one per column. The lifted write
is $W_q=D_{\rm out}(W\otimes I)D_{\rm in}^\dagger$, where each $D$
translates the link by the left stock's charge in the corresponding basis.
Every temporary movement conserves the pair charge, so the other owner
records the opposite change. The translations are unitary on link
labels. They cancel in $W_q^\dagger W_q$ for every real split. The quiet
guard keeps its whole staged column and the adjoint undo restores the blank.

Insert **one common interaction on the link** before the return. Give it
no stock or guard input. Let $a_t$ be what remains of its workspace and
link after acting on the opening shifted by $t$ and removing that shift
again. Allow arbitrary hidden records and backaction. Include the entire
environment in the vectors. If the return also checks the opening, project
the link onto it. Thus $\|a_t\|\le1$. For $H(x,y)=\|(x+y)/2\|^2$ the
two quiet returns and strict return have probabilities

$$
 p=H(a_0,a_u),\qquad r=H(a_0,a_v),\qquad s=H(a_u,a_v).
$$

The adjoint weights each distinct material word by its original conjugate
amplitude. Each order contributes one half. Writing $z=a_0,x=a_u,y=a_v$,

$$
 p+r = \frac{2\|z\|^2+\|x\|^2+\|y\|^2
 +2\,\mathrm{Re}\langle z,x+y\rangle}{4}
 \le 1+\sqrt s .
$$

The [Lean proof](Tradeoff.lean) uses real coordinates on the span of these
vectors. If both quiet returns are certain then so is strict return.
If strict return vanishes, at least one quiet return is at most one half.
With one silent product the other quiet return equals the strict one.

| Link interaction | U share | Quiet U | Quiet L | Strict |
| --- | ---: | ---: | ---: | ---: |
| None | Any | 1 | 1 | 1 |
| Reverse phase on unchanged flux | 0 | 1 | 0 | 0 |
| Keep a copy of the change | 0 | 1 | ½ | ½ |
| Reverse phase on unchanged flux | ¼ | 0 | 0 | 1 |
| Reverse phase above half magnitude and copy the unchanged bit | ¼ | ½ | ½ | 0 |
| Reverse phase on unchanged flux only after a strict decision | 0 | 1 | 1 | 0 |
| Same strict decision | ¼ | 1 | 1 | 1 |

The calibrated quarter test attains the bound. The last two rows also
give the return rates if only completed services write electricity.
The [original flag](../original_flag/README.md) can be used after a
strict decision without disturbing any quiet service. Quiet restoration
supplies no reason to book it or to demand that it respond.

## What memory would decide the issue?

For a fixed nonzero double, completed links over both orientations and
all inputs can show $\{0,\pm u,\pm v\}$. If an independent restriction
allowed at most three distinct signed changes **across all these inputs**,
then unequal weak changes would force one silent product. Two nonzero
changes of equal magnitude must coincide or sum to zero. On each strict
input separately even quarters need only two changes. The common
three-value restriction does not follow from reversibility or the
number of private coins. Even counting distinct shifts of the full staged
write fails to select the unit. With colour +1 and double −3, whole and
third shares both need seven values, with different magnitudes.

[A1–A3](../../../../../../docs/AXIOM_REFERENCE.md) require the declared
response, agreement on accepted data and conditional randomness on the
specified constraints. This test finds no independent bound of three
on the completed record alphabet. The [construction paper](../../../../../../paper/executable_observer_construction.tex#L413-L436)
motivates the guard by repair of load contrast. Prescribing those three
values to select charge would still supply the result. This leaves the
[assessment](../REVIEW_20261212.md) unchanged.

## Replay

From the research repository root with the model dependencies installed,

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_01/substrate_repair
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.substrate_repair.repair | cmp - "$d/receipt.json"
python3 -B -m pytest -q "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Tradeoff.lean")
~~~
