# Can the neighbouring owner supply the missing pairing?

**The neighbour can supply a visible exchange. Its own change balances the
entire charge of that exchange.** At station 1 alone the signal testing
coherence between a double and a single is zero. This holds even after
selecting an outcome of any measurement on the rest of the apparatus
that preserves its load. A joint return test resolves the two electrical
assignments and explains why it cannot supply the missing local evidence.

[Design](REFERENCE_DESIGN.md) · [Fresh comparison](reference.py) ·
[Exact records](reference.json) · [Finite proof](Reference.lean) ·
[Why this particular pair matters](PAIRING.md)

## One actual contact

Use the same [Level 1 chart and opening](../settled_exchange/README.md).
On fresh copies replay every enrolled service through rank 9. At rank 8
owners 25 and 66 convert a double and vacancy to two weak singles. Call
the product at 25 W. It can be either upper or lower. At rank 9 owner
1 holds a double D and meets 25. The archived rank-9 receipts are 6 and 9.
The completed operation on these fresh copies returns D and W in place.
Keep both coins at formation and both orders. The ranks give no duration.

The [intermediate material calculation](../../../../../experiments/joined_seam/replay.py#L57-L72)
contains both orders, attached to different coin values. The [completed
quiet repair](../../../electric.py) has no transferred stock or electric
change. We assign no electric shift to that intermediate calculation.

## Where the signal goes

In a supplied comparison pause after rank 9, with free propagation parked.
Split coherently between idle and the full booked exchange $S$ on 1–25
by applying $(I-iS)/\sqrt2$. The two orders have equal probabilities.
Owner 1 then holds D or W. Owner 25 holds W or D respectively. The link
changes by zero or $q_W-d$ in the orientation of owner 1. For the local
test at 1 the two alternatives always leave different loads at 25.

This matters because the single W is the dual of the quartet containing
the three colours and the other weak label. A local D to W conversion
with no external charge would test one entry of the [pairing theorem](PacketPairing.lean).
The joint swap instead has phase changes $q_W-d$ and $d-q_W$.
Their sum vanishes for **every** assignment.

In fact every undriven repair term and full exchange preserves all five
counts, with D contributing one upper and one lower. The [replay](reference.py)
checks 55 completed repair terms, 49 full exchanges and 102 intermediate
material terms over all 49 ordered inputs. The counts compose along every
word. Converting D at one site to W exports exactly one copy of the
*other* weak count to the rest. This finer assertion excludes applied weak
rotations. The total-load assertion also covers load-preserving rotations.

For any finite amplitude with a fixed total load, compare two alternatives
with unequal load at 1. The accompanying records outside 1 must have
unequal loads. A trace pairs identical records. More generally an effect
whose matrix elements vanish between unequal external loads cannot connect
these records. The [Lean proof](Reference.lean) establishes the zero reduced
element for all such effects, including arbitrary mixtures of preparations
of different fixed total loads. This excludes a particular local coherence
measurement. It does not force a joint amplitude or an effective mass to
vanish. References that mix loads and other realizations of the particle
labels require a separate analysis.

## A positive control without a local reference

Recombine with the inverse splitter. Return on the direct link, or use
a transposition by full exchanges along 1–18–28–66–25, then back along
the first three edges in reverse order. In the latter operation every
intermediate stock, including the one at 66, returns to its original
owner. The net shift along each oriented path edge telescopes to the
endpoint difference. The two paths differ by a circulation on five
links. No coin, control register or local clock may retain a record
distinguishing the alternatives. This is a supplied coherent circuit.

| Probability that 1 reports D | Same link | Alternate path | Path copied |
|---|---:|---:|---:|
| Registered, W upper | 1 | ½ | ½ |
| Registered, W lower | 1 | 1 | ½ |
| Quarter split, either product | 1 | ½ | ½ |
| Equal halves, either product | 1 | ½ | ½ |

The alternative assignments are exact comparison calculations. On sharp
links the two orders interfere on return by the alternate path only if
$q_W=d$. Averaging the two registered orders gives ¾. A same-link inverse
erases every recorded shift, even with halves. A copied path gives ½ in
every case.

A second sensitivity control gives the observers local references joining
different loads. Project at 1 onto $(D-iaW)/\sqrt2$ and at 25 onto
$(W+bD)/\sqrt2$, with signs $a,b=±1$. The joint sign probability is
$(1+ab\,\mathbf1_{q_W=d})/4$ on a sharp unmarked link. Each observer
separately sees both signs equally often. When the signs agree with
certainty, the erasers themselves connect a single and a double.
Treating them as independently available neutral devices would assume
the very equality under investigation.

From RER with the project environment, run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/chiral_response
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.chiral_response.reference
python -B -m pytest -q -p no:cacheprovider "$p/test_reference.py"
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Reference.lean")
~~~
