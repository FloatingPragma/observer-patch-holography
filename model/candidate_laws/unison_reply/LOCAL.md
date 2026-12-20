# Can one observer recognize a neighbor's sharp read?

**The two local slot lists and incident meters alone gave no sign on
these six starts.** With one extra comparison at seal, home 6 on
1990003 can infer that 15 read plus. The same comparison rules out
Thread's ranking on this input. Home 11 on 1990006 can infer that 16
read minus under Reply. That second order also fits Thread.

[Plan](LOCAL_PLAN.md) · [Reader](local.py) · [Counts and witnesses](local.json)
· [Sealed records](receipts.json) · [Tests](test_local.py)

## 2a · What B can read alone

Take the first two active writes of each ordinary Reply sphere, one
local interval apart. Home 0 receives the compared reports at seal.
For each detector B the strict reader gets only B's first closing
load, B's three outward closing readings and B's appointment lists
on writes 1 and 2. The first list breaks ties. No incoming record
from another home supplies a load or hand to this reader.

Only a single can report a nonzero hand. If B is single, an active
neighbor is also single, the load difference is zero and its sign
cannot affect this comparison. Otherwise B has hand zero. For each
neighbor, independently allow (load, hand) equal to (0,0), (2,0),
(1,0), (1,−1) or (1,+1). For a proposed pair (l,h) at that neighbor
the [registered ranking](PLAN.md) gives score

$$ (l_B-l)c_{B\to j} - |l_B-l|(1+h)/2. $$

Keep every assignment among the 125 producing the second list.
If all survivors at one address have the same nonzero sign, that
sign follows because the actual assignment is included. Independent
local choices overestimate what a whole sphere can realize. An
ambiguous result leaves open a reader with additional constraints.
The tests give algebraic examples resolving either sign on both
charges. These instrument checks contribute no experimental counts.

## 2b · Comparison at seal

Each row counts directed receiver–neighbor tests. One reported sign
can occur in more than one test. The last three columns count correct
nonzero calls, with no false calls. All remaining nonzero reports were
missed. Each extra column keeps all inputs of the preceding column.

| Start | Active writes | Detectors | Tests | Nonzero reports | Strict | Add three peer loads | Add two other peer signs |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1990001 | 1 | — | — | — | — | — | — |
| 1990002 | 1 | — | — | — | — | — | — |
| 1990003 | 12 | 6 | 18 | 8 | 0 | 1 | 1 |
| 1990004 | 3 | 5 | 15 | 11 | 0 | 0 | 0 |
| 1990005 | 4 | 4 | 12 | 3 | 0 | 0 | 0 |
| 1990006 | 3 | 5 | 15 | 6 | 0 | 0 | 1 |

The first two starts have no second active write. Home 0 itself
closes single on each eligible start, so its own local slots carry
no test here. Every eligible detector has at least one explanation
ignoring all hands when the other loads are unknown. The conditional
readers withhold the target hand. They use comparisons available
from the sealed delivery. Each actual assignment survived.

## How little extra information sufficed?

These are **post hoc** reductions of the two conditional witnesses.
The witnesses and questions were selected after seeing the results.
They prove sufficient inputs for these comparisons, without estimating
future accuracy. Adding only the changes B directly saw at peers on
write 1 still yielded zero strict calls.

**1990003, detector 6.** On write 1, 6 receives a double from 15
(word 52). Home 6 closes double. Its order changes from (15,16,0)
to (0,16,15). One extra yes/no report is enough. **Did 16 close
double?** Yes, so 16's score is zero. The inversion puts 15 strictly
below zero. For 15 the meter is 0.894357. Its possible scores for
loads zero and two are 0.788713 and zero. For a single with hand
−1, 0 or +1 the scores are 0.894357, 0.394357 and −0.105643. Only
**+1** works. Four assignments survive without telling 6 the loads
of 15 or 0, or any peer signs. Thread cannot put 15 below 16 on
this comparison. At both actual meetings 6 sees a single at 16
before contact. Its report about the intervening close is additional
information.

**1990006, detector 11.** On write 1, 11 receives a vacancy from
16 (word 28) and closes vacant. Its order changes from (12,10,16)
to (16,12,10). **Did 12 record minus?** Yes, so under Reply its
score is 0.470747. The inversion requires 16 to beat this. Its
possible scores for loads zero and two are zero and 0.282694.
For a single with hand −1, 0 or +1 the scores are 0.641347,
0.141347 and −0.358653. Only **−1** works. Five assignments
survive. Thread also admits the measured order by ignoring all
hand reports. Thus the inference depends on Reply's rule.

Both signs match the withheld reports. The slot comparisons use a
declared feedback term. Algebraically changing the input in the
reader does not execute another sphere. These data alone do not
identify a message the sender could choose, a change in motion,
a physical propagation time or a force.

## Reproduce

From the repository root, use the same environment as the Reply
receipt generator. These commands read the ordinary delivery only.

~~~sh
python -m model.candidate_laws.unison_reply.local
python -m pytest -q model/candidate_laws/unison_reply/test_local.py
~~~
