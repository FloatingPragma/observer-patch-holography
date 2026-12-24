# Janus

**Can two neighbours preserve the disagreement they just repaired?**
In Janus one asks for a direction. The other compares its previous direction
and the request against the same private probe. It sends both signs.
The questioner confirms the requested direction if the signs agree and
reverses it otherwise. Both keep the whole exchange.

Janus is a research candidate. The final OPH law has not been found.
The name refers to the two faces of the comparison, one looking back
at a previous answer and one looking forward to the next request.

[Rule and memory](SPEC.md) · [Direct solution](DIRECT.md) · [Measurement proof](MEASUREMENTS.md) · [Fields and causal order](FIELDS.md) · [Scorecard](SCORECARD.md)

## What the observers can check

[Eight observers](WINDING.md) predict the contact where two windings change. Their records allow different numbers of zeros between the two readings.

The [four-author comparison](BLOCK.md) distinguishes a changed request from a recalibrated detector. Two readers can recover part of a preparation label that each separate reply hides.

* **A prediction for both reports.** For input direction p and request q,
  the probability of disagreement is $(1-p\cdot q)/2$. Even knowing both
  signs, the observer cannot distinguish two preparations with the same
  mean direction by fresh questions on this menu. The [qubit calculation](MEASUREMENTS.md#the-full-page)
  predicts the entire new page. Earlier records live in a separate journal.
  A larger set of measurements [fails a common experiment test](MEASUREMENTS.md#two-events-without-a-common-refinement).
* **A check without replay.** From three comparisons calculated at the
  opening, a simulator can [predict every decision](DIRECT.md) by
  multiplying signs. The signed pages let a receiver reconstruct these
  comparisons. At version 9 on 20 homes with seed 321 observer 0 counts
  27 disagreements in 60 exchanges. Final directions alone lose facts.
* **A common history.** On 80 homes the final books share all 320
  replies and seals. Including local deliveries gives a 1,200-event
  [order compatible with curved 3+1D spacetime](FIELDS.md#curved-spacetime).
  A [classical field on a surface](FIELDS.md#arrival-field) describes
  arriving records and has a conditional 2+1D continuum limit. The metric
  is constructed for compatibility. Physical ranging, propagating
  quantum fields and gravity remain open.

**Earliest failure.** The [second tick of a neighbour](SPEC.md#observer-versions)
can precede the first reply it should already know under [FRAME](../FRAME.md).
The distance rule works between collections after sealing. A direct
calculation by the simulator gives no observer earlier access to a page.

## Run from the repository root

Use the [model environment](../../README.md) with assertions enabled.
The first command prints one observer's records. Choose 20 or 80 homes.
Orders 0, 1 and 2 choose ready homes in ascending, descending or mixed order.

```sh
python -m model.candidate_laws.janus --homes 20 --seed 321 --observer 0 --order 0
python -m model.candidate_laws.janus.direct
python -m pytest -q model/candidate_laws/janus
python -m model.evaluation.scorecard --check
```

The [standard runner](runner.py) exports each reply and the complete
new seals at every subsequent local version. It accepts levels 0 and 1
and uses registered cell numbers. The examples in this directory and
the dedicated command above use the screen numbering. The runner gives
the corresponding screen home in its receipt. For example, registered
cell 6 at level 0 is screen home 2.

```sh
python -m model run janus --level 0 --seed 321 --observer 6
```

The following commands reproduce the checks. The first and the five
field modules rewrite the corresponding JSON files in [records](records/).
The standalone Lean file checks the finite probability identities and the direct sign update.

```sh
python -m model.candidate_laws.janus.check
python -m model.candidate_laws.janus.independent
python -m model.candidate_laws.janus.schedule
python -m model.candidate_laws.janus.frame_check
python -m model.candidate_laws.janus.fields.collect
python -m model.candidate_laws.janus.fields.readings
python -m model.candidate_laws.janus.fields.geometry
python -m model.candidate_laws.janus.fields.control
python -m model.candidate_laws.janus.fields.stencil
lean +leanprover/lean4:v4.29.1 model/candidate_laws/janus/Certificate.lean
```

## Origin

Robert Aaron Lee Stewart (KromeMint) describes two internal roles and an
external arbiter in [The Prime Framework, paper 017, §2](https://github.com/KromeMint/Published-For-Public-Review/blob/6985e79a7092afa559801c62f38f5b52c9802f9f/017_The_Prime_Framework_Foundational_Axioms_Mathematical_Architecture_and_Six_Bridges.md#L1-L33).
His [settlement note](https://github.com/KromeMint/OPH_Repair_Assist_Answer/blob/aff0b642ca1bf7f4ae9d4d44038c5d76851d5f8d/OPH_Simultaneous_Settlement_and_Navigability.md)
asks when a reader can navigate the history from local journals.

Janus adapts the roles to share a single probe. The projection weights,
sign update, indexed receipts, direct solution and tests here are OPH
constructions. They use the [Hinge screen](../../archived_laws/hinge/native_patch.py) and
[Fold response](../../archived_laws/fold/GAUGE.md).
