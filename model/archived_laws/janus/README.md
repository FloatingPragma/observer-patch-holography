# Janus

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this law and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Can two neighbours preserve the disagreement they just repaired?**
In Janus one asks for a direction. The other compares its previous direction
and the request against the same private probe. It sends both signs.
The questioner confirms the requested direction if the signs agree and
reverses it otherwise. Both keep the whole exchange.

Janus is an earlier research candidate. The papers and book now use
[level-indexed repair](../../evaluation/level_indexed/README.md).
The name refers to the two faces of the comparison, one looking back
at a previous answer and one looking forward to the next request.

[Rule and memory](SPEC.md) · [Direct solution](DIRECT.md) · [Measurement proof](MEASUREMENTS.md) · [Predictions from deliveries](split_reader/README.md) · [Fields and causal order](FIELDS.md) · [Research journal](JOURNAL.md) · [Scorecard](SCORECARD.md)

## What the observers can check

* **When to answer.** The [two-book test](STOPPED.md) bounds every local
  stopping rule with private settings on the ordinary preparation. On 512 trials
  one extra entry lets a reader recover the other setting and score four.
* **A prediction for both reports.** For input direction p and request q,
  the probability of disagreement is $(1-p\cdot q)/2$. Even knowing both
  signs, the observer cannot distinguish two preparations with the same
  mean direction by fresh questions on this menu. The [qubit calculation](MEASUREMENTS.md#the-full-page)
  predicts the entire new page. Earlier records live in a separate journal.
  A larger set of measurements [fails a common experiment test](MEASUREMENTS.md#two-events-without-a-common-refinement).
* **An angle from one bit per triple.** Ask along $a$ twice and then
  along $b$. Mark whether all three pairs of reports differ. If the
  probability of a mark is $f$, the cosine between the questions is
  $1-4f$. [Home 19's test](hierarchy/ANGLES.md) recovers a rank-three
  table for six question axes using the Janus probe weights. This is
  the geometry of the instrument. Spatial distances remain open.
* **Comparisons of comparisons.** On 80 homes at seed 321, home 79
  can distinguish [127 parity questions](hierarchy/README.md) across
  its 15 versions after reading its final book. Home 8 sees all 127
  nonzero seven-bit patterns in its causal past. Home 79 sees 124.
  The observer supplies this comparison rule. The next repair
  uses the verdict.
* **Entropy of a shared observation.** Across [8,640 complete trials](ENTROPY.md),
  two sign pairs can give seven parity summaries with exactly 2.75 bits of
  entropy and 1.25 bits left unresolved at the uniform reference. At a
  correlated reference [home 4 at v5 and home 12 at v6](GRAVITY.md)
  detect the same change in their full records even though each author's
  own replies have unchanged probabilities. A physical area response,
  measured stress and gravitational strength remain open.
* **Two returns predict a third record.** Repeat the first question
  after an intervening request. Count how often the final verdict
  reverses. Two such [return measurements](MODULAR.md) predict the
  entropy derivative when the first and last questions differ.
  The full word also gives a counted edge term for a specified
  grouping by angle. Conserved energy remains open.
* **Can the later replies measure an area?** In [9,216 further
  trials](SURVEY.md) homes 4 and 12 can use the later replies to
  distinguish mixtures of earlier agreements. Their statistical
  geometry admits a strict local entropy ceiling at very high
  agreement. The full books give constant curvature. A physical
  reason to restrict the reading and a regional entropy measurement
  are still needed.
* **A check without replay.** From three comparisons calculated at the
  opening, a simulator can [predict every decision](DIRECT.md) by
  multiplying signs. The signed pages let a receiver reconstruct these
  comparisons. At version 9 on 20 homes with seed 321 observer 0 counts
  27 disagreements in 60 exchanges. Final directions alone lose facts.
* **Two adjacent field cores.** On 20 homes at seed 1044 eight homes
  hold 59 of the 60 pages by version 6. They [predict both windings](PAIR.md)
  at version 7. One change of probe removes both in the control.
* **Where the windings change.** From their version 6 collections
  [eight observers](WINDING.md) predict the contact where the two
  windings change. Their records allow different numbers of zeros
  between the two readings. On the Level 3 extension, around
  [loop 420](LOOP420.md), chosen after inspection of the journals, six
  homes distinguish four locations of one zero under explicit
  comparison rules.
* **A label in a pair of replies.** The [four-author comparison](BLOCK.md)
  distinguishes a request changed on the tape alone from a calibrated
  change of the question. Two replies read together recover part of a
  preparation label that each separate reply hides.
* **A common history.** On 80 homes the final books share all 320
  replies and seals. Including local deliveries gives a 1,200-event
  [order compatible with curved 3+1D spacetime](CAUSAL.md).
  A [classical field on a surface](FIELDS.md#arrival-field) describes
  arriving records and has a conditional 2+1D continuum limit. The metric
  is constructed for compatibility. Physical ranging, propagating
  quantum fields and gravity remain open.

**Earliest failure.** The [second tick of a neighbour](SPEC.md#observer-versions)
can precede the first reply it should already know under [FRAME](../../candidate_laws/FRAME.md).
The distance rule works between collections after sealing. A direct
calculation by the simulator gives no observer earlier access to a page.

## Run from the repository root

Use the [model environment](../../README.md) with assertions enabled.
The first command prints one observer's records. Choose 20 or 80 homes.
Orders 0, 1 and 2 choose ready homes in ascending, descending or mixed order.

```sh
python -m model.candidate_laws.janus --homes 20 --seed 321 --observer 0 --order 0
python -m model.candidate_laws.janus.direct
python -m pytest -q model/archived_laws/janus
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

The [causal set export](CAUSAL.md) checks one receiver's reconstruction
against every local collection. The [pair test](PAIR.md) gives the
preparation and control. The following checks regenerate the corresponding
JSON files in [records](records/) where applicable.
The standalone Lean file checks the finite probability identities and the direct sign update.

```sh
python -m model.candidate_laws.janus.check
python -m model.candidate_laws.janus.independent
python -m model.candidate_laws.janus.schedule
python -m model.candidate_laws.janus.frame_check
python -m model.candidate_laws.janus.fields.collect
python -m model.candidate_laws.janus.fields.pair
python -m model.candidate_laws.janus.fields.causal --homes 20 --seed 1044
python -m model.candidate_laws.janus.fields.readings
python -m model.candidate_laws.janus.fields.geometry
python -m model.candidate_laws.janus.fields.control
python -m model.candidate_laws.janus.fields.stencil
lean +leanprover/lean4:v4.29.1 model/archived_laws/janus/Certificate.lean
```

## Origin

Two internal roles and an external arbiter are described in
[The Prime Framework, paper 017, §2](https://github.com/KromeMint/Published-For-Public-Review/blob/6985e79a7092afa559801c62f38f5b52c9802f9f/017_The_Prime_Framework_Foundational_Axioms_Mathematical_Architecture_and_Six_Bridges.md#L1-L33), published on GitHub by KromeMint.
Johnny Greavu's [settlement note](https://github.com/KromeMint/OPH_Repair_Assist_Answer/blob/aff0b642ca1bf7f4ae9d4d44038c5d76851d5f8d/OPH_Simultaneous_Settlement_and_Navigability.md)
asks when a reader can navigate the history from local journals.

Janus adapts the roles to share a single probe. The projection weights,
sign update, indexed receipts, direct solution and tests here are OPH
constructions. They use the [Hinge screen](../../archived_laws/hinge/native_patch.py) and
[Fold response](../../archived_laws/fold/GAUGE.md).
