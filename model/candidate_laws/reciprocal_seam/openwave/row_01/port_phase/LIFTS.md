# Can the two ways around a face fix the electric scale?

**A follow-up on the [known seven and one turns](README.md).** Keep
the four material panels, both surfaces, every oriented face and the
same source and calibration. Compare the three link phases around a
face with its directly reduced phase. Use shares 0, 1, ½, ¼ and 1/7
of the same parent. Check the principal representatives, the existence
of any consistent choice, and independence from every choice. Use a
separate electric comparison to test the distinction.

## What the port records identify

For each oriented edge take αᵢⱼ = arg Mᵢⱼ from the signed probabilities.
Use +π on increasing labels at a negative real value and reverse by
negation. A lift is a choice of real angle for the same complex phase.
It can add 2πℓᵢⱼ on each edge, with integer ℓⱼᵢ = −ℓᵢⱼ. Keep the
[principal face angles](record.json) φ fixed. On every triangle f,

    Σ∂f α = φ_f + 2π k_f.

The two material phases agree exactly. A proposed electric response
exp(i a α) agrees around f with exp(i a φ_f) precisely when a k_f
is integral. This statement uses a supplied identification of material
angles with an electric control. The experiment tests that identification.

## Twenty faces at a time

The counts below hold on **each** of the four panels. The three right
columns count mismatched faces. Both integer controls agree everywhere.

| Edges and lifts | Nonzero k | ½ | ¼ | 1/7 |
| --- | --- | ---: | ---: | ---: |
| Cell, principal | seven −1 | 7 | 7 | 7 |
| Cell, moved to one face | one −7 | 1 | 1 | 0 |
| Distance two, principal | one −1 | 1 | 1 | 1 |
| Distance two, moved to one face | one −1 | 1 | 1 | 1 |

The untilted panels have one exact π tie per surface. In table order
of the two surfaces the pairs are (3,8) and (5,10) for report 4,
(0,11) and (6,9) for report 5. Their unit vectors have opposite
transverse components and equal projection z on the input direction,
with −1 < z < 0. Thus Mᵢⱼ = z(1 + z)/2 is negative real. The tilted
panels avoid the cut. The totals below are independent of tie choices.

* **Some edge lifts.** Opposite edges cancel in the sum over faces,
  so Σ k = −n for n = 7 or 1. Agreement on every face forces an
  integral a n. This suffices. Connect adjacent faces in a spanning
  tree. Starting at the leaves, subtract each face's k turns on
  its edge to the parent. The parent gains those turns. Only the
  root retains −n. The two edge sets are disjoint, so both conditions
  can be met together precisely for integral a.
* **Every edge lift.** Adding one turn to one edge changes two
  adjacent integers by +1 and −1. Agreement before and after forces
  integral a even on the cell alone. The replay tests all thirty
  edges on each panel and surface.
* **Changing the face convention.** Replacing φ by φ + 2πb changes
  k to k − b. For each fixed edge lift choose unrestricted face representatives b = k.
  Every share then works. The principal face prescription matters.

## Which operation could distinguish them?

In the [coherent link instrument](../order_stabilizer/measure.py)
set the material plates idle. On fresh untilted copies, apply
(Σ∂f α − φ_f)/3 radians per raw unit on the A–C link. The outward
writes are 3a and 3(1 − a) with opposite returns. For either partner
report the simulated return to A is

    P = [1 + cos(2π a k_f)] / 2.

At k = −1 the returns in the order 0, 1, ½, ¼, 1/7 are **1, 1, 0,
½, 0.811745**. Copying the path gives ½ throughout. The ¼ value
therefore needs a visibility check on a face with k = 0. This
instrument sees the cosine. It cannot distinguish a from 1 − a.
The calculation supplies the splitter and real link setting. Only
the 0 and 1 assignment in registered order uses the deployed writes.
The material probabilities alone also survive the 1/7 control.

There is a genuine material equivalence. Six positive or six negative
π/6 pulses at one port give the same weak action I − 2Q and the same
double phase −1. The colour action also agrees and the vacancy is
unchanged. Adding 2π/3 radians per raw unit on the **electric** knob
is a separate intervention. It leaves both registered weak returns
unchanged. From zero exposure it changes either half-share return
from 1 to 0 and either quarter-split return from 1 to ½. No [booked rule](../../../SPEC.md#electric-seams)
ties that knob to the pulse sign. Indeed products of signed π/6 pulses
and [proper chart turns](../determinant_loop/README.md) have weak
determinants among twelfth roots of unity. The principal face phases
here have order twenty. They are inferred from comparisons of pulses.

A1 describes the complete reversible response, and A2 calls for
accepted recharting histories. Neither identifies this triangle
comparison with an electric control on the same records. The
[gauge paper](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1309-L1319)
also leaves that action open. A physical rule requiring the same
electric phase for these equivalent material descriptions would
exclude half and quarter shares. Replaying the declared electric
writes checks the consequence only. OW-01 still needs the independent
identification or another argument forcing the unit.

Run [the calculation](lifts.py) and [checks](test_lifts.py) from
the research repository using the [same inputs](DESIGN.md).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.port_phase
.venv/bin/python -B -m "$m.lifts"
.venv/bin/python -B -m pytest --import-mode=importlib -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_01/port_phase
~~~
