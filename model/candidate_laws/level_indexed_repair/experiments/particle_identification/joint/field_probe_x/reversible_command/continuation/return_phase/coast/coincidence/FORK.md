# Can the optical receipt calibration transfer to the fork?

**No fixed duration per payer can date every receipt on both fork clocks.** This holds separately on each of the 48 powered [two-way comparisons](https://github.com/FloatingPragma/observer-patch-holography/blob/584560d4d5a3777af2e6b2655f666e5a1142da72/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/README.md), even with new weights at each end for every run. It rules out transferring the [optical fit](README.md) by changing the values of its weights. The [selected pilot calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/584560d4d5a3777af2e6b2655f666e5a1142da72/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/affine/README.md) still passes.

## Three comparisons on the vacant ring (2a, 2b)

Take the Level 202 vacant ring, ordinary replies, funding 2,3,3 on either collar. Y (…788051) receives from F (…788054), O (…788060) and 12. O receives from K (…788063) and Y. Start counting receipts at the opening of the powered comparison. Let each payer add a fixed nonnegative duration to that receiver's clock, with separate origins. The following paths use full book entries, including the opening prefix. Each arrow is local succession or a matched payment. [Original books](https://github.com/FloatingPragma/observer-patch-holography/blob/584560d4d5a3777af2e6b2655f666e5a1142da72/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/books.json.gz) · [Reader](fork.py)

| Y credit | Y counts from F, O, 12 | Paid order in full books | O credit | O counts from K, Y |
| ---: | --- | --- | ---: | --- |
| 17 | 9, 7, 1 | Y22 → Y23 → O36 | 9 | 8, 1 |
| 51 | 27, 23, 1 | O101 → O102 → Y63 | 29 | 26, 3 |
| 184 | 97, 86, 1 | Y196 → Y197 → Y198 → Y199 → O362 | 100 | 96, 4 |

Call the weights for F and O at Y $f,o$ and those for K and Y at O $k,y$. In the first span Y starts earlier and finishes later. In the second Y starts later and finishes earlier. Origins and the constant count from 12 cancel.

$$
18f+16o>18k+2y,\qquad 70f+63o<70k+y.
$$

Multiplying the first comparison by 35 and the second by 9 gives **$7o+61y<0$**. No nonnegative choice works. Only strict order along the three paths enters the [Lean proof of the inequality](Clock.lean).

## How far the exclusion extends

The reader reconstructs both collars, both holdings, ring and bypass, both funding patterns and ordinary, withheld and [delayed](https://github.com/FloatingPragma/observer-patch-holography/blob/584560d4d5a3777af2e6b2655f666e5a1142da72/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/late.json.gz) replies. In each book pair it finds three ordered comparisons of the same form. It adds a positive multiple of the first elapsed difference (Y minus O) to a positive multiple of the second (O minus Y), choosing integer multipliers that cancel F. The result has every payer coefficient nonpositive, contradicting a strictly positive sum. Each witness repeats at the other width. This is an exact check of archived records. The witness indices were selected from the books.

On these same histories the O pilot from K and Y pilot from O admit slopes of 9/8 and 3/2 O marks per Y mark on their respective funding programs. That procedure fixes dates only at selected marks. A receipt between marks can have a distinct intermediate date. Giving it zero duration in a cumulative count would instead pin it to the previous date. Variable increments and clocks using additional local information remain possible.

For a particle measurement, retain both sides of each pilot bracket around release and arrival. A relative rate in pilot marks still needs an independent link to the physical frequency standard. Neither gravity nor free inertia follows from this calibration alone.

Run `python3 -IBS fork.py` for the 48 witnesses and the [original affine reader](https://github.com/FloatingPragma/observer-patch-holography/blob/584560d4d5a3777af2e6b2655f666e5a1142da72/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/affine/read.py) for the positive control. The Lean command in the [optical study](README.md) includes the three comparisons.
