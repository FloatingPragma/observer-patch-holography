# Which marks can O and Y use to compare their clocks?

**The two independently powered pilots agree across the change of funding.** Select only the K→O marks at O and the F→Y marks at Y. Across all 48 powered histories, the exact interval for a constant number of O pilot units per Y pilot unit is **143/145 < rate < 141/139**. A rate of one gives strictly ordered dates to every recorded issue and receipt. The two pilots have different payers. Their funding is part of the apparatus. The K→O and O→Y comparison on these same histories changes from 9/8 to 3/2 when the grant program changes. [Two-way preparations](../README.md) · [One-way rate checks](../affine/README.md) · [Registered question](PLAN.md)

Allow a separate rate on each holding of the ring, fixed across the two grant programs and return controls. The vacant range is (71/72, 70/69); the occupied range is (135/137, 141/139). The ratio of occupied rate to vacant rate can be either side of one, and lies strictly between 9315/9590 and 10152/9869, about 0.9713–1.0287. These are exact compatibility bounds on the paid record order under the constant-rate description. They measure the resolution of this comparison for the two pilots. A physical gravitational frequency measurement still requires an independent reason that these are the appropriate frequency standards and a prediction from the source.

## Why one fixed weight per payer fails on the full clocks

Use every fresh incoming credit at O and Y. O receives payments from K and Y. Y receives from F, O and P. Give **each payer at each receiver its own positive weight**. A fixed conversion between the two clock units is already absorbed in those weights. Allow a separate origin for each preparation.

On the vacant ring with 2,3,3 funding and four prompt returns, **the following contradiction occurs in one notebook pair**. Number each Y receipt from the beginning of powered operation. For a Y event, the latest causal predecessor at O gives a strict lower date and the earliest causal successor gives a strict upper date. O readings below are cumulative counts written as (K receipts, Y receipts).

| Interval at Y | Payments in Y's interval | Endpoints on O's clock | Consequence |
|---|---|---|---|
| Y17 → Y34 | 9 from F, 8 from O | Y17 before O(8,1), Y34 after O(17,2) | Y elapsed **more than** the price of 9 K receipts and 1 Y receipt at O |
| Y167 → Y184 | 9 from F, 8 from O | Y167 after O(87,3), Y184 before O(96,4) | Y elapsed **less than** the price of the same 9 K receipts and 1 Y receipt at O |

The payload bytes give a stronger check. At Y, intervals 31→51 and 163→183 each contain eleven copies of byte 60 and nine of byte 61. On O’s clock the comparable credit spans are 17→29 and 88→100; each contains one byte 60 and eleven copies of byte 61. The first O span lies strictly inside its Y interval; the second strictly contains its Y interval. Even an independent price for every distinct incoming byte at each station fails on this one book. The order of the bytes within the intervals can differ.

The contradiction survives independent F and O weights, a different science weight, a different origin at each station and arbitrary outward and return delays. It assumes that each receipt occurs on the date given by its local weighted sum. The pilot-only test above dates the selected receipts and allows an intervening event to fall between marks.

## How large an error would rescue the additive reading?

Keep O's K payment as the unit and give each Y→O payment weight D. At Y give F→Y, O→Y and P→Y respective weights F, B and H. Keep the weights positive and fixed across both guides, source holdings, funding patterns and all three return controls. Date O's receipts exactly. Permit **each Y receipt** to fall within e O units of its local weighted sum plus that run's offset. The least possible errors are infima; the strict causal inequalities exclude equality.

| Model for Y’s two pilots | Sharp condition across all books | Explicit checked tolerance |
|---|---:|---:|
| Independent F and B | e > 39/86 ≈ 0.45349 | 1/2 O unit |
| Equal F and B | e > 3489/892 ≈ 3.91143 | 4 O units |

**Derivation.** At each Y event j, subtract its weighted counts from the preceding and following O bounds to give Lⱼ and Uⱼ. The origin must exceed Lⱼ−e and be less than Uⱼ+e wherever those endpoints exist. For any events i,j with the required endpoints, Lᵢ−Uⱼ < 2e. The [exact reader](read.py) lists four paid pairs and positive rational multipliers summing to 1/2. Adding their inequalities gives **e > 39/86 + (2/43)H** for independent weights. Three other paid pairs give **e > 3489/892 + (822/223)(B−F) + (245/892)H**, which gives the second bound when F=B. The reader recovers the coefficient of every payer from the original journal bytes on both widths.

To check sharpness, set H=0 temporarily. With independent pilots set (D,F,B)=(5/86,1,1/86). With equal pilots set (D,F,B)=(189/446,257/446,257/446). The largest lower origin bound minus the smallest upper bound on **each** complete book is at most twice the respective infimum. There is exactly one P receipt at Y in each powered run. Raising H to any sufficiently small positive value increases that origin gap by at most H. Thus every larger tolerance leaves strict room for an origin. The causal lower and upper dates, intersected with each new error interval, are nondecreasing down Y's notebook. Taking successively larger interpolation fractions in these open intervals assigns strictly increasing dates. The reader performs that reconstruction at the two displayed tolerances and inserts every other paid event, including the withdrawn and five-mark-delayed replies.

Run `python3 -IBS read.py` to recheck both Level 202 collar widths, both source holdings, both guides, both funding patterns and every return choice. [Prompt and withdrawn histories](../books.json.gz) · [Delayed histories](../late.json.gz)

The [finite Lean inequalities](Weights.lean) verify the lower bounds from the paid comparisons. From the RER Lean project, run `lake env lean /path/to/Weights.lean`.

The [particle team’s independent calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/17abba070a/model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/return_phase/coast/coincidence/FORK.md) excludes exact payer-dependent clocks on every individual book. The full-byte counterexample, sharp error tolerances and positive cross-program F/K comparison above test stronger and complementary claims.
