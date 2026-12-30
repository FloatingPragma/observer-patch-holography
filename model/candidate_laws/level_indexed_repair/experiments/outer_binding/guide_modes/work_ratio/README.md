# Reading two spatial modes from one point source

On the 31-station guide, a separate purchase of 51 turns per station predicts how strongly a single source excites two patterns of paid work. After 4,096 launches at either attachment, the excess in the even pattern must be between **2.3 and 3 times** the excess in the odd pattern. The four observed ratios range from **2.456 to 2.497**. Emptying the two side stations reverses both excesses even though the receiver of the first captured grant can still buy its next job at the same price. [Guide and apparatus](../README.md) · [Reader](native.py) · [Native control acquisition](acquire.py)

### 2a and 2b · What observers compare

Place one resident at each station of the line and at two side stations, attached at positions −6 and +6. An independent flat purchase verifies 51 complete turns at every line station. The two side stations make 17 complete turns each and return one payment per three received. The line stations receive one grant per turn away from the ends and attachments. At the attachments 34 supplied grants suffice for 51 turns. These are measured work prices.

Now supply a single line station with 4,096 separate launches. Each launch runs to its first vacant collector. The next restores the stocks and carries forward the workers’ doors. Each worker reports its total number of issues divided by three. Weight these reports by either the lowest even or the lowest odd spatial pattern derived from the flat work relation. Normalize each pattern to one at the launching station and subtract the 4,096 source grants. The two resulting excesses can be read from the same point campaign. The campaigns had already been archived. Their counts and closing doors are withheld from the bound.

| Mount, launch | Even excess | Odd excess | Ratio | Both side residents removed, same two readings |
| --- | ---: | ---: | ---: | ---: |
| Complete Level 3, −6 | 141.02 | 56.59 | 2.492 | −491.25, −563.70 |
| Complete Level 3, +6 | 140.43 | 57.04 | 2.462 | −492.36, −563.03 |
| Bounded Level 202, −6 | 141.05 | 56.49 | 2.497 | −492.72, −562.69 |
| Bounded Level 202, +6 | 140.39 | 57.16 | 2.456 | −491.93, −563.18 |

Both controls use the same weights, source sites, surveyed doors, grants and service law. Only the two side residents change. All 16,384 control releases use the native settlement engine. Each first collector needs one further grant to buy its next witnessed job. That common price can accompany either sign of the spatial excesses. [Level 3 control](control3.json.gz) · [Level 202 control](control202.json.gz)

### Why a partial final turn cannot spoil the prediction

Let A be the surveyed 31-site full-turn cost matrix. Its diagonal is 3, reduced by 1/3 at the two attachments, with −1 between neighbours and zero just beyond the ends. Relative to the independently measured unit loss per interior turn, the lowest even and odd modes have static deficits whose ratio lies between 2.44926 and 2.44927 by an exact Sturm count. The point-drive statistic weights actual jobs, including each unfinished last turn. Its ratio need not equal the static eigenvalue ratio.

For any chosen line filter f, solve Ah = f exactly. Extend h to each occupied side station with one third the adjacent line value and to an empty collector with zero. At a station let a,b,c be the values at its three payees in their known opening order, and let m = (a+b+c)/3. Complete turns send equal payments to all three. The contribution from the final partial turn is therefore precisely one of 0, a−m and a+b−2m. Conservation equates the filtered excess to 4,096 times h−f at the source plus these contributions over the workers. The proof sums each worker’s minimum and maximum. This gives a conservative bound for all correlated door endings, with no probability or independence assumption.

The reader first proves the odd excess positive. It then applies the bound to the even filter minus 2.3 or 3 times the odd filter, using the **same** final-turn choice for both at each worker. The two signs predict the ratio. Rounded rational filters are used in the reading and bound alike. The no-returner control predicts both signs negative before opening its flight books. The signed issues and receipts, source dose, door continuity through settlement and first collector’s purchase are checked for both arms.

**OW-31.** The measured rebate predicts a dimensionless relation between two spatial work modes of ordinary repair. A mode-selective separation energy and a transition frequency on these preparations remain open. Calling the deficits energies, or interpreting them as principal quantum numbers, would introduce an additional calibration. This measurement supports the existing Partial grade.

Run `python3 -IBS native.py` here to check the bounds and signed receipts. With the native dependencies, `python3 -B acquire.py` recomputes both control archives and compares their uncompressed contents.

[Replay the point-source comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=point-drive-work-ratio)
