# When three nested intervals count a shell

**On the 1235 guide the same schedule can give a negative apparent shell count or the exact positive population.** Choosing intervals whose durations are multiples of three removes this ambiguity. The recovered numbers count scheduled holder reports. They stay fixed across the neutral preparations.

[Registration](path_volume.md) · [Count calculation](interval_phases.py) · [Records](interval_phases.json) · [Independent causal graph](test_interval_phases.py) · [Finite identities](IntervalPhases.lean)

## 1 · Which events can influence a later report?

Use the seven holders in the [position experiment](path_memory.md), Level 202 r13952, entry 1235, release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is an analysis of the follow-up appointments. Each holder records one continuing entry per write, including waits. Match the starts of the repeated preparation. On each step a holder's next entry depends on its previous one and, for active contacts, on the partner's previous entry. Count an entry once by holder and local index. This consultation order records possible dependencies. Physical causal reach and proper duration require calibration.

X, holder 1370899760, specifies two of its records. Count entries between them in the order, including both endpoints. At midpoint 63 and half-widths 3, 4 and 5 the counts are 10, 21 and 23. Their second difference is **−9**. Moving the midpoint to 62 gives 10, 12 and 38. The mean over 62, 63 and 64 gives 10, 18 and 28. The phase of the first contact explains the sign change.

## A shorter comparison

Hold the earlier endpoint fixed and add three writes each time. Let N count complete periods. On a path of d positive edges let L and U be the first and last available step starts on the edge out of the central holder. The gaps between successive outward edges are 1 or 2. The corresponding return gaps are 3 minus those gaps. The first arrival is at L plus the outward gaps plus one. The last usable entry is at U minus the reverse gaps. Because U−L=3(N−1), the number of included entries is 3 max(N−d,0). The central holder gives 3N+1. This is independent of initial phase. At N=0 only the single central entry counts.

| Centre | Inclusive counts at N=0,1,2,3,4,5 | Numbers at depths 1,2,3,4 |
|---|---|---|
| X | 1,4,10,22,40,61 | 1,2,2,1 |
| 3 | 1,4,16,34,55,76 | 3,2,1,0 |
| 4 | 1,4,13,31,52,73 | 2,3,1,0 |

Three consecutive counts give one shell by second differencing and dividing by three. No charge, sign or entropy outcome enters. A response that changes solely because of contact phase cannot be taken as a change of curvature.

## 2a → 2b · What would give a physical comparison?

Use one central observer's calibrated clock and distinct matched events. On a static survey let half the round-trip delay to cell i be dᵢΔ/2 on a grid, with clock rate sᵢ relative to the centre. At central duration NΔ the available local duration is sᵢΔ max(N−dᵢ,0). Suppose the underlying events have a common mean rate g per proper volume per local duration throughout this survey. Let eᵢ>0 be the relative detection efficiency on that cell. Correct the mean report count by dividing each contribution by eᵢsᵢ. With a constant endpoint offset b the result has the form

    C(N) = b + Δ Σᵢ mᵢ max(N−dᵢ,0),      mᵢ = g vᵢ,

where vᵢ is rest volume. [Lean](IntervalPhases.lean) proves that the forward difference divided by Δ gives the total weight through depth N and the second difference divided by Δ gives the layer at N+1. The claim is exact for this grid. A delay inside a grid interval splits weight between adjacent layers. If each count has absolute error at most ε, these differences have errors at most 2ε/Δ and 4ε/Δ.

**The absolute rate can cancel.** On each arm include a reference cell of independently unchanged positive volume v*. Divide both estimates by its corrected count per duration g v*. Even if the common rate differs between arms the two ratios give the enclosed and shell volumes in units of v*. Match the first ratio before comparing the second. Require a resolved positive denominator and propagate its uncertainty. Relative efficiencies can be inferred from ratios on identical overlapping exposures if each reporter detects a stable fraction of the same stream. Verify on unused overlaps and avoid double counting. A common calibration of the clock, positions and exposure remains necessary.

**A control that reverses the result.** In a synthetic example let v*=1. Through depth 1 both surveys contain volume 5. One has weights from volumes (2,3,4) and common rate 5. The other has volumes (1,4,3) and rate 7. The test recovers a shell decrease from 4 to 3. Replacing the second outer volume by 6 and its local rate by 7/2 leaves **every count unchanged** while reversing the volume response. Requiring the same exterior letters would leave this ambiguity.

To infer an area, independently determine proper shell thickness and bound variation across it. Volume divided by thickness gives a mean area. A point value requires a controlled limit or another theorem. A fixed-volume comparison must match the actual boundary or bound the residual mismatch. The [marker experiment](shell_events.md), [clock and pair comparison](order_area.md) and [local density test](five_centres.md) give related ways to check those assumptions. The [recorded primary intervals](diamond_capacity.md) and the appointment counts here do not establish physical exposure. The [charge test](first_charge.md) calibrates the neutral reading independently. The common-source physical response is still open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.interval_phases` from RER. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/IntervalPhases.lean`.
