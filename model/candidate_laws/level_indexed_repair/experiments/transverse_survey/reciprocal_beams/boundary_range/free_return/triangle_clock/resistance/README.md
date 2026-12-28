# What distance do observers infer from the work of a returning signal?

Give observer 13 another 512 units. Every working home forwards the payments through its ordinary rotating doors until they reach the outlet. On opening 1501, placement 0, **13 counted 1,127 new arrivals and issued 1,639 payments**. Its incoming clock advanced from 1910 to 3037. Observer 47 counted 877 arrivals and 51 counted 629. Knowing its own admission lets 13 account for the 512 extra issues without assigning the other observers a time. The twelve working homes and catchers each took a turn as donor, in fresh continuations of the same source preparation. [Plan](PLAN.md) · [Native local words and issue counts](measured-books.json.gz)

Let Cᵢₛ be the new credits at home i for N grants admitted at s. The observer's work response is Hᵢₛ=(Cᵢₛ+Nδᵢₛ)/(3N). Every run clears, so the numerator equals the actual number of new issues at i. For two homes compare how much work returns there when the same grant is first placed at either one. The symmetric comparison is Dᵢⱼ=Hᵢᵢ+Hⱼⱼ−Hᵢⱼ−Hⱼᵢ. We test D as a *squared* distance in units of paid response. The two directed counts can differ at finite exposure.

## Two rulers on the same contacts

The earlier terminal instrument kept the first payment that hit an outside observer. Its slow detector contrast gave zero for all six local mean-position residuals and ¾ for the squared separation 13–51. In this experiment all twelve homes continue to forward the payments. Each unit can revisit several of them before leaving the preparation. [Terminal comparison and thirty registered pairs](../../../six_receivers/range_test/README.md)

| Source and cumulative dose | Squared response distance 13–51 | Smallest and largest of the six star residuals |
|---|---:|---:|
| 1501/0, 8 | 5/4 | 65/24 to 37/12 |
| 1501/0, 64 | 31/24 | 569/192 to 583/192 |
| 1501/0, 512 | 497/384 | 4603/1536 to 4613/1536 |
| 1502/0, 512 | 1991/1536 | 4601/1536 to 1539/512 |
| 1502/3, 512 | 1991/1536 | 767/256 to 577/192 |
| Common large-dose limit | between 1.29327 and 1.29329 | exactly 3 at each home |

For a home with three neighbours, its star residual is three times the sum of its squared ranges to them minus the sum of their three mutual squared ranges. In a Cartesian realization this is the squared length of three times the centre position minus the sum of its neighbours’ positions. The previous near-to-far transfer requires zero. At dose 512, the measured far-to-near area ratios are 1.44858, 1.44702 and 1.44737, respectively. The limiting ratio is certified between 1.44834 and 1.44837. The slow terminal instrument gives 3. [All local clocks, star checks, areas and held distances](readings.json)

## Why the star residual goes to three

Let L be three times the identity minus the symmetric adjacency matrix of the working homes. The outlet absorbs each payment and has potential zero. A donor with k issues sends either ⌊k/3⌋ or ⌈k/3⌉ down each door. Relative to k/3 each door count differs by at most ⅔. At any interior observer j, summing the three incoming errors gives a number rⱼₛ of magnitude at most two. Clearing implies (LH)ⱼₛ=δⱼₛ+rⱼₛ/N. For an interior working star let w=Leⱼ. Expanding the six pair comparisons makes its star residual wᵀHw, even when H is asymmetric. Substitution gives **|star−3| ≤ 12/N**. From the fifth admitted grant onward this ruler cannot have zero residual at any such star. This bound applies at every source placement with these contacts and a complete clearance. [Checked finite identity and error bound](Star.lean)

The donor’s own admission is essential to that test. If every home uses only the increase of its incoming clock, the response matrix loses I/3. The residual loses exactly four because w has one entry 3 and three entries −1. Every 64- and 512-dose raw-credit residual is strictly negative. Squared Euclidean distances cannot give a negative star residual. All thirty registered pairs and the raw-credit control are reconstructed from the bilateral words. [Independent reader](read_resistance.py)

The large-dose limit follows on this finite roster. Every home can reach the sink. The grounded L is positive definite and its inverse G has nonnegative entries by the discrete minimum principle. Since every entry of LH−I has magnitude at most 2/N, |Hᵢₛ−Gᵢₛ| ≤ (2/N)ΣⱼGᵢⱼ. Thus D tends to the usual effective resistance Gᵢᵢ+Gⱼⱼ−2Gᵢⱼ. The check for unequal finite directed responses uses their measured symmetric combination. The graph and outlet determine this limit for every initial source setting on the same roster. Entropy-dependent proper area would require an independently calibrated change in the geometry or a different observable.

## What spatial interpretations survive?

All twelve donors and twelve receivers also give all 66 pair comparisons. The exact rational Gram matrix of eleven displacements from 13 has eleven positive pivots at every tested dose and placement. Even the five observers 13, 4, 15, 30 and 47 require four independent displacements to represent all their measured squared distances by straight Euclidean ranges. A common positive change of units preserves this rank.

A finite tolerance can test this conclusion using just these five observers. The graph satisfies L≤6I by pairing the ends of each working edge in its quadratic form. Consequently G≥I/6. For any five hypothetical points in three Euclidean dimensions there are coefficients αᵢ summing to zero with Σαᵢ²=1 whose weighted sum of positions vanishes. Their squared-range table then satisfies ΣᵢⱼαᵢαⱼDᵢⱼ=0. For the limiting resistance table the same sum is −2αᵀGα ≤−⅓. On five zero-sum coefficients, (Σ|αᵢ|)²≤24/5 by Cauchy–Schwarz on the positive and negative parts (the largest possible group-size product is 2×3). Each diagonal range is zero, so errors of size ε per off-diagonal squared range can change the sum by at most 19ε/5. At least one squared range must therefore differ from any simultaneous straight 3D account by **5/57** in the limiting instrument. The largest certified error of any 512-dose pair on the three tested preparations is below 0.00413. Even on these finite records one squared range must differ by more than **0.0835** in the same units.

This excludes a direct flat, straight-range interpretation of the paid response. A three-dimensional effective geometry could produce a nonlocal transport measurement of this kind, or fit independently measured light ranges. The relaying protocol, actual unit admissions and common absorbing outlet are part of the experiment. Local proper ranges, physical stress, and curvature still need an independent observer calibration.

## Reproduce the comparison

Run `python3 -IB shoot.py` using the simulator environment for all 108 funded exposures. At each boundary the archive stores the twelve local clock words, the incident neighbours’ issue and receipt words, and the whole working roster’s issue totals. The reader checks paired payloads and their order on both ends of each detector door. From the source hands and issue totals it verifies conservation at all 6,426 homes and exactly N payments to the absorbing outlet.

The independent calibration uses `python3 -IB green.py` with SciPy. It solves the graph equation before rounding the twelve columns. `python3 -ISB read_resistance.py` uses only the standard library. It verifies those rounded columns against the measured roster and the earlier positive barrier vector: if |Lz−eₛ|≤δ and Lb≥β>0, the two vectors z±δb/β enclose the true column componentwise. The interval extends to all quoted distance and area bounds. The rotor star bound and the measured Gram pivots use exact integer or rational counts and require no sparse solve. [Measured contact roster and barrier](../../../../../../local_service/screening/level202/README.md)

## Does the source change either work triangle?

Repeat the twelve-donor experiment at each of sixteen source placements on opening 1502, then on the held opening 1501. Four named homes record the source bits. For each placement, use the same squared-range definition and calculate the triangle area before averaging. Vary the source mixture by giving each placement weight (1+t·sign)/16, with sign +1 on even and −1 on odd parity. The derivative of the mean area is the signed sum of the sixteen areas divided by sixteen. The ranges and the work unit stay fixed in this comparison. [All 1,152 native exposures](panel-books.json.gz) · [Exact square-root enclosures and placement readings](panel-readings.json)

| Opening and triangle | 8 grants | 64 grants | 512 grants |
|---|---:|---:|---:|
| 1502, near | −0.0008697233 | 0 | 0 |
| 1501 held, near | +0.0008908064 | 0 | 0 |
| 1502, far | 0 | 0 | +0.000007557879 |
| 1501 held, far | 0 | 0 | −0.00000005847 |

The zero entries cancel exactly. At the doses where a slope resolves, its sign changes between these two openings. Giving each measured placement the same weight under both source parities makes all six comparisons zero per opening. At large dose the common Green matrix fixes both triangle areas separately. Its source derivative vanishes exactly. Thus on these preparations this work-area instrument gives a small finite contraction or expansion depending on the opening and exposure. It supplies no stable signed proper-area response to the source. [Cold area reader](read_panel.py)

## Recovering the first exits while all twelve observers forward

Can observers recover the earlier first-exit experiment without catching the payments as they pass? Six outside observers each admit N units. Every observer forwards payments as usual. The six outside issue books record a 6×6 calibration matrix B. The six inside books record a second matrix U in the same work units. Each donor counts its own admission. Compute T=UB⁻¹ from the measured books alone. Its entries are signed linear comparisons of ordinary funded runs. All six outside patterns were independent on all 96 tested opening, placement and dose combinations. [Exact reader](boundary_transfer.py) · [Measured comparisons](boundary-readings.json)

Predict the number that each outside home would keep in a separate first-exit experiment with forty entries into the ring. Multiply each entry of T by 40 and round to the nearest integer. On the two full source menus, the archived first-catch runs have six outside donors per placement, each delivering forty entries through its adjoining ring home. There are also 32 independent launches at home 13 on openings 1499 and 1500. Those are distinct recorded experiments. The earlier catch result was already known when this comparison was designed. [First-exit detector books](../../../six_receivers/books.json.gz) · [Direct launches and held first exits](../../../six_receivers/range_test/held-books.json.gz)

| Forwarded grants per calibration donor | Placements predicting every one of the 36 catch counts | Largest error in any transfer entry | Placements predicting all six direct counts at 13 on the two held openings |
|---|---:|---:|---:|
| 8 | 0/32 | 0.14183 | 0/32 |
| 64 | 16/32 | 0.01769 | 24/32 |
| 512 | 32/32 | 0.00202 | 32/32 |

The errors shown are upper bounds rounded outward. At 512, 13 predicts **18, 7, 3, 2, 3, 7** at outside observers 24, 1, 28, 51, 70 and 45. All thirty-two held launches of forty units return that vector. Simply scaling each inside row to total one gets only 12 of the 36 counts right at every 512-grant placement. At dose eight T can contain negative entries. We retain those readings and the departures of row totals from one.

**Why the independent instruments agree.** The only three neighbours of each ring home are its two ring neighbours and its matching outside home. Let A have diagonal 3 and entry −1 for each of the two ring neighbours. For outside donors the ring has no admitted source. Hence at large dose its work matrix satisfies AU=B. The outside block of the grounded Green matrix is positive definite, so T=A⁻¹. The same A⁻¹ gives the ideal first-exit probabilities from entries into the ring. The earlier independent first-exit experiment has exactly forty entries per row and balanced turns at each ring home. Its row probabilities obey the same equations. Therefore the earlier slow comparison with held squared distance ¾ and far/near area ratio 3 is also recoverable from unshuttered work on this common six-home ring. It describes the transfer between the inside and outside detector patterns. The absolute return-work distances above answer a different observer question. [Measured first-exit modes](../../../six_receivers/README.md) · [Range implication](../../../six_receivers/range_test/README.md)

At finite dose write E=AU−B. The three doors give |Eᵢⱼ|≤2/N. A⁻¹ has nonnegative entries and each row sums to one, so the largest entry error in column j of T is at most (2/N)Σₖ|(B⁻¹)ₖⱼ|. The measured outside calibration bounds every entry error by 0.010335 at dose 512, below the half-count tolerance 1/80. This already guarantees correct rounding for these balanced forty-entry trials. Using the actual local residuals tightens the uniform bound to 0.003917. Neither calculation uses a distance standard or measures a proper area of spacetime.

For the full survey, run `python3 -IB panel.py` in the simulator environment, then `python3 -ISB read_panel.py` and `python3 -ISB boundary_transfer.py`. The panel acquisition independently checks all bilateral ticket words before storing the per-door counts and the differences from the original opening's whole-graph issue totals. In one shared-host replay the native full panel took 401 seconds and the two standard-library readers took 17 and 5 seconds respectively. The smaller three-preparation native test above took 13 seconds.
