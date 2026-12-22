# Measuring screen size and testing a horizon interpretation

**Observers who pool reciprocal contact records can recover which uniform screen they occupy.** Their ruler measured 4,096 and 8,192 triangle edges on the two deepest archived screens, recovering levels 12 and 13 without giving the decoder the level, cell addresses, total face count or any astronomical data. A second experiment tests whether one outside observer could read a message written in each of those cells. It identifies a class of messages that remain local through every registered service. Removing the corresponding pixels from the proposed level-202 horizon pushes the vacuum amplitude past the astronomical interval. [Local design](DESIGN.md) · [Readings](results.json) · [Precision comparison](sky.json)

## An intrinsic ruler on a prepared sphere

Two neighbors first compare their gateway port names and the two posted four-sign words, one per survey round. Starting from an oriented edge, cross to the next triangle and turn one local slot. The first return traces the triangles that meet at a corner. A five-triangle return identifies an original icosahedral vertex. Every new midpoint has six incident triangles. Traveling straight means crossing an edge and taking the opposite edge in the six-triangle circuit, until the next five-triangle return. The extraction scrambles face identities. The reader needs only the contact and cyclic order recorded on each visited triangle. This is a distributed survey of matched records. The routing and local orientation come from the supplied board. [USB extraction](acquire.py) · [Independent-of-address reader](measure.py)

| Prepared level | Matched contacts examined | Distance between neighboring five-valent corners | Independent shortest-path survey |
| ---: | ---: | ---: | --- |
| 0 | 30 | 1 | 12 exceptional corners; 30 nearest pairs |
| 1 | 120 | 2 | same twelve; 30 nearest pairs |
| 2 | 480 | 4 | same twelve; 30 nearest pairs |
| 6 | 122,880 | 64 | same twelve; 30 nearest pairs |
| 12 | 20,484 | 4,096 | one complete straight course |
| 13 | 40,964 | 8,192 | one complete straight course |

On the four entire boards, all 66 exceptional-corner pairs fall at distances $d,2d,3d$, with multiplicities 30, 30 and 6. There is a finite reason the nearest distance measures the refinement. A shortest old path of length $k$ becomes a path of length $2k$. Assign an old vertex twice its old distance from the start. Give a new midpoint the sum of its endpoints’ old distances. The resulting integer can change by at most one on any new edge, including the link between midpoints within a face. It changes by $2k$ between the old endpoints. Thus no shorter route exists. Repeating this argument from unit distance gives $d=2^L$. A straight row of midpoint triangles along an original edge reaches the adjacent original corner in exactly those $2^L$ links. The Lean proof checks the upper and lower bounds for every finite refinement step. The quiet-word control reproduces the ruler on unchanged routing. A unilateral change to a shared word fails the contact check. [Finite theorem `doubled_distance`](ScreenRecords.lean) · [Complete distance multiplicities](results.json)

## Which of those cells can send a material message?

Hold a cell’s recorded sectors fixed. If all three gateways meet the opposite sector, each external SWAP sign is fair for every polarization in the prepared sector of each endpoint. The registered updates preserve the two sectors, since each generator and hence each sum, commutator and exponential preserves them. Couple two possible within-sector messages to the same external comparison draws. The gateway marks agree. The same external updates act on the same exterior material, so the entire outside word and terminal readout agree after any finite service history. This applies on the formation’s locally prepared stocks and fixed address schedule. Native material, public marks shared at the gateway, and a separate device forwarding private picks have different communication rules. [Native update](../../../../candidate.py) · [All-service agreement theorem](../../native_signal/SignalAndCollar.lean) · [Outside decoder theorem](ScreenRecords.lean)

On a measured level-2 gateway, the native comparison produced 2,028 first-visit negative signs for **each** of two polarization messages in 4,096 paired runs. All four-visit words agreed for each paired tape. Exchanging the triplets at the sender before comparison made the corresponding counts 0 and 2,028 and changed 3,826 complete words. These are counted draws. The exact negative probabilities are $(1/2,1/2)$ on the native contact and $(0,1/2)$ on the changed control. [Paired intervention](boundary.py) · [Counted words and operator check](boundary.json)

| Level | Central children tested | Isolated by their three measured sectors | Simultaneous 99% binomial interval on held levels |
| ---: | ---: | ---: | --- |
| 1 | 20 | 1 | Complete census |
| 2 | 80 | 8 | Complete census |
| 6 | 20,480 | 2,623 | Complete census |
| 12 | 10,240 | 1,233 (12.04%) | 11.15%–12.97% |
| 13 | 10,240 | 1,296 (12.66%) | 11.75%–13.60% |

A central child and its three neighbors use disjoint port sets from the corresponding four-cell sets in other parents. Independent, fair native sector heralds therefore give exactly one fully isolated pattern in eight per central child. At depth $L\ge1$ there are $5\,4^L$ independent such tests. The chance that every central child escapes isolation is $(7/8)^{5\,4^L}$. At 202 the base-ten logarithm of that probability is approximately $-1.1980\times10^{121}$. This is a prediction about the stipulated preparation at that hypothetical depth. Its premise was checked against actual heralds on levels through 13. A distributed code that survives erasure of some cells could convey other messages. [All held strata and archive fingerprints](custody.json) · [Finite counting theorem `no_cut_fraction`](ScreenRecords.lean)

## Can inaccessible pixels reconcile the level-202 prediction with the sky?

The secondary test keeps the canonical area and horizon identifications, removes isolated cells from the horizon capacity available to an outside polarization reader and retains the full allocation on every other cell. A loss fraction $f$ raises the dimensionless amplitude from $X_0$ to $X_0/(1-f)$, where $X=10^{122}\Lambda\ell_P^2$. The 59,891 released flat-ΛCDM BAO+CMB samples put $X$ between 2.88997 and 3.04530 in their central 95% interval. Starting at $X_0=2.79729$ takes a loss of **3.21%–8.14%**, or 5.74% at the mean. The predicted loss of **12.5%** gives **3.19690**, **5.76 posterior standard deviations above** the mean. The original whole screen lies **4.28 posterior standard deviations below** it. These are offsets within a specified astronomical posterior. [Secondary test and its assumptions](ACCESSIBLE_PIXEL_TEST.md) · [Calculations from released columns](sky.py) · [Numerical results](sky.json)

There is a finite check on whether a native level-202 sample could nevertheless fall in the required interval. With independent edge mismatch bits, adjacent triangles share one bit and each has two other independent bits. Their isolation indicators have covariance $1/32-1/64=1/64$. Nonadjacent pairs have zero covariance. On a simple trivalent sphere with $C$ triangles and $3C/2$ edges this gives $\operatorname{Var}(f)=5/(32C)$. Chebyshev’s inequality bounds the chance of $f\le0.0814413$ by approximately $9.97\times10^{-122}$, using the unrounded endpoint. A further loss of equally priced pixels increases the discrepancy on this interpretation. The calculation assumes distinct gateway ports, independent heralds, a requirement that individually written polarizations be accessible, and the same calibrated pixel as the whole screen. A physical public code could use another encoding. [Finite moment identities](ScreenRecords.lean) · [Source and posterior uncertainties](sky.json)

**OW-28 remains open.** The measured ruler identifies a prepared screen without its level label. Every surveyed size obeys the same reconstruction law. A registered booking acts inside its supplied board. The finite theorem `fixed_board` shows that every sequence of such bookings preserves that board’s level. Selecting an accessible physical horizon from the records on the board is a further operation. The vacuum acceleration equation applies once that horizon and its physical capacity are identified. [Fixed-board theorem](ScreenRecords.lean) · [Capacity and acceleration theorem](../../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L399) · [Official criterion](../../../row_28/submission/CLAUSES.md)

## Reproduce

From this directory, `python3 -B check.py` independently retraces the six courses, recounts every sampled cell and recomputes both astronomical offsets using the standard library. For the instrument runs use the RER Python environment with NumPy and SciPy. The first three commands below use the portable inputs. The fourth reacquires both sides of the observed contacts from the formation USB named by `MV_ARCHIVE` and checks the SHA-256 of all source files, including the entire deep files. The Lean command uses the repository toolchain and installed mathlib. [Bounded replay](check.py) · [USB readback](usb-verification.txt)

```sh
../../../../../../../.venv/bin/python -B measure.py
../../../../../../../.venv/bin/python -B boundary.py
../../../../../../../.venv/bin/python -B sky.py
../../../../../../../.venv/bin/python -B acquire.py --hash-all
(cd ../../../../../../../Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/full_credit/ScreenRecords.lean)
```
