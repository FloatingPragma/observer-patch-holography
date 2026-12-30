# Four identical turns at observer 163

**Observer 163 receives from 184 at local credits 1, 4, 7, 10 and 13.** The same six contacts recur four times, with the same five marks on every payment. Yet a chain of 10 matched transfers joins the first two arrivals, and a chain of 1,508 joins the last two. The longer chain contains every directed contact of the shorter with at least the same multiplicity.

This is level-indexed repair v0.1 on a complete settled Level 2 sphere, placement one, stock four, door seed 4129. Admit three more grants at 163 alone. All credit numbers below start at that cut. The [forecast](OVERLAP_PLAN.md) covered every working purchaser. We selected 163 after scoring and opened the other books on a replay. The final law remains open.

## 2a · What the two clocks agree on

Pair each payment by its endpoints and ordinal. In the table a sender gives its receipt count just before paying. A recipient includes that receipt.

| Same five payments | First | Second | Third | Fourth | Fifth |
| --- | ---: | ---: | ---: | ---: | ---: |
| 184 sends to 163 | 2 | 5 | 8 | 11 | 14 |
| 163 receives from 184 | 1 | 4 | 7 | 10 | 13 |
| Depth from the launch, in matched transfers | 4 | 14 | 212 | 688 | 2,196 |

The first two pairs fix the affine conversion by subtracting one. All three remaining pairs pass the [two-anchor comparison](../../../../../../../Lean/Time/ClockComparison.lean#L168). Immediately downstream, after excluding the launch, 163 pays 166 at credits 1, 4 and 7. Observer 166 receives on 4, 5 and 7. The first two would predict 6 for the third.

Between consecutive payments from 184, observer 163 pays 166, receives from 166, pays 228, receives from 228, pays 184 and receives from 184. Neither the repeated word nor its affine agreement across one contact establishes a uniform duration.

## 2b · An independent check from the other books and 163

An intake is a consecutive group of receipts. All workers have one resident before admission. Only three extra units exist and the service can spend three. Hence every intake immediately funds exactly its own width in issues. No busy worker can skip that payment. Group the intakes directly on the signed pages and join them by matching issues and receipts, including all five bits. This step uses the full set of cooperating books. It does not assign individual units to issues within a group.

The short chain runs through

    163 → 166 → 163 → 228 → 163 → 184 → 173 → 184 → 191 → 184 → 163.

For the last interval the [checker](overlap.py) finds a forward chain through 1,508 payments and checks the inclusion of the ten directed links above. The endpoint intakes are single receipts. In a description assigning one date per intake and a repeatable positive delay to each directed passage, the last interval must exceed the first. Even without repeatability, equal durations would require the largest passage delay across the two chains to be at least **150.8 times** the smallest. Otherwise ten of the longest cannot span 1,508 of the shortest. This argument needs no calibration from the opening. It does assume positive, additive differences of the intake dates along those chains.

## 2b · A short calibration on the same sphere

We can say more under the [fixed contact hypothesis](../../../collective_current/flight_clocks/contact_clocks/CLOCK.md). Use one effective delay per direction from an intake to the next intake it immediately funds. This includes processing. Give the initial outgoing burst at each station a common local origin for its three issues, with the same effective delays as subsequent immediate payments. Each station can have a different origin. These are hypotheses about time.

Divide the stations by whether their first entry is an issue or receipt. Read the following from the opening records. The verifier checks the first bursts and repeated payments in both books by side, ordinal and payload.

- At each issuing starter u, write s(u) for the initial origin and b(u) for the first intake date. It pays all three doors at opening.
- Each receiving starter v gets a payment from every working neighbour in its first intake at a(v). It pays all three doors immediately, so every adjacent u receives that reply at b(u).
- For each u that repeats its payment after this intake, v records the repeat at its second intake c(v). Hence c(v) − a(v) = b(u) − s(u). Join two issuing starters when their repeats reach the same second intake.

This last graph is connected on each of the five openings. All b(u) − s(u) therefore have a common value 2λ. Even where a repeat is missing, both original payments are present. On every working bond the two delays are a(v) − s(u) and b(u) − a(v). Put φ(u) = s(u) and φ(v) = a(v) − λ. For either direction the delay is

    d(i,j) = λ + φ(j) − φ(i).

This form leaves the time unit and local origins free. If the calibration persists on the later release, offsets cancel between any two arrivals at the same station. The four intervals in the table then measure **5, 99, 238 and 754** in units of one return 2λ. They follow from the differences of the depths. All paths to each intake agree in depth, checked on every signed transfer of the five replays. The weaker strict comparison above survives dropping the transfer of the opening calibration.

**What the fit cannot establish.** Fixed processing plus travel, an intake date shared at the available resolution and transfer across changes of load need independent tests. Even with reciprocal travel, a quarter unit spent travelling and three quarters processing give the same total as the reverse split. The [handling ambiguity](../../../collective_current/flight_clocks/contact_clocks/widths/wire/FLIGHT.md) survives. A physical measurement of proper time or rest energy does not follow.

## 2a · Predicting the books even when the arms meet

After the [independent arms](FORK.md) cross, both spend from the same sequence of exits. Start at the successor of each station's last recorded issue before the release. All five labels already appear on each such issue and remain present. Give the dose to one buyer. For the first j issues at u, let R(u,v,j) count how often its cyclic list pays v. Put D(u,0) equal to the dose there. The cumulative number of issues justified by at most h + 1 transfers is

    D(v,h+1) = dose(v) + sum over working u of R(u,v,D(u,h)).

Each arrived grant permits one more issue. By induction the increments list the earliest sufficient receipts for each issue. Since at most three units move and every contact switches lanes, these increments also give exactly the successive intakes, with local priority sorting each group. A collector contributes no issues. The [calculation](overlap.py) expands the new issues only. This is a consequence of the service rule using pooled opening data. It requires no fitted delay or service timestamps. Depth alone has no physical time unit.

| Complete level and seed | Working bonds | Repeated in calibration | Dose | Buyers | Correct entries |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0, 1477 | 54 | 52 | 2 | 38 | 474 |
| 1, 1477 | 234 | 232 | 2 | 158 | 2,550 |
| 2, 1477 | 954 | 952 | 2 | 638 | 10,600 |
| 2, 2026 | 954 | 954 | 2 | 638 | 9,340 |
| 2, 4129 | 954 | 952 | 3 | 638 | 16,992 |

All **39,956** entries agreed byte for byte with the purchaser's complete release record. The first four panels compare with previous records, including the 75 errors of the independent-arm approximation at Level 2. Only the last panel is a new prediction. No claim is made for doses above three. The native acquisitions repeat both service enumerations. Repeated entries are dependent.

Run `python -IBS overlap.py` for the checks, `python -IB opening_fork.py` for all purchasers and `python -IB witness_fork.py` for the pooled replays. The opening archive includes a full tape digest per preparation.

| Records | SHA-256 |
| --- | --- |
| [Opening and purchaser](opening.json.gz) | `d5105954148679e253b4b402115bb87dab6ecf2361bbdc63f4fe1a76dbadbc9a` |
| [All cooperating books on five releases](witness.json.gz) | `a40092865ee9687ffea6311840c36d208c574660d9c3ba9a4e7ec7ef7c7491bb` |
