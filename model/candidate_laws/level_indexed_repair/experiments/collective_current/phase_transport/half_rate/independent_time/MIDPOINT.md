# One release sets a half interval on two local clocks

**2a and 2b · Level-indexed repair v0.1 · Retrospective.** Observer 65180 hears from 65157 and 65171 in turn. Does the second receipt divide the first clock's interval equally? On five free releases **yes**, if a repeated directed passage takes the same total time within a run and a priority reversal singles out coincident arrivals. Every passage can have its own unknown duration. Two comparison releases allow unequal halves.

The [earlier exterior comparison](TRANSFER.md) could place the second mark at either a third or a half. Here the observers use the signal circuit itself as well. The decisive comparisons include later payments **after the alternation fails**. No calibration has to transfer between releases.

[Observer records](passive.json.gz) · [Preparation](PASSIVE.md) · [Acquisition](passive_run.py) · [Reader](midpoint.py)

## What to read

Use the two bounded Level 202 mountings of the six-stripe passive experiment, with collars 28 and 32 and opposite scans. Also use the complete Level 5 sphere. After the opening there are no further commands. At each placement use both intake priorities. The preparation, stocks, doors and labels are supplied. The reference law eventually settles.

| Station | U | P | S | C | D | A | B |
|---|---|---|---|---|---|---|---|
| Bounded Level 202 | 65180 | 65157 | 65171 | 65183 | 65178 | 65173 | 65174 |
| Complete Level 5 | 2034 | 2045 | 1941 | 2039 | 2032 | 1937 | 1942 |

An intake is a consecutive group of receipts followed by issues. Count intakes at each station from one. Match each payment by sender, recipient, ordinal on that link and payload. Switching priority reverses the order within each intake and preserves the outgoing payments. Keep the original receipt order in each book. A common arrival date permits different positions in that order.

At U, number the payments from P and S separately. Mark $P_k$ is intake $2k-1$ and $S_k$ is intake $2k$. On either one U records **1** if C also paid in that intake, otherwise **0**. This needs only U's own book. The timing argument uses seven books. A route such as USU starts with an intake at U, follows a payment from the ensuing burst to S and then S's reply in its ensuing burst. The return is an actual receipt at U.

## Four comparisons within one history

Assume that payments reversing order with priority arrived together and that each directed passage $XY$ from intake at X to receipt at Y has positive fixed duration on the routes used. This duration includes local response. It can differ between opposite directions. Allow separate time units and origins in every history. This comparison uses no date of a simulator visit.

Starting at $P_k$, USU reaches $S_k$. Starting at $S_k$, UPU reaches $P_{k+1}$. Write the respective gaps as $R=US+SU$ and $L=UP+PU$. We use all these returns through $S_{22}$ at Level 202 or $S_{13}$ at Level 5.

Use zero-based opening numbers in the [archive](passive.json.gz). Take $i=5$ for 1 and 12, $i=6$ for 54, 71 and 84, and $i=1$ for controls 2 and 14. Use $(j,k)=(14,22)$ on the patches and $(8,13)$ on the sphere.

1. UCU from $P_i$ also reaches $S_i$. Hence $UC+CU=R$.
2. Start from $P_i$ at U and intake $2i-1$ at D. The payments UC and DC arrive together at C. The routes USB and DAB arrive together at B. Subtract the two coincidences to eliminate the unknown difference between starting dates. This gives $DA+AB-DC=US+SB-UC$.
3. From intake $2k-1$ at C the payment CU reaches $P_k$. CDAB and CUSB end in one intake at B. Thus $CD+DA+AB=CU+US+SB$.
4. From $P_j$ the route UCDCU reaches $P_{j+1}$. Hence $UC+CD+DC+CU=R+L$.

The second and third equalities give $CD+DC=CU+UC$. The first and fourth now give **$R=L$**. For example, in opening 1 on a patch the early comparison starts at U and D on their ninth intakes. In the late one, C's intake 43 leads to U's primary mark 22. The argument uses only differences of dates of events on the specified routes. Only the receipt and payment matches need to survive the change in priority.

**Tolerance.** If each actual passage is within $\epsilon$ of its directed value, the four equality errors are bounded by $4,6,6,8$ times $\epsilon$ respectively, for exact ties. The bound on $|L-R|$ is $28\epsilon$ by using the first equality twice. Two observed adjacent gaps therefore differ by at most $32\epsilon$. The records alone supply no such physical error bound.

## What happens to the phase?

Read both clocks in order at U. The five alternating openings are exactly the switches in the [earlier panel](PASSIVE.md). The table counts consecutive matching **individual marks** from release, then the next mark fails. These lengths were found on the archive. Both priorities give the same lengths.

| Opening | Repeated word | Each Level 202 mounting | Level 5 |
|---|---|---:|---:|
| 1, 12 | 1100 | 25 | 13 |
| 54, 71, 84 | 0011 | 23 | 15 |

For $q=2b-1$ on those prefixes, $q_{n+2}=-q_n$. The sampled period is four equal gaps. From $P_j$ up to but excluding $P_k$ the same detector reads **10** repeatedly, a period of two gaps on the same scale. Even controls 2 and 14 pass the midpoint test, yet start **110101**. Equal spacing alone does not explain the alternation. A continuous frequency can still alias on these samples. No independent rest energy or value of the action unit follows from this comparison.

## Two timing controls

The reader checks consistency on internal links delivered in the first $2k$ intakes at each of the seven stations, stopping at $2k-1$ at D, the last intake there used in the comparison. Give intake $m$ date $4m$ at U, D and B, and $4m-2$ elsewhere. Every matched passage from a positive intake in this panel takes two units. This assignment is only an existence check. The proof allowed a different value on every direction.

On controls **0 and 5**, U reads **10** throughout the panel. Move each secondary intake at U one unit earlier. The passage SU now takes one, UP takes three and every other measured passage still takes two. The same records permit gaps **3 and 5** as well as **4 and 4**. In the seven midpoint cases the change would make at least one directed passage vary. If durations can change with the input, a shifted secondary mark is possible there too. This is the main remaining timing premise. The calculation covers the seven-station comparisons only, with no claim about the rest of a sphere or a split between handling and travel.

Run `python3 -IBS midpoint.py` here. It checks the archived digest, both priorities, the four equalities by their matched payments, their symbolic cancellation, the phase lengths and the timing controls. The nine openings are selected comparisons among 96. The two mountings repeat a design.
