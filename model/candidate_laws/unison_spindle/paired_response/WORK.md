# Can the work of moving one unit govern the next exchange?

**Yes for an odd contact in a modified rule.** Use the two opening readings at that contact. The same unit that changes the field now meets resistance from the field. Receivers can measure both effects on the same transfers. The rate follows from a choice of local balance, the precision of the existing meters and a maximum entropy condition. Neither original Unison Spindle nor original Unison Loom has this response. The final law remains open.

[Plan](PLAN.md#follow-up--make-the-cost-of-a-transfer-govern-its-motion) · [Rule](work.py) · [Inbox audit](work_packets.py) · [Collider check](work_delivery.mjs) · [Measurements](work_read.py) · [Tests](test_work.py) · [Replay](README.md#replay)

## 1 · Substrate

### Start from an observable exchange

A vacancy beside a single, or a double beside a single, can stay or swap. Let $s$ be the upper address's entering load minus the lower one's. On these odd contacts $s=\pm1$ and the lower gain $f$ is zero or $s$. A move adds $s$ to the central field $e$ before the loop kick. The [action](../../unison_loom/ACTION.md) assigns kinetic cost $e^2/12$ to that component. A move costs $(s e+1/2)/6$. This includes the work of adding the unit itself. The algorithm never reads $e$.

**Which balance?** Use the existing opening mean $O$ and half-difference $Z$. Given $e$, these are independent normal reports with means $e,0$ and variance three each. Compare the likelihood of reporting zero mean before and after the hypothetical move. Their ratio, after over before, is $\exp[-(s e+1/2)/3]$. Require this same ratio for the two local move probabilities with the field held at the respective values $e$ and $e+s$. Thus the log ratio equals minus twice the kinetic cost. Using this likelihood as a reference is a design choice.

This reverses just the unit transfer. It freezes the other influences. A later return encounters other contacts, the loop kick and new records. The whole repair is irreversible, as the loss of a vacancy and double already shows.

### Why the threshold contains one

Put $u=s e+1/2$ and $y=sO+1/2$. Let $a(y)$ be the chance of a move given this reading. Require that a move needs the ordinary contrast to offer it, $s Z>0$. Hence $0\le a\le1/2$. The mean move rate $p(u)$ is $a$ convolved with the centred normal density of variance three. Demand $p(u)=e^{-u/3}p(-u)$ for every real $u$.

In the reverse integral substitute $-1-y$ for its integration variable. Completing the square gives the convolution of $e^{-(y+1/2)/3}a(-1-y)$ with the same density. The two inputs agree almost everywhere. Indeed, multiply their difference by $e^{-y^2/6}$. The resulting integrable function has a bilateral Laplace transform zero for every real argument. Both inputs grow at most exponentially, so the transform is entire and also vanishes on the imaginary axis. Fourier uniqueness gives the assertion.

Thus $a(y)$ is bounded by both $1/2$ and $e^{-(y+1/2)/3}/2$. Their pointwise minimum satisfies the required reflection. Binary entropy is strictly increasing up to $1/2$, so this is the unique maximum of the conditional move entropy up to null sets within this class. Given a choice to accept larger favourable contrasts first, the repair becomes

$$
\text{move if}\quad
\operatorname{erfc}(s Z/\sqrt{6})<\exp[-\max(0,sO+1)/3].
$$

The left side is uniform on $(0,2)$ before seeing the contrast. The comparison uses no extra draw. It keeps reversal of endpoint names a symmetry because $s,O,Z$ all change sign. The additional half in the threshold is the [Gaussian noise penalty of Ceperley and Dewing](https://arxiv.org/abs/physics/9812035). Dropping it breaks the integrated ratio. Direct integration yields

$$
p(u)=\tfrac12\left[\Phi((-u-1/2)/\sqrt3)+e^{-u/3}\Phi((u-1/2)/\sqrt3)\right].
$$

**What remains a choice?** Balance with $\exp(-b u)$ for $b>0$ would instead give $\tfrac12\min(1,\exp[-b y-3b^2/2])$. The zero-report reference chooses $b=1/3$. Local entropy alone leaves $b$ free. Neither the global A3 condition nor the quantum instrument has been derived. The hand still turns using the original contrast, even on a rejected offer.

### Why settlement survives large circulating fields

A uniform lower bound on every swap fails here. Instead use the [central balance](../../unison_loom/BALANCE.md). At each opening on a connected sphere of $n$ homes, $D e=q$ with $q$ the change in loads since preparation and $|q_i|\le2$. The two test pulses have zero divergence. From home $i$ to neighbour $j$ draw an arrow when the field signed for a **gain at $i$** is at most $2n$. Every nonempty proper subset has an outgoing arrow. Otherwise its total signed boundary field would exceed $2n$, contradicting the sum of its $q_i$. The set reachable from any vertex is therefore the whole sphere.

While both marks exist take a shortest directed path from any vacancy to any double. Its interior contains only singles. Hold every odd contact except for advancing the vacancy by one edge per write. A strict repair anywhere already gives progress. Otherwise the advance is a permitted odd move until the last meeting, which forces a strict repair. This path argument bounds probabilities. It gives no itinerary to the repair.

Each write changes a component by at most one from the transfer and less than two from the two loops. Indeed $|g|\le12/5$ for the central loop combination and each coefficient is at most $2/5$ in magnitude. The single pulse adds at most two. Over $n$ writes the required signed field on the initially chosen path stays below $5n+2$. Each required move has conditional probability at least $p(5n+5/2)>0$ because $p$ decreases. Each hold has probability at least half. The product over at most $3n^2/2$ contacts gives a positive uniform lower bound for a strict repair within that block at fixed $n$. Iterating the bound and using the finite initial number of pairs proves almost sure settlement in the ideal independent draw model. This gives no practical runtime estimate or guarantee for every deterministic draw stream.

## 2a · What the receivers measured

Homes 0 and 79 on level 1 and homes 0 and 319 on level 2 check the same active histories at the [registered bookings](PLAN.md#follow-up--make-the-cost-of-a-transfer-govern-its-motion). There are 20 quiet preparations with each hand and 12 level 2 preparations with both pulse signs and each hand. All 88 runs reached their own seals. The manifest SHA-256 is `6bb3748c4c554b21f2b8c9a6ec0c3cafa4d6425e1c65da137f641c3b13d04246`. The [Spindle](spindle.jsonl) and [Loom](../../unison_loom/paired_transport/loom.jsonl) receipts keep the work experiment separate. Transfer evidence is identical across hands and counts once. Pooled evidence combines preparations. No individual receiver has all these histories.

**Work response.** Withhold $Z$ and the outcome. The entering loads depend only on earlier choices, so forecast from $s,O$. Each fixed rival gives a likelihood ratio test on successive choices, including stopping at consent. Use a threshold of $\log(1000)$ for log evidence. The log ratios below compare with an unconditional fair choice, dropping the noise penalty, and reversing just the sign of the field term.

| Quiet contacts | Eligible | Moves | Fair | No penalty | Reversed |
|---|---:|---:|---:|---:|---:|
| Level 1 vacancy | 1,459 | 555 | 90.44 | −0.76 | 239.53 |
| Level 1 double | 1,520 | 581 | 109.82 | 4.64 | 283.19 |
| Level 2 vacancy | 28,241 | 10,247 | 2,199.68 | 143.37 | 4,874.30 |
| Level 2 double | 22,945 | 8,230 | 1,870.58 | 112.07 | 3,987.98 |

The registered pooled comparison discriminates all three rivals for each mark. Level 1 alone leaves the correction unresolved for both marks.

**Weak response on a single seam.** Freeze the entering pair. Differentiate its expected gain with respect to the opening central field. The derivative of the acceptance probability is zero on the saturated side. Away from the join its derivative with respect to $O$ is $-s a(y)/3$ on the other side. The join has probability zero. For $M$ indicating a move,

$$
-\partial_e\mathbb E[f]=\mathbb E[M\,{\bf1}_{sO+1>0}]/3
=-\mathbb E[f(O-C_{\rm prev})]/3 .
$$

The second identity follows by differentiating the Gaussian density. The preceding close independently measures this opening field. Use zero at the first contact. The rule never uses the closing noise. These two estimates use different features of overlapping data. The first uses the proposed rule. The second uses the noise model and the available independent meter.

Let $N$ count eligible appointments, $H$ count the moves on the unsaturated side and $A$ sum the conditional hit probabilities just before the fresh reports. The target is $A/(3N)$ on that path. The exponential $\exp(\lambda H-(e^\lambda-1)A)$ is a nonnegative supermartingale by the conditional Bernoulli generating function. Invert it at 2,000 with $\lambda=\pm0.1$ and intersect with $[0,1/6]$ for the slope. For the second estimate test the null of independence of the gain from the fresh mean and previous closing errors. Reveal the unused closing error at this appointment. Under this null each term in the unnormalised sum is centred normal given its weight, of variance $2f^2/3$, halved at the initial opening. Use the [normal mixture test](BOUNDARY.md) on the sum.

**Does the same mover source the field?** Select only these moves in $g_t$ with their signed gains. The current opening selected the move, so using it again as an independent meter would bias the answer. Instead project $C_t-C_{t-1}+Bz_t$ onto $g_t$, using the [loop conventions](README.md). Divide by the move count. In quiet runs the closing and loop errors are unused throughout the entire path. Conditional on the allocation history, the numerator has Gaussian noise variance
$$
3\sum_t\|g_t-g_{t+1}\|^2+\tfrac{39}{25}\sum_t\|B^Tg_t\|^2,
$$
with $g$ zero after the last write. This includes shared corners and reuse of the same closing. Report the two-sided normal interval at risk 0.001.

| Mark | Opposing slope and interval | Second estimate | Independence log evidence | Source gain and interval |
|---|---:|---:|---:|---:|
| Vacancy | 0.0650 [0.0610, 0.0692] | 0.0640 | 251.58 | 0.998 [0.913, 1.084] |
| Double | 0.0643 [0.0602, 0.0687] | 0.0645 | 213.42 | 0.961 [0.867, 1.056] |

The slope concerns one contact at fixed entering loads. A level, a contact and a write carry no prescribed physical duration. Nothing identifies these numbers with a low-frequency electric coupling.

## 2b · Shared crossings and applied pulses

Apply the [unchanged isolated arrival test](NATIVE.md) to the quiet settlements through write 52. Withhold the arriving sign. The columns give log likelihood ratios against reversing the two operations, omitting the crossing and using the other free turn. The two hands make separate sign predictions on the same transfers.

| Hand and mark | Arrivals | Reversed | Omitted | Other hand |
|---|---:|---:|---:|---:|
| Spindle vacancy | 1,297 | 72.36 | 341.45 | 59.94 |
| Spindle double | 1,214 | 56.25 | 325.28 | 64.85 |
| Loom vacancy | 1,297 | 73.70 | 363.51 | 75.70 |
| Loom double | 1,214 | 51.12 | 325.89 | 75.90 |

Level 1 alone leaves every reversal and other-hand comparison unresolved. The pooled tests cross the threshold. Count six move likelihood comparisons, two independence tests, four intervals and twelve sign comparisons. Their union bound is 0.024 under the registered noise, arithmetic and sampling assumptions. The per-level breakdown is descriptive.

**Matched intervention.** In a separate calculation the quiet records predict both second allocation histories under opposite field pulses using matched draws. Change the second opening mean by the signed circulation. Keep the contrast fixed and update the entering loads after each choice. All 11,520 contact words matched. The positive pulse changed 97 choices at equal entering loads and 249 further words with changed inputs. The negative pulse changed 74 and 206 respectively. All direct changes opposed the drive. The common draws are unavailable in a single observer's history.

**Delivery audit.** The original Python receiver rejected these experimental splits because it requires the larger raw reading to win. The [work receiver](work_packets.py) keeps the original unaltered reports. It reconstructs the choices in a second legal order, verifies both ends, all active commitments and the receiver's seal. The [Collider comparison](work_delivery.mjs) independently checks the allocations for conservation and allowed support, the arrivals, active roots and seals. The work threshold itself is checked in Python. Native runs still use the original comparators.

The result gives one reversible source step inside an irreversible settlement with a conditional response of the carried hand. It leaves the global entropy principle, port code, quantum sampler, physical charge, proper time, and stable particle identity open. No result here changes the native laws' status.

## Can disappearing pairs alone pay for the field work?

**No.** During 1,300 writes with no pair loss, the source adds positive net kinetic work under two separate readings. The result excludes a specific account of the moving loads. It gives no rest mass.

[Plan](PLAN.md#follow-up--what-pays-for-the-source-work) · [Reader](accounts.py) · [Sums by preparation](accounts.json) · [Related calculation for ordinary Loom](../../unison_loom/TRACK_WORK.md)

**1 · Substrate.** Use the same level 2 preparations with pulses, one sign per booking in alternating order beginning positive. Exclude the first two writes already used in the matched calculation. At later writes neither opening has a new external pulse. Both hands have the same records for this test. Count them once. A strict repair replaces a vacancy and a double by two singles. Let $K_t$ be their number of lost pairs in a write. Test whether the work supplied by transfers in each write is $wK_t$ for one constant $w$.

**2a · Observer measurements.** With $f$ the vector of all transfers at a write, use the source before the loop kick as in the local balance above. Denote the closing meters immediately before and after the write by $C_-$ and $C_+$. The first estimate and a subsequent control are

$$
W_-=\frac{2f^TC_-+\|f\|^2}{12},\qquad
W_+=\frac{2f^T(C_++Bz)-\|f\|^2}{12}.
$$

The second undoes the loop kick. With exact meters both equal $(\|e+f\|^2-\|e\|^2)/12$. Conditional on the entire allocation and underlying fields the errors in each series are independent across writes. Their respective variances are $\|f\|^2/12$ and $(\|f\|^2+(13/25)\|B^Tf\|^2)/12$. The two series share readings at adjacent writes. Do not combine their significance.

As a second control use the [midpoint work convention](../../unison_loom/BALANCE.md), $f^T(C_-+C_+)/12$. This changes which part of the loop interaction counts as source work. For a selected group put $g_t=f_t$ inside it and zero elsewhere. The variance of the midpoint total is $\sum_t\|g_t+g_{t+1}\|^2/48$, including both boundary readings.

| Writes | Transfers | Pairs lost | Previous close | Later close and loops | Midpoint |
|---|---:|---:|---:|---:|---:|
| 1,300 | 11,141 | 0 | 314.8 [214.5, 415.1] | 315.4 [207.3, 423.5] | 323.0 [257.4, 388.7] |
| 166 | 4,125 | 254 | 16.9 [−44.1, 77.9] | 51.0 [−14.9, 116.9] | 46.9 [5.4, 88.3] |

These are totals and individual 99.9% normal intervals in kinetic units. The second row depends on the work convention. In those 166 writes fit $w$ by weighting each squared residual by the inverse of its meter variance. The minimum weighted sum under the hypothesis has a chi-square law with 165 degrees of freedom, since fitting one coefficient projects out one direction of a whitened normal vector. The previous closes give 227.30 ($p=0.000938$), just beyond the registered rejection threshold. The later check gives 228.80 ($p=0.000747$). The much stronger exclusion comes from the first row, where every price predicts exactly zero. The two planned intervals and price test together have nominal risk at most 0.003. The later and midpoint controls are follow-ups.

**2b · Observer comparison.** A tempting shortcut even gets the direction wrong. Using $O$ in place of $C_-$ for all odd moves gives −486.5 for vacancies and −478.6 for doubles. The preceding closes give +175.2 and +148.0. The slope identity predicts the correction. Add $1/6$ per unsaturated move to the opening estimate. The corrected totals are +181.7 and +167.5. This identity concerns expectations before the current choice. It does not justify selecting just the writes that later lose a pair.

### Why even an exact work meter leaves the rest energy open

Give each vacancy and double constant internal costs $m_-$ and $m_+$. Every odd choice preserves both counts. Adding these costs to the two alternatives changes no odds. The only step sensitive in energy to $m_-+m_+$ has a forced outcome. The current rule ignores the price there. Holding everything else fixed therefore leaves every report, carried sign and seal identical for every assignment. Even a measured net payment without other work would identify only the sum. There is no independent measurement of the apparatus exchange here.

There is a sharper design constraint. Applying the same finite positive balance ratio to the strict step and its reverse requires a positive chance of creation from two singles. The present balanced-output rule forbids that reverse event. A law retaining the forced step would instead need to identify an independently read recipient of the released energy. Neither the local transfer ratio nor the work exclusion is a proof against other mechanisms of inertia.
