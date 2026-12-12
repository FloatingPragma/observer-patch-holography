# Row 12 · Trace balance under four anomaly traces: a conditional theorem

Take the three-plus-two code and any common port response with one central direction: a charge $a$ on every colour level and a charge $b$ on every weak level. Read a set of components of its exterior module, each taken at most once, as left-handed matter. If the set contains the weak single and its doublet parity, mixed weak trace, cubic colour trace and mixed colour trace vanish, then $3a + 2b = 0$: the response has trace zero on the five levels. With the weak levels calibrated to $0$ and $-e$ a colour level then reads $e/3$.

The statement is a Lean theorem, and an exact scan of all 4,095 nonempty sets of components agrees with it. The responses $P - 2Q$ and $P - Q + \lambda I$ with $\lambda \neq 0$, which the [audit of 8 December 2026](../submission_preparation/archived_packet/AUDIT.md) names as open alternatives, admit no such set. On an $n$-plus-two code the same scan returns $na + 2b = 0$ and the colour reading $e/n$ for $n = 2, 4, 5$.

**Row 12 stays Partial with an expected OpenWave mark of 🚧.** The theorem is conditional. The registered states of the law are the vacancy, the five singles and the weak double. They fail the doublet parity and the cubic colour trace, and no set of components of load at most two that contains the weak single passes those two conditions (0 of 32). The components that complete a set with vanishing traces are no registered states of the law. The theorem fixes the response on a premise of the theorem stack: the matter of the effective description is a set of exterior components with vanishing anomaly traces. That premise is a construction choice and no record of the law. The seam rule reads no trace on the primary services: none of the 49 changes the colour load or the weak load of its pair, so the rule keeps its comparison for every additive table. Other readers of the trace are untested.

**Audit.** An [independent audit of 10 December 2026](../../AUDIT_20261210.md#audit-of-the-row-12-forcing-record) rederived the four traces, reproduced every count with its own program and compiled the Lean file. It confirms the mathematics and reads the result as a correct conditional theorem of the effective description. The theorem moves the declaration from the response to the matter grammar and fixes nothing on the registered law. Item 1 of the [audit of 8 December](../submission_preparation/archived_packet/AUDIT.md), the one third as an outcome of the law, stays open, and neither the grade nor the expected mark of row 12 or row 1 changes. The membership of the weak single, the at-most-once rule and the choice of four of the six traces were fixed after an exploratory scan, with no criterion registered beforehand.

[Record](forced-response.json) · [Program](forced_response.py) · [Tests](test_forced_response.py) · [Lean theorem](ForcedTraceBalance.lean)

## Statement

The single stock is $\mathbb{C}^3 \oplus \mathbb{C}^2$. The [specification](../../../SPEC.md#material-repair-and-booked-measurements), step 4, declares the port generator $H_p = P_p - Q_p$ with rank-one projectors on the two parts. Every response $\alpha P_p - \beta Q_p + \lambda I$ with common weights generates, with its commutators, one central direction beside the two simple parts: the charge $a = \alpha/3 + \lambda$ on the colour levels and $b = -\beta/2 + \lambda$ on the weak levels. Its trace on the five levels is $3a + 2b = \alpha - \beta + 5\lambda$.

The component $(i, j)$ of the exterior module holds $i$ colour levels and $j$ weak levels. It carries the charge $ia + jb$. The vacancy $(0, 0)$ is neutral and the weak double $(0, 2)$ carries the weak determinant, as the specification declares for the registered states. The weak single is $(0, 1)$.

For a set $S$ of components, write $s_i$, $m_i$ and $t_i$ for the membership of $(i, 0)$, $(i, 1)$ and $(i, 2)$. Four traces of $S$ enter:

| Trace | Expression |
| --- | --- |
| Doublet parity | $m_0 + 3m_1 + 3m_2 + m_3$ is even |
| Mixed weak trace | $m_0 b + 3m_1(a + b) + 3m_2(2a + b) + m_3(3a + b) = 0$ |
| Cubic colour trace | $(s_1 - s_2) + 2(m_1 - m_2) + (t_1 - t_2) = 0$ |
| Mixed colour trace | $s_1 a + 2 s_2 a + 2m_1(a + b) + 2m_2(2a + b) + t_1(a + 2b) + 2 t_2(a + b) = 0$ |

**Theorem** (`trace_balance_forced`). If every component enters at most once, $m_0 = 1$ and the four traces vanish, then $3a + 2b = 0$.

No charge value enters a hypothesis. On three of the four doublet patterns that parity admits, the mixed weak trace is 2, 1 or 4 times $3a + 2b$, so there it states the balance by itself. The colour traces act on the fourth pattern, which leaves $a = b = 0$. The traces are the consistency conditions of a chiral gauge response, the ones that the gauge paper's hypercharge theorem uses on a given matter content. Here the matter content is any set that contains the weak single, and the conclusion is the trace of the response.

## Proof

Parity leaves an odd number of the doublets at one, two and three colour levels. For $(m_1, m_2, m_3) = (0, 1, 0)$, $(0, 0, 1)$ and $(1, 1, 1)$ the mixed weak trace reads $6a + 4b = 0$, $3a + 2b = 0$ and $12a + 8b = 0$. For $(1, 0, 0)$ it reads $3a + 4b = 0$. In that case the cubic colour trace forces $s_1 = t_1 = 0$ and $s_2 = t_2 = 1$, and the mixed colour trace reads $6a + 4b = 0$. Both equations together give $a = b = 0$.

The Lean file checks the 128 cases of the seven membership bits. It prints the axioms `propext`, `Classical.choice` and `Quot.sound`.

## The scan

The program solves the traces of every nonempty set exactly, with all six conditions: the four above, the gravitational trace and the cubic trace of the charge. Of the 4,095 sets, 447 pass the two conditions that hold no charge.

| Direction $a : b$ | Trace $3a + 2b$ | Sets that solve on it | With the weak single | With a charged doublet |
| --- | --- | --- | --- | --- |
| $2 : -3$ | $0$ | 134 | 68 | 104 |
| $4 : -3$ | $6$ | 6 | 0 | 0 |
| $1 : -3$ | $-3$ | 2 | 0 | 0 |
| $0 : 1$ | $2$ | 6 | 0 | 0 |
| $1 : 0$ | $3$ | 2 | 0 | 0 |
| every direction | | 1 (the vacancy alone) | 0 | 0 |

The reader can return an unbalanced direction: a colour triplet and antitriplet beside the weak double solve on $4 : -3$, and two colour-complete singlets solve on $1 : -3$. No set with the weak single, and no set with a charged doublet, solves off the balanced direction. With the four traces of the theorem alone, 144 sets with the weak single solve, all on $2 : -3$.

The at-most-once rule carries the four-trace statement. With up to two copies of each component the four traces also vanish off the balance, for example on $5 : -6$ for the weak single, two copies of $(1, 1)$, one $(2, 1)$ and two copies of $(2, 2)$. With all six traces and up to two copies, every solution with a charged weak single lies on $2 : -3$ (1,899 sets); the 9 other solutions leave the weak single neutral.

| Response | Trace | Sets with the weak single and vanishing traces | Colour reading at weak calibration $(0, -e)$ |
| --- | --- | --- | --- |
| $P - Q$ (registered) | $0$ | 68 | $e/3$ |
| $P - 2Q$ | $-1$ | 0 | $e/6$ |
| $P - Q + \tfrac{1}{7} I$ | $5/7$ | 0 | $2e/3$ |
| $P - Q - \tfrac{1}{5} I$ | $-1$ | 0 | $2e/21$ |
| $P - Q + I$ | $5$ | 0 | $-4e/3$ |

Controls on other codes, all six traces. On the two-plus-two code the colour group has a doublet parity of its own in place of the cubic trace:

| Code | Sets passing the charge-free conditions | Unbalanced solutions with the weak single | Balanced solutions with the weak single | Colour reading |
| --- | --- | --- | --- | --- |
| two plus two | 127 | 0 | 32 | $e/2$ |
| three plus two | 447 | 0 | 68 | $e/3$ |
| four plus two | 3,583 | 0 | 288 | $e/4$ |
| five plus two | 20,671 | 0 | 680 | $e/5$ |

## The hypotheses

| Hypothesis | Class |
| --- | --- |
| Three colour levels and two weak levels on the single stock | Declared: specification, step 4 |
| One common response on the ports, $\alpha P_p - \beta Q_p + \lambda I$ with rank-one projectors | Declared class. The theorem holds for every member |
| A neutral vacancy, the weak determinant on the double, and the charge $ia + jb$ on a component | Declared for the registered states: specification, step 4. For the other components it is the exterior module of the single stock |
| Each component enters the matter set at most once | Assumed. With two copies the four-trace statement fails |
| The weak single is a member of the matter set | The state is a record: every strict birth leaves two weak load-one stocks. Its reading as a left-handed doublet belongs to the premise below |
| The matter of the effective description is a set of exterior components whose four traces vanish | Premise of the theorem stack: the matter grammar PR-59 of the [register](../../../../../../docs/registers/OBSERVABLES.json), a construction choice, and the conditional matter image of the gauge paper. Open on the law, whose registered states fail the cubic colour trace |

No hypothesis names a charge value or the trace of the response. The Lean module [`ExteriorSelection`](../../../../../../Lean/Screen/ExteriorSelection.lean) takes the direction $(-2, 3)$ as declared and finds the two surviving matter sets on it. This theorem returns that direction from the traces once the weak single is a member.

An offset $t$ of the charge per unit of load, the open reference of [row 1](../../row_01/submission_preparation/archived_packet/PREMISES.md), adds $tI$ to the response. Its trace is $5t$, so $t = 0$ would follow where the premise holds. The premise is open on the law, and link 6 of row 1 stays open.

## What the law itself reads

The [transport record of row 1](../../row_01/primary-charge-transport.json) lists the 49 primary services with their 51 outcomes. None changes the colour load of its pair, its weak load or the difference of upper and lower levels. Every table that is additive in those loads is therefore conserved by each of them, and on these services the seam rule at gain one selects no ratio of the colour charge to the weak charge.

This excludes one reader on one set of operations. It is no statement that the law holds no record of the trace. Two readers were not examined. The first is a composite of several owners in the place of a component of higher load, such as the three-tag groups of [row 13](../../row_13/README.md). The second is the response of the code to a seam-link phase, read against an independent reference across unequal loads: the [specification](../../../SPEC.md#observable-domain) names it for the global form, and the [solution of row 1](../../solutions/row_01.md) names it as the record that would read the zero of charge.

## What stays declared

The matter grammar, the number of colour levels, the weak calibration that makes the upper weak level neutral, the sign of the charge and the flux rule of the seam stay declared. The closed-loop reading of [row 12](../unified_character_check/README.md) reads the charge table back through the flux rule in every state. This record changes none of those readings.

## Reproduce

From the repository root:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.forced_response.forced_response --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_12/forced_response
```

From `Lean/`:

```sh
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_12/forced_response/ForcedTraceBalance.lean
```
