# When could each observer verify the other had the first answer?

**2a and 2b · 64 [two-pulse releases](CHOICE.md).** Before F can admit the second pulse, U and W have already determined the first bit. Each also has a delivered receipt count proving that the other has enough records to determine it. On both placements the first event on F's incoming P clock guaranteed to have **both confirmations** in its causal past is receipt **43**. The second instruction takes effect after group 64. No duration or simultaneity convention enters this comparison.

## Which facts are held fixed?

Use the original [funding and registration](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside/acquire.py) and [books](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside/books.json.gz). The public menu consists of eight opening stocks and two binary admissions after groups 32 and 64. The observers know their placement, the menu and the calibrated table of possible local records. They do not get an opening label, either answer or a scheduler step. At its own $n$th receipt each reader uses its ordered issues and receipts up through that event and the delivered counter marks on those receipts.

| F | P | U | W | U receipts in the past of F's 64th P receipt | W receipts there |
|---:|---:|---:|---:|---:|---:|
| 663005 | 662994 | 662994 | 663001 | 134 to 137 | 90 |
| 1727667 | 1728332 | 1727676 | 1728335 | 120 to 123 | 71 |

Match the $j$th receipt on each incoming door to the $j$th issue to that reader. Starting with F's 64th P receipt, repeatedly include each required issue and all earlier entries in its sender's book. At closure every predecessor is present. Each extension was necessary, so this is exactly the past, including the selected event. The replay also propagates the two counters forward on that past alone, reproducing every archived mark there. The counters that the calculation tracks at F are a check on causal ancestry. The registered readers are U and W.

**Two controls.** At fixed opening and first instruction, changing the second instruction preserves this *entire collection of prefixes* on all 32 pairs. The local word of F at this event distinguishes all 16 opening and first-bit pairs at each placement. In contrast W's entire ordinary issue and receipt word without marks is identical across all four instructions at fixed opening. It cannot even determine the first bit with that reader.

## A rule the two readers can use locally

For a release $s$ let $C_i(s,n)$ be the set of releases with the same local prefix at reader $i$ through receipt $n$. Include all commands and stocks when making the table. At level zero take $T_i^0(s)$ to be the first receipt for which the first command bit is constant on that set. U reaches this criterion at receipts 72–79 and W at 46–51 on the first placement. On the second they reach it at 60–67 and 38–42 respectively.

Let $m_i(s,n)$ be the latest counter from the other reader $j$ delivered by this receipt. At level $r+1$ take the first $n$ satisfying

$$
 n\ge\max_{s'\in C_i(s,n)} T_i^r(s'),\qquad
 m_i(s,n)\ge\max_{s'\in C_i(s,n)} T_j^r(s').
$$

Thus each keeps its earlier answer and has a mark certifying the other has reached the preceding level for that same bit. The table is computable before reading the unknown book. The maximum runs only over releases still possible for the reader. Each inequality is sufficient by delivery and induction. If one fails, at least one compatible release lacks the specified certificate **at those two counter values**. This proves minimality for this rule. Other information channels could authorize a different inference.

For each level take the first P receipt at F with both certificates in its past, then the latest such deadline across releases on the placement. The resulting entries are on F's clock only.

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 663005 | 39 | 43 | 45 | 47 | 49 | 51 | 53 | 55 | 56 | 59 | 61 | 62 | 64 |
| 1727667 | 38 | 43 | 44 | 46 | 48 | 51 | 54 | 55 | 59 | 61 | 64 | — | — |

At each placement two releases still lack the pair of level-one certificates in the past at 42. At receipt 64 the first placement has 26, 14, 2 and 0 releases with both certificates at levels 13 through 16. The second has 30, 28, 16, 2 and 0 at levels 11 through 15. These are finite nested comparisons. They do not require infinite common knowledge.

## What a later choice can change

The second pulse can restore a click total. It cannot change the bit inferred from these retained prefixes. The two observers can infer the same instruction separately. A mark conveys a receipt count, **not the contents** of the other reader's book. Neither observer is shown to have copied the other's click. The calibration is retrospective on this menu. Arbitrary new funding schedules could introduce indistinguishable prefixes.

For a proposed coherent recombination, ask whether an observer outside the operation still holds a readable answer. If that answer perfectly distinguishes the two proposed arms under a common calibration, [the joint measurement bound](CHOICE.md#does-a-late-choice-avoid-the-phase-bound) gives zero contrast from varying only the relative phase. Disregarding an accessible copy cannot restore that contrast. If the operation instead makes every distinguishing copy unavailable, the hypothesis changes. These commanded releases exhibit agreement before the second instruction. They establish neither a quantum arm assignment nor a freely chosen recombiner.

Run [the replay](agreement.py) with `python3 -IBS agreement.py` here. It reads the archived words and marks without running another settlement.
