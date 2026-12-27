# Can separate readers agree on which exchange they saw?

**Janus Scatter · 2b · Observer clocks.** In 512 ordinary preparations on 80 homes, each group placed three later reports from the other group at unique positions in a six-receipt forecast. Both directions succeeded on every release. When only a single home reported, 533 of the 1,024 comparisons had a unique match. A match locates events in a sequence. It leaves the duration between them open.

[Plan](PANEL_PLAN.md) · [Inverse](panels.py) · [Comparison](alignment.py) · [Books and counts](alignment.json) · [Limits of recovery](BLIND.md)

## 1 · What enters the inverse

Group A on 20 homes contains 1, 2, 5, 6, 9, 10, 12, 14, 18 and 19. For each member $h$ include the three homes $4h,4h+1,4h+2$ on the larger chart. For each nonmember include $4h+3$. Group B is the complement on each chart. Each group has half the homes. Outside either group the only connected components are isolated homes and disjoint edges, three edges on 20 homes and six on 80.

Use ordinary openings with the positive comparison hand and the majority rotation of the three signs. Each home reads just its addressed sign on each contact. A group aligns consecutive receipts by counting from the first receipt. This supplies a common convention for positions within the group. The [inverse](panels.py) receives the contact chart and those ordered triples from a fragment, including quiet entries. It never uses the opening, other destinations in a word or forwarded copies.

At the first receipt in the fragment each member can reconstruct its own outgoing signs from its incoming triple. The next receipt also tells it what each neighbour sent towards it. This gives every outgoing sign on that first occasion except both directions on each hidden edge. Try all four assignments per edge. An isolated home needs no guess. Invert the rotations to get a candidate first frame, the collection of incoming triples across the sphere.

Check each hidden component separately through the remaining fragment. The observed group fixes the two exterior inputs to each end and sees both exterior outputs one receipt later. Reject any assignment giving a wrong reading. All surviving components combine freely. The observed triples mediate every comparison between them. Conversely the actual assignments survive, and every combined first frame can arise because the sign dynamics is invertible. This enumerates the exact possibilities for the masked record under unrestricted openings.

The two possibilities for a single incoming hidden sign separate unless the exterior signs have the [reflecting orientation](BLIND.md). If they do, the input returns unchanged along that edge. Once an assignment separates, no later observation restores it. Thus each hidden edge has two alternating sequences of comparisons. Each sequence that reflects throughout the interior contributes one free bit. Under the fixed positive rotation every hidden input immediately reaches an exterior slot, so a third receipt resolves both.

## 2a · What the groups predicted

On 20 homes disclose receipts 2 through 4. On 80 homes disclose 2 through 6. Each group forecasts the other group’s complete addressed signs on the final receipt, 6 or 12 respectively. Retain every possible answer. The true answer survived every time. The table counts releases with a unique prediction. The first two columns of results count unique reconstructions of the entire first frame.

| Homes | Reader | First three receipts | Full fragment | Other group’s final signs | Releases |
| ---: | --- | ---: | ---: | ---: | ---: |
| 20 | A | 49 | 49 | 71 | 256 |
| 20 | B | 42 | 42 | 58 | 256 |
| 80 | A | 20 | 417 | 429 | 512 |
| 80 | B | 14 | 443 | 446 | 512 |

The fixed rotation control was unique throughout. The two lists have exactly one common frame because the groups are complementary and register their first receipts together. Joint recovery by that intersection is automatic. Both lists separately contained just one frame on 11 of 256 majority releases on 20 homes and 358 of 512 on 80. The fixed control did so on every release.

In four paired controls a single opening difference remained between the ends of the first hidden edge. On 20 homes these were 3–4 and 1–6. On 80 they were 12–16 and 5–25. The two ends took turns receiving the differing sign. No other home received it in the masked channel. The [full records](alignment.json) also list authors whose words changed, including authors outside those pairs. The [exterior test](PHASE_PLAN.md) asks what the other readings can reveal.

## 2b · Clock transfer on 80 homes

At three later appointments the other group provides its three collections of incoming triples in order. The first member, home 0 in B or home 3 in A, selects the appointments using the [planned pulse signs](PANEL_PLAN.md). The matcher gets neither those pulses nor the appointment numbers. It searches all twenty increasing triples of positions in the next six receipts across all compatible forecasts. It can identify a triple even when histories remain tied. On constant positive reports all twenty triples survive.

After a unique match at positions $i<j<k$, take two clock readings $x,y$ from the reporting home and predict $z$ by
$$
(z-x)(j-i)=(y-x)(k-i).
$$
This is the [third-event affine test](../../../Lean/Time/ClockComparison.lean#L168). Use receipt count as one clock. For the other, add a further count on every receipt whose contact 0 sign is negative.

| Rotation | Forecast from | Group matched | Single home matched | Count passed | Sign counter passed |
| --- | --- | ---: | ---: | ---: | ---: |
| Majority | A | 512 | 279 | 512 | 86 |
| Majority | B | 512 | 254 | 512 | 83 |
| Fixed | A | 512 | 258 | 512 | 97 |
| Fixed | B | 512 | 275 | 512 | 101 |

Each row covers 512 releases. The two clocks here use the group match. Directions and arms share preparations. The count test is forced after a correct match because the forecast advances once per receipt. The sign counter fails affine transfer on 855 of the 1,024 majority comparisons. This leaves open a changing rate predictable from the signs themselves.

## Hide the owner’s book

In [new releases](COUNTER_PLAN.md) the two groups again have to predict the sign counter. Hide its owner’s entire book from the matcher. To identify the appointments, the matcher now gets only nine triples in all, three at each appointment. When the clock belongs to home 0 the reporters are 70, 33 and 64. When it belongs to 3 the reporters are 76, 48 and 56. The [selection](counter.py) uses the known contact chart. The owner still chooses the appointments by the same pulse rule.

For each compatible forecast at each possible match, sum one plus the negative-sign indicator on slot 0 over the intervening receipts, excluding the first endpoint and including the last. Return **all** possible pairs of increments. Every actual pair survived.

| Rotation | Clock owner | Unique appointment triple | Unique increment pair | Unique pair with failed affine transfer |
| --- | ---: | ---: | ---: | ---: |
| Majority | 0 | 255 | 254 | 189 |
| Majority | 3 | 253 | 248 | 197 |
| Fixed | 0 | 251 | 251 | 213 |
| Fixed | 3 | 251 | 251 | 202 |

Each row covers 256 releases. A match can leave two histories with different activity between appointments. On the [majority releases](counter.json) nine comparisons left two possible increment pairs and one left three. The opposite rotation rule failed on the initial fragment every time in either direction. It made no forecast on those inputs.

The counter owner can therefore compare a varying reading with a forecast made without seeing that counter. It advances by a supplied function of the signal. Registration within each group still uses receipt order. Inserting a processing wait before writing each reply can leave every record unchanged. These tests distinguish some observer counters and do not determine elapsed proper time, a separation into travel and waiting times or a gravitational rate change.

## Replay

Set `KERNEL` as in the [replay guide](README.md#replay) and run from the repository root.

~~~sh
m=model.candidate_laws.janus_scatter
python -m "$m.alignment" "$KERNEL"
python -m "$m.counter" "$KERNEL"
python -m pytest -q model/candidate_laws/janus_scatter
~~~

Both [series](alignment.json) and the [follow-up](counter.json) give SHA-256 digests of the whole books. Each release was compared to independent Python settlement, including forwarded records and final receipts. The groups are in A then B forecast order. In the follow-up each group lists the generating rule first, then the contrary rule.
