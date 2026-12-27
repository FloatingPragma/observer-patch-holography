# Can a shared change of pace explain the two signals?

**Janus Scatter · Agreement · 2a and 2b.** Two local events reverse order. A common change of pace that preserves all the events cannot account for this. A reader who allows enough missed steps can fit the records. The test concerns two specific instruments on the 80-home chart. It identifies neither proper time nor a universal failure of clocks. The final law remains open.

[Plan](RACE_PLAN.md) · [Reader](race.py) · [Releases](race.json) · [Missed steps](retime.py) · [Checks](test_race.py)

## 2a · What home 8 can read

Look at the turns sent from home 0 and the contact tags from home 11. Start at the first delivery containing a turn from 0. Keep just two signs on each receipt. Require the first four turns to be $--++$ and remember the four corresponding tags. Ask which happens first.

* The same four tags occur again.
* The turn changes from negative to positive twice more.

The [previous correction](CORRECTION.md) counted exceptional turns in between. This reader uses neither the correction nor an interval estimate. Admit a four-sign word if the ends differ and its two halves differ. Stop at an absent tag. Home 0 runs the same comparison with its own turn and the tag it receives from 8.

Why that admission rule? On an occupied six-link circuit each transfer negates a tag. After six transfers the same tag recurs. For a four-sign word in a repeating string of six, recurrence at shift three requires equal ends. A shift of two or four requires equal halves. A shift of one or five requires four equal signs. Conversely equal ends allow completion to period three, and equal halves to period two. Thus exactly six of the sixteen starts guarantee a first return at shift six for every completion. The qualification uses the start alone.

## What changes the order?

Keep all slots occupied, or leave two vacancies away from the reference circuit at incoming addresses 3 and 5. The [path calculation](traffic.py) gives the same eleven turns at 0 in either case. Now move the vacancies to 0 and 1. The first meeting leaves just the incoming tag at 2. A negative sign keeps both vacancies off the reference circuit. A positive sign sends one vacancy onto it. The table gives the forecast from the first incoming triples.

| Vacancies | Tag at 2 | Turn at 0 in publication order | First event if qualified |
| --- | --- | --- | --- |
| None or 3 and 5 | Either | $--++--++--+$ | Tag word at 10, second new rise at 11 |
| 0 and 1 | Negative | $--++-+--+++$ | Second new rise at 9, tag word at 10 |
| 0 and 1 | Positive | $--++-++--++$ | Gap at 7 for home 0, at 5 for home 8 |

The gap column uses the reader's stream beginning with the first turn. For home 8 the fifth item arrives on receipt 6. The [finite check](test_race.py) exhausts all paths for the two pairs. The reference circuit consists of slots 2, 11, 7, 29, 33 and 25. When it stays full, both readers get a tag stream of period dividing six. The entire forecast held, including gaps regardless of qualification.

## 2b · Independent releases and a second channel

| Preparation | Releases | Qualified at 0 | Qualified at 8 | Both qualified |
| --- | ---: | ---: | ---: | ---: |
| Full | 512 | 199 | 197 | 85 |
| Two vacancies away | 512 | 208 | 184 | 78 |
| Local pair, negative | 246 | 102 | 89 | 41 |
| Local pair, positive | 266 | 97 | 100 | 40 |

Every qualified comparison ended as forecast. Both readers refer to the same turn author and the same tag circuit. Their agreements are dependent. Within each listener, match independent releases across the first three rows without replacement. Requiring identical initial four signs leaves 97 triples at home 0 and 89 at home 8. Even matching all six signs retrospectively leaves 74 and 62 triples respectively. The turn wins only in the third row.

In the first 64 releases of each row the [angular likelihood](../echo/trial.py) recovered all eleven turns from incoming and fresh signed directions at home 0, pooled by publication. The extractor used the envelopes to put the directions in contact order. There were no turns, pulse signs or addresses in the likelihood inputs. This tests that the routing difference reaches fresh comparisons, not a third clock. The selection by the initial tag is a preparation condition.

## What if a reader missed steps?

A strictly increasing reparameterization of the two fixed event histories preserves their order. A detector that misses transitions can evade this argument. Test a more permissive rival on the two clean outcomes. Start from the quiet four-turn cycle and a six-tag cycle. Align the initial four observations at unit steps. Thereafter advance both indices together by any integer between zero and $D$ per reading. This admits stalls and skipped states. Only the phase modulo twelve matters. The [calculation](retime.py) keeps every possible phase after each observation. Find the smallest $D$ admitting the entire sequence.

Among the 24 qualifying six-sign patterns, all quiet sequences require only $D=1$. With the changed turn sequence and a fixed six-sign pattern, four require 4, eighteen require 5 and two require 7. If only the first four reference tags are fixed, try all four completions. Two patterns now require 2, two require 3 and twenty require 5. These are counts of patterns, not release frequencies. In particular **unrestricted skips still fit**. The order test rules out a specific joint explanation. An unchanged reference circuit and a turn responding directly to occupancy already explain the observed order without changing a spacetime clock.

## Replay

Set up the [Collider kernel](../../README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.returns.race "$KERNEL"
python -B -m pytest -q model/candidate_laws/janus_scatter/alternating/returns/test_race.py
~~~

Compare parsed output with the [release](race.json). Digests cover canonical lines per arm, checked against Python settlement. Joint rows give zero-based preparation row, verdicts at 0 and 8 and frequency. Matched rows give home, prefix length, distinct matched words and number of triples. The angular results follow preparation row order.
