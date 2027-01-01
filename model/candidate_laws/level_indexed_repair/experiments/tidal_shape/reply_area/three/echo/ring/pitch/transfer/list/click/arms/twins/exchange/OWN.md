# The relay chooses when to spend

**2a and 2b · Bounded Level 202, seed 1486.** In the [two-operation test](PAIRED.md) the laboratory chose one of two payment plans. Here the recipients and amounts stay fixed. Relay 8 reads its own first issue to choose when to take two units. Through a common receipt count, each sponsor's entire individual journal has the same distribution for two different single placements, given equal exposure to two openings. Together they identify the placement in every trial. At the very next receipt, one sponsor can do it alone.

[Records](own.json.gz) · [Reader and acquisition](own.py) · [Opening selection](README.md)

## Fixed payments

Place a single unit at **21** or **38**. Use the following two openings. The digits give starting doors in order 19, 8, 21, 38, 23, 10, 3, 40. Supply the usual 600 extra units to each sponsor. One turn means three issues by that sponsor.

| Opening | First sponsor | First issue by 8 |
|---|---:|---:|
| 00020101 | 40 | Door 0 |
| 02020121 | 19 | Door 2 |

Each worker waits until the end of the group taking its receipt count to at least 11. Give 21 three units at that point and give 3 four units when it reaches that point. Relay 8 uses the same rule with a threshold of 17 receipts if its first issue went through door 0, or 21 if through door 2. Give 8 two units. The relay already has the deciding entry before any of these grants. No sponsor receives an additional grant.

## What the sponsors record

Stop each sponsor's comparison on receipt ten. Read the turn on which it arrived. At 19 also read the latest carried mark from 40, first now and then one receipt later.

| Door at 8 | Single | Turn at 19 | Turn at 40 | Mark at 19 on receipts 10 and 11 | Later period at 19 |
|---:|---:|---:|---:|---|---:|
| 0 | 21 | 17 | 19 | 6 → 6 | 4 |
| 0 | 38 | 17 | 20 | 6 → 8 | 2 |
| 2 | 21 | 18 | 20 | 6 → 6 | 4 |
| 2 | 38 | 18 | 19 | 6 → 8 | 2 |

**Equal parity means 21. Opposite parity means 38.** This compares local turn counts on the two receipts, with no equality of their dates or durations assumed. At 19 the complete journals through the stop agree within each opening. At 40 they agree across openings with the single exchanged. The checker compares the turn and every partner mark on every receipt, and also hashes of the native journals expanded from the opening, including local grants. At 40 the equality lasts one more receipt, then the distributions differ, then one more receipt makes the supports disjoint.

The next carried mark at 19 is an independent way to read the answer. A zero advance means 21, two means 38. The mark refers to a receipt at 40 earlier than the stop. It does not copy the two parity readings.

## Where the assumptions enter

The laboratory still selects the openings, provides the grants and installs the trigger rule. Equal use of the two openings is necessary for the local match at 40. With a common door-0 fraction $p$, 40 sees turn 19 with frequency $p$ for 21 and $1-p$ for 38. A 2-to-1 mixture breaks that equality. The paired decision and the later local mark work on individual trials at every weighting. Giving 40 the opening label separately also lets it decode the single on its own. These are claims about the records available to each named sponsor, without an external preparation log. Classical routing explains the comparison. A physical source of quantum probabilities remains open.

**Change only 8's timing.** In two controls give 8 its grant always at the early threshold or always at the late one. The early choice breaks both individual matches. The late choice breaks the match at 40. Both controls spoil the parity decision and the next mark test in at least one case. Yet the periods on turns 152–159 at 19 are still four and two respectively for the two singles, and the period at 40 stays two. The period alone misses this failure.

## Repeat the comparison

Use $m=11+3r$ for the common threshold, $17+6r$ and $21+6r$ for the relay, and $k=10+2r$ for the common receipt number. The above turn entries increase by $4r$ and the marks by $2r$. Test $m=11,23,47,59,83$ at both priorities. Also exchange 19 with 40, 8 with 23, 21 with 10 and 38 with 3 throughout the protocol. For this other arm the openings are 00000121 with 19 first and 00022121 with 40 first.

All 20 groups of four trials pass. The two controls give 40 further groups. The first two openings and the rule were selected by exploring schedules. These are finite checks on related preparations. No sampling distribution over openings is inferred. Run `python3 -IBS own.py` here. With the simulator dependencies, `python3 -IB own.py --native` repeats all 240 releases in both service traversals and checks the archived bytes.

## Why the comparison continues

A [four-turn recurrence](repeat.py) extends the result to every $m=47+3s$ for integer $s\ge0$ with sufficient memory and funding. The proof counts completed pairs of service lanes only to establish the observer predictions. The comparison itself uses local entries.

Start with the native $m=47$ record. The checker replays the opening on the eight workers through turns 24 and 28, before the grants, matching the recorded issues, receipts and carried marks. Across these four turns every hand returns, and all six interior balances return. Each sponsor spends ten net units. Each sponsor receives twice, each relay six times and every other interior worker three times. Both carried counters at **every** worker rise by two. These are exactly the changes needed to delay the three grant triggers by one repetition.

For the next case, give each sponsor ten more initial units, extend the recording by four turns and increase $m$ by three. The relay still uses its original first issue. After turn 28 the active balances, hands and remaining receipt counts to each grant are those of the old run after turn 24. Carried marks are translated by two, and taking their maximum preserves this translation. Only these quantities enter subsequent service or the questions. Each old sponsor receipt from number 13 on therefore recurs two receipts later, four turns later, with partner mark increased by two. Both sponsors have at most 12 receipts after turn 24. Their first fourteen receipts are still in the common quiet preparation before any grant. The extra initial funding is identical across the compared trials.

Thus each matched history through $k$ gives a matched history through $k+2$ in the longer experiment. Turn parity, the next partner-mark change, and the periods on the correspondingly shifted windows are unchanged. Repeat the argument for each further increment. The [comparison with two payment plans](PAIRED.md) has the same recurrence from $n=16$ to $n=16+s$. The thresholds there rise by three at the sides and six at the relay. The proof extends these preparations and readings only. It imposes no odds on the openings.

[Replay the timing choice](https://ldc.floatingpragma.ai/?view=openwave&experiment=local-choice)
