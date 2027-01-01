# How observer 0 finds the unmarked science purchases

**2a and 2b.** Hide the funding list, all purchase boundaries, the collector and the other three local books of the [continuous survey](TRIANGLE.md). Observer 0 can recover the science buyers, their terminal payments and the reference prices from **issue and receipt signs alone**. The survey order is supplied. A reconstruction in reverse uses 0’s signed door numbers as well.

[Decoder and exact checks](blind.py) · [Native banks](triangle.json.gz) · [Return prices](README.md)

[The short survey test](LOCAL.md) classifies all 211 shortest restoring lists. One allows the same recovery from signs alone.

## What the reader knows

Use the Level 2 four homes, seed 2026, reversed priority, with one grant cleared before the next. In order 0, 7, 33, 65 the starting next doors are 0000. The three doors of 0 point to 33, 7 and 65. The door back to 0 at each leaf is respectively 2, 2 and 0. The two others lead to collection.

The known warm-up pays 7, 7, 33, 33, 65, 65. It leaves next doors 0000 and writes six entries at 0. Then repeat the following, ending after a complete survey.

1. Admit one science grant at an unknown home.
2. Admit eighteen grants at each of 0, 7, 33 and 65 in that order.

The reader gets the ends of its own book. It needs no count of repetitions, balanced buyer totals, prefix of science buyers or elapsed time. It uses the calibrated door order and this particular sequence of probes.

## Eight signs are enough

For each next-door tuple take each preceding door as the corresponding last issue. Retain the 54 tuples where 0 and a leaf do not point at one another. For each tuple and possible buyer follow the single payment to collection, advancing each issuing door. This gives the next tuple and the word written at 0, possibly empty. From each closing tuple the survey restores the tuple and writes exactly 90 entries at 0.

At a known science start compare the first eight issue or receipt signs to the four predicted continuations, each including the survey. **The four answers differ at every opening.** This is checked on all 216 transitions. The buyer gives the number of local entries in the science purchase. Add 90 for the survey and advance to the next science start. Induction recovers every purchase on this language, including those that made no entry at 0.

Seven entries can be insufficient even with the door numbers. From next doors 0010 the two buyers below give the same first seven entries. Use a minus for an issue, plus for a receipt.

| Buyer | Common seven entries | Eighth entry | Terminal | Reference count for partner 65 |
|---|---|---|---|---:|
| 0 | −33, −7, −65, +65, −33, +33, −7 | −65 | 33 outlet 1 | 7 |
| 7 | −33, −7, −65, +65, −33, +33, −7 | +7 | 7 outlet 0 | 3 |

This is the minimum **prefix** guaranteeing the buyer. If fixed positions may be skipped, five signs at positions 1, 3, 5, 6 and 37 suffice, or four signed entries at 2, 4, 6 and 8. Both sample counts are minimal for one fixed list within positions 1 through 90 used across every opening. The replay takes all pairs of differing buyers at a common opening. Each position separates some of those pairs. It verifies full coverage and excludes every smaller list by testing combinations of distinct separation sets.

## The reverse comparison

From the known end, the last 90 entries are a survey. Its final 28 signed entries distinguish the 54 openings to that survey, which are the closing tuples of the science purchases. Its first eight signed entries also suffice. For each possible closing tuple consider every preceding opening and buyer that leads to it. Immediately before the current survey lies that buyer's local word preceded by the previous survey. The **last 18 signed entries** of this concatenation distinguish all the candidate transitions into that tuple. The replay checks that the longest shared suffixes are 27 for identifying the survey and 17 for identifying the transition.

Subtract the survey and the inferred science word to repeat. At the first purchase the preceding survey is absent. Its opening is known from the warm-up and its four buyers have different closing tuples. Thus the backward reading also identifies every opening and buyer without any pre-marked cuts.

## What was disclosed afterwards

The [replay](blind.py) first builds its tables solely from the door chart. It assigns each outcome its count $w$ among the 36 terminal events at the chosen outlet in the balanced transition table. The predicted mean recurrence in mark intervals is $36/w$. This reference is calibrated separately from the task of decoding an arbitrary buyer sequence.

On the continuous book of 19,716 entries at 0 both readings recover 216 science purchases. Before comparing the withheld books the replay generates the four complete words, every funding and cut record and the corresponding bank with all surveys omitted. **Both archives match exactly**, including 15,774 and 222 grants respectively. On disclosure every one of the 432 predicted counts agrees with the recorded science frequencies and with the independent triangle reader on the recovered surveys.

The measured comparison uses the same archive retrospectively. The active surveys supply a way to locate the purchases. It does not follow that a passive book without those surveys has the same information. No conversion from work to proper length or elapsed time enters the decoding.

Run `python3 -IBS blind.py` here.
