# Which hand changes a release?

**One detector draw was sufficient to recover the first broken transfer in
each of 34 selected pairs.** Five of those recoveries broke again before
consent. This is a causal test of Relay's sign feedback on these histories.
The experiment selects previous failures and uses the opposite run to
choose the intervention. Its counts cannot estimate a spontaneous rate.

## 1 · Inputs and checks

From the [192 original and reversed openings](release.json), select every
pair with a first write B where some seam gain fails to reverse. Each
pair's first free write was 37. All 34 breaks came later. The preceding
signs differed at one home in 24 pairs, two homes in eight pairs and three
homes in two pairs. Every differing sign was active on both sides.
**There were no missing detections at these sites.**

Following the [plan](HAND_PLAN.md), [start Relay again](hand_runs.py)
at each reversed opening. Consume the same detector stream and replace
only the specified uniforms on B−1, using 2⁻⁴⁸ for an original positive
sign and 1−2⁻⁴⁸ for a negative one. The [detector](../../unison_weave/law.py)
still compares each draw with its own probability and writes the outcome.
All 68 targeted draws in the 56 runs yielded the desired sign. No retry
was needed. Later differences in the active set can reassign later draws.

All 56 complete L0 runs reached consent, totalling 2,703 repair writes.
Each used the pinned Collider and agreed with the opposite legal replay.
The 1,120 [delivery seals](hand_receipts.json) cover all 20 recipients.
A second execution reproduced the [archive](hand.npz).

## 2a and 2b · Movement on shared records

The [reader](hand.py) uses receiver 0's agreed readings. Each local
repair write advances the reference clock by π/(6 ln 3). Write numbers
identify matched comparisons in the preparation. No common physical
duration between arms is inferred.

The opening and all records through B−1 agreed exactly with the
unmodified mirror except for the intended signs. The two offers and
loop readings on B also agreed. Compare the treated arm with the
original, unreversed arm. A recovered movement means all 30 oriented
seam gains reverse. Recovery through consent requires that at every
write from release and equal stopping writes.

| Intervention | Attempts | All requested signs obtained | All 20 peer lists and complemented contact words on B | Movement on B | Equal duration | Movement through consent |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All differing signs together | 34 | 34 | 34 | 34 | 29 | 29 |
| One at a time when several differ | 22 | 22 | 9 | 10 | 9 | 8 |

Each of the ten pairs with multiple differences has **exactly one**
successful single-home intervention among those tested. The other
twelve fail on B. In run `48-0-1`, both arms stop on 47 despite unequal
movements on 41. After joint recovery the first later failures were
on 44 for `46-0` and `46-1`, on 42 for `50-2`, `51-1` and `51-2`.
See the [individual comparisons](hand.json). The pair labels encode
the start and q+1. The suffix names the targeted home or `all`.

### What changes the next contact?

For an edge from the lower to the higher home number, let d be their
difference in final loads on B−1, c its measured close and h the two
detector signs (zero when inactive). The [priority](../../unison_reply/law.py)
is d c − |d|(1 + h₁ + h₂)/2. Reversing both d and c leaves that expression
unchanged when the signs agree. Matching the peer lists and reversing
the preferred endpoints of the offers then complement the balanced
contact results, starting from complementary loads. The reader checks
the actual lists, words and gains, so a small numerical discrepancy in
close values cannot silently decide this comparison.

A follow-up calculation after acquisition uses only the readings through
B−1 to predict both sets of appointments. The targeted home ends on a
single. A sign change there can affect a priority only next to a vacancy
or double. Among the 46 isolated changes (24 plus 22), ten lack such a
neighbour and one more leaves all peer lists unchanged. Of the 35 that
change a list, 34 recover movement.

The exception shows why appointment changes alone cannot identify the
cause. On write 45 of `20-0`, changing home 8's draw restores the visit
order at 17 but leaves 7 visiting 16 first. Movement still fails to
reverse. Changing 16's draw instead makes 7 visit 17 first, recovering
all gains despite the remaining order difference at 17.

These comparisons isolate an effect of a recorded detector sign in the
next repair. They leave open whether the hand is a physical clock or a
particle, whether the electrical response defines energy and whether
there is a common gravitational effect beyond this measured feedback.

## Reproduction

From the repository root, with the Collider checkout alongside it,
run the following. The first command verifies existing deliveries
against new settlements. The reader requires only saved deliveries.

```sh
python -m model.candidate_laws.unison_relay.belt.hand_runs ../large-defect-collider
python -m model.candidate_laws.unison_relay.belt.hand
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/belt/test_hand.py
```
