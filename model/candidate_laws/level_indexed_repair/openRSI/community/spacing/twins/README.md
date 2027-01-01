# How soon can C distinguish two starts with identical U records?

**2a · Four readings are necessary and sufficient for a guaranteed difference when the phase is hidden.** Observer 0 counts arrivals from 7. On the same release compare starting at mark $n$ with starting at $n+131072$. Give two laboratories the same questions and keep their readings paired. All four U signs agree at every matched mark. C's **straight V** at outlet 32671746 on the width-five detector reveals the difference within four consecutive marks on positive L.

[Same effect with two equal purchases](PULSES.md) · [Check](check.py) · [Long books](../adaptive/long.json.gz) · [Detector and timing comparison](../adaptive/memory/README.md)

One deposit of 1,760,000 drives the [original source](../adaptive/README.md#protocol-and-evidence) on Level 2 and bounded Level 202 at both priorities. Use seed 1477. Take all 524,288 first starts from receipt 513 to 524,800 once each and retain actual successors, including those in the second window. Both laboratories use the same supplied conversion and separate detector copies with responses reconstructed from the 192 paid releases. Compare mask 5 with 7 on the first receipt at C.

| Number of consecutive comparisons | Pairs still agreeing on all of C's straight V readings, per book |
|---:|---:|
| 1 | 327,680 |
| 2 | 131,072 |
| 3 | 65,536 |
| 4 | 0 |

The guarantee concerns **matched** readings. Over the complete cycle each starting distribution by itself is uniform in phase. With only one unlabelled window even an adaptive decision rule has the same distribution under either translation on the repeating counter. If 0 discloses the receipt number, the two starts are already different by construction.

## Why one outlet suffices

Write $s$ for the first phase modulo $N=524288$ and $h=487483$ for its increment per feeder receipt. With $G=N/4$, the second phase is $s+hG=s-G$ modulo $N$. Translation by $-G$ preserves parity. At even phases both windows use the very same low word. At odd phases the high word $w$ changes by $-128$ modulo 512.

The [paid table](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/README.md) gives three exact identities, checked on every word.

* For any of the ten signed sharp preparations, all four U signs are invariant. If a common rule uses only these signs to choose the next question and wait, the two records stay identical by induction.
* On positive L at an odd phase C's straight V flips exactly when $w$ modulo 128 is below 96. This is $s$ modulo $G$ below 98,304. Otherwise **all twelve** potential signs agree.
* Whenever $w$ modulo 128 is at least 96, all twelve signs agree for each of the ten preparations.

There are two odd phases in four consecutive tests. At the next odd phase the increment is $2h=57462$ modulo $G$, so both odd phases cannot lie in the same missed interval of width 32,768. If the initial parity is disclosed before choosing offsets, just the two odd tests suffice. One such test can still miss.

## Why feedback cannot guarantee it in three

Allow the laboratory to choose arbitrary common positive waits from earlier replies. It knows neither the phase nor the starting ordinal. A comparison must ask the same question on both windows. Even giving the laboratory the full response table of the current word across all ten signed choices as extra information cannot guarantee success in three. This is an upper bound on available information, with no requirement to measure incompatible choices jointly. The proof allows the **first date to be fixed independently of the phase**.

Consider the transcript from word 96, for which the entire table agrees with its translate. If the next gap is even, choose an even starting phase with that low word. The first two observations both use low words and agree. The unused high bits remain free. Having determined the third offset, choose those bits to give high word 96 if this test is odd. If even, agreement is automatic.

If the next gap is odd, choose word 96 on both tests. Either starting parity permits that pair. One word fixes the low bits and the other fixes the high bits after accounting for the known carry. The checker constructs both starts for every odd displacement. The identical transcript fixes the third gap. Choose the starting parity for which that third test is even. All three comparisons agree. The same argument rules out a sure three-test guarantee with auxiliary random choices independent of the starting phase, by averaging failures over the finite set of starts.

The bound is a statement about these sign readers on the periodic counter. The four-test witness uses only actual successors on all four releases. The supplied decoder, matching of dates and access to detector copies remain experimental inputs. No independent oscillation or physical response to the timing choice is inferred.
