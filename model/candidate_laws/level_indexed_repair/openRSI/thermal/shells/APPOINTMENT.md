# Can 40 set the next reading time in advance?

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** At receipt 95 observer 40 has the same local entries and carried marks on two purchases. Suppose 40 has already set the time of receipt 96 from this information alone. Then the marks **cannot** be immediate direct pulse reports on both purchases, whatever the stationary clock conversion. The obstruction is a reversal on 40's own clock.

[Signed records](fronts.json.gz) · [Exact replay and control](appointment.py) · [The first 93 readings](PILOTS.md) · [Earlier information at 3](FIRST_TIDE.md)

## The local comparison

Use the first lap, command, route and shift zero, thresholds 113 and 118. At clearance pay X at 3 and $1040-X$ at 10 together. Compare like intake priorities. Each entry in the table is the latest opposite receipt number known at the indicated local receipt, relative to clearance.

| Reader and X | 91 | 92 | 93 | 94 | 95 | 96 |
|---|---:|---:|---:|---:|---:|---:|
| 19, 312 | 88 | 91 | 91 | 91 | 94 | 97 |
| 19, 520 or 728 | 88 | 91 | 91 | 91 | 94 | 94 |
| 40, 312 or 520 | 89 | 89 | 92 | 92 | 92 | 92 |
| 40, 728 | 89 | 89 | 92 | 92 | 92 | 95 |

At 40 the signed slots including the issue after receipt 95 agree. So do the raw carried marks through 95. This refers only to these two local records. For 312 versus 728 the [joint payment past](../PAST_93.md) already differs at receipt 94. A separate donor report, a phase reading or access to an incoming signal before the next recorded receipt would change the timing test.

Assume every receipt immediately launches its number to the other station. Every pulse arrives after a fixed positive delay per direction within a trial, with no omissions. A pulse is readable from arrival. Use any stationary conversion and phases within each trial, writing $a_i,b_i$ for dates at 19 and 40 in those comparison units. Hearing number j means hearing at least j. Missing j means hearing strictly less. The delay cancels when subtracting a hearing and a miss on the same direction.

**312 and 520.** At 40, receipt 93 hears 92 and 96 misses 93. At 19, receipt 92 hears 91 and 94 misses 92. Hence

$$
b_{96}-b_{93}<a_{93}-a_{92}<a_{94}-a_{92}<b_{92}-b_{91}.
$$

Even one of these purchases rules out pricing each gap at 40 solely by local door phase and increase of the opposite mark under the pulse hypothesis. The gaps 91 to 92 and 94 to 95 both contain an issue at door 2 and the next receipt, with zero increase. The latter gap alone would already use the whole right-hand side.

**728.** At 19, receipt 91 misses 89 and 95 hears 94. At 40, receipt 92 misses 90 and 96 hears 95. Thus

$$
b_{94}-b_{89}<a_{95}-a_{91}<a_{95}-a_{90}<b_{96}-b_{92}.
$$

Subtract $b_{93}-b_{92}$ to obtain

$$
b_{96}-b_{93}>(b_{92}-b_{91})+(b_{91}-b_{89})+(b_{94}-b_{93}).
$$

So 40's three-gap interval must switch from **shorter** to **longer** than its single gap. Across trials only the sign comparison needs to repeat for a contradiction. A deterministic clock with the same initial preparation that prices elapsed gaps through 95 from the given local records and commits the next gap before receiving new information would repeat it. No corresponding agreement at 19 is required.

## What changes if 40 can check for a pulse?

The replay constructs dates reproducing **all 624 marks** over the 312 and 728 first laps, separately for each priority. The rates are equal and the physical delay in this example is 2,047 units in both directions. A relative shift of the date origins by 16 on 728 gives effective delays of 2,063 to 19 and 2,031 to 40. The local dates agree through receipt 96 at 19 and 95 at 40.

* Two units after receipt 95, 40 checks for pulse 93. On 312 the latest pulse is still 92. Record immediately.
* On 728 pulse 93 is already available. Wait for 95 and record one unit after it arrives.

The three-gap intervals are 156 and 4,098 against a single gap of 192. This extra check is a control, absent from the signed books. To find the example, the reader raises provisional dates until they satisfy local order and all pulse arrival and absence inequalities. It doubles these dates and shortens each doubled delay by one to avoid simultaneous arrivals. It then recounts all received pulses independently.

This supplies a schedule for the two lists of marks only. The repair carries information through intermediaries. It has supplied no independent flight time or advance timer. The [prefix fit](PILOTS.md) ends at 93, so this obstruction at 96 leaves it intact. Run `python3 -IBS appointment.py` here.
