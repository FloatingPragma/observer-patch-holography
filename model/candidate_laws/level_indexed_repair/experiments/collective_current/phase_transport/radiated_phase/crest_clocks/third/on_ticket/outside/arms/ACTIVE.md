# Which reply will the pilot hear next?

**Observer 1950 answered 298 consecutive pulses. Observer 1945 heard every answer in the predicted position.** Two different clocks date every original payment the same way before and after the instrument starts answering, each using its own calibration. Within each reconstruction every payment has the same positive flight time. The clocks disagree about other durations.

This is level-indexed repair v0.1 on a funded bounded Level 202 preparation. The final law remains open. [Initial question](INTAKE.md) · [Frozen predictions](ACTIVE_PLAN.md) · [Native runs](active_runs.py) · [Books](active.json.gz) · [Comparison](active.py)

On [freely released probes](../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/nested_clocks/README.md), two receivers repeat their entire local books while their interval order reverses. Another observer can predict the order. The recurring instrument and the free releases have different preparations.

## 2a · How the observers tell

Use the [joined source and pilot](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/ruler/feedback/README.md). In an ordinary block 1945 hears from 1932, then twice pays 1932, 1950 and 1922 in that order. Observer 1950 counts the two arrivals from 1945. Use one of these pilot periods as the unit. Count the marks from the original enrollment.

Keep the 150 blocks containing marks 400 through 699. An answer buys three payments from 1950, to 1949, 1945 and 1947 in order. Predict where 1945 inserts each reply in its own book. For an even mark predict after the fourth ordinary entry in its block. For an odd mark predict after the first ordinary entry in the next block. Match payments by sender, recipient and ordinal. Neither clock uses a service index to date a payment.

| Held exposures | After entry 4 | After entry 1 | Wrong slots | Payments checked per clock |
| --- | ---: | ---: | ---: | ---: |
| Ten irregular answers | 5 | 5 | 0 | 171,030 |
| Every mark from 400 through 697 | 149 | 149 | 0 | 171,894 |

Both 640-opening runs settled. Collar two and collar three with the opposite enumeration gave identical enrolled books. All 752 ordinary books repeat 150 times unchanged except for the inserted issues and receipts at 1950 and 1945. The other two recipients each hear once per answer. Moving just the first irregular reply past the next issue preserves the payment counts and breaks the prediction. The schedules share the same ordinary circuit. Their counts give no frequency estimate for other openings.

The [separate load experiment](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/ruler/work_clock/load_test/README.md) rules out one positive weight for every issue. Both clocks here also fit its one, two, three and ten answers. That comparison uses the four archived changing books and supplies the other ordinary books from the repeating block.

## 2b · A clock with four increments

For each ordinary receipt, count the issues since the last receipt, including across block boundaries. Use that count j and the ordinary numbers of receipts and issues per block. Each home has its own origin. All dates advance by two pilot periods per block. Impose one transit time t on every payment, strict order within every book and a minimum separation m between consecutive entries at a home. Require t ≥ m > 0. Choosing the largest m gives room to distinguish successive entries. It is an instrument design choice.

The table gives increments **in units of 1/24 of a pilot period**. They date receipts. The issue date is the corresponding arrival date less one unit. This last step uses both books.

| Ordinary receipts and issues | j = 0 | j = 1 | j = 2 | j = 3 |
| --- | ---: | ---: | ---: | ---: |
| Two and three | 34 | 43 | 5 | 14 |
| Three and three, setting I | 3 | 32 | 13 | 42 |
| Three and three, setting II | 3 | 33 | 12 | 42 |

A home with a single receipt or no issues divides 48 units equally among its ordinary receipts. The detector and pilot recognize the extra instrument payments by the specified contacts and direction. Keep their ordinary dates fixed. After each selected mark place the three extra issues one, two and three units later. Each arrives one further unit later. This distinguishes the instrument response from the ordinary oscillator. It assumes the response fits inside the original gaps. The two settings each admit fixed origins with these slots reserved on **every** pulse. Omitting any subset of replies leaves a strictly ordered assignment whenever the resulting books have that deletion pattern.

For instance, at 62737 the gap from hearing 62742 to hearing 62832 contains one issue. The two clocks assign it 32 and 33 units respectively. A finer independent return comparison inside that gap could discriminate them. The position of a reply is evidence for an order prediction. It does not measure a transit time or select a unique proper duration.

### What the books force under this rule

Write xⱼ and yⱼ for the first and second kinds of increments in pilot periods. Summing around the observed cyclic words gives

    x₀ + x₃ = x₁ + x₂ = 2
    2y₀ + y₃ = y₀ + y₁ + y₂ = 2.

The [exact reader](count_clock.py) writes each receipt as a local origin plus the sum of its increments. It substitutes the receiving date minus t for every issue. For two consecutive entries subtract the later date from the earlier, adding two to the later date when crossing a block boundary. Each difference is at most −m. In each walk below the unknown origins cancel. The reader checks the named entries and each coefficient separately.

| Walk | Sum of differences | Upper bound |
| --- | --- | ---: |
| A | 8/3 − 2x₀ | −3m |
| B | 2/3 + x₀ − y₀ − 2y₁ | −14m |
| C | −2 + 2t + 2y₀ + y₁ | −3m |
| D | −2/3 + 4t | −9m |
| E | −2/3 + 4t + y₀ | −9m |
| F | −2y₀ | −3m |
| G | −1/3 + 2t + x₀ − x₁ + y₀ | −12m |
| H | −2 + 2t + x₁ | −3m |

Walk A uses consecutive issues at 63159, 63201 and 63203. Equal flight preserves each pair's order on arrival. The three resulting differences at the destinations add to 2/3 + x₃ − x₀. Hence x₀ > 4/3. Walk B now gives y₀ + 2y₁ > 2, so y₁ > y₂. Walk C implies y₂ > y₀ and y₃ > y₁. Thus **y₀ < y₂ < y₁ < y₃**. A reader merging any two issue counts fails within the stated class. This conclusion requires the shared increments for each pair of block totals, repeating dates and a common flight time.

### Sharp limits

* Walk D gives t < 1/6. The reader supplies ordered assignments allowing ties at t = 0 and 1/6, and a strict interior assignment. Convex combinations therefore cover every interior t on the ordinary block.
* Half of A, half of F, G and H give 18m + 4t ≤ 1. Hence m ≤ 1/22. The ordinary witnesses attain it.
* With an even reply, 1945's entries 2 and 5 must enclose the outgoing pilot trip, two local gaps at 1950, the reply trip and one more local gap at 1945. Including entry 1 gives 2y₀ ≥ 2t + 4m by F. Substitution in E gives 11m + 5t ≤ 2/3. Hence **m ≤ 1/24**. Both settings attain the bound. The return must use the second of 1950's three issues for this argument.

### How much time can the same records leave open?

At 62737 take three successive arrivals from 62742, 62832 and 63112. Under the maximum separation rule above, the first gap can take **every value from 125/96 to 135/96 pilot periods**. The second is exactly 3/24. This is a range of compatible calibrations for a specified instrument design. It gives no error bar on physical proper time.

Measure dates in twenty-fourths of a pilot period. At m = 1 the active bound forces t = 1. The reply gives y₀ ≥ 3 and E gives y₀ ≤ 3. Walk A then requires x₀ ≥ 67/2. Two more closed walks from the [clock reader](count_clock.py) bound the first gap y₁. Each difference is at most −1.

| Walk | Sum in these units | Bound |
| --- | --- | ---: |
| LOW | 15 + x₀ − 2y₁ | −14 |
| HIGH | −118 + x₀ + 2y₁ | −17 |

Thus 125/4 ≤ y₁ ≤ 135/4. Both endpoints work with x₀ = 67/2, x₁ = 85/2. The [reply reader](active.py) checks both assignments against every payment on the dense and irregular runs. Mixing the two dates of each event with the same fraction preserves every linear constraint, including the minimum gap. Every intermediate value therefore works too.

The two successive gaps have a ratio between 125/12 and 135/12. An independent comparison at this one home could test whether the first gap lasts at least eleven times the second. It would separate the endpoints without synchronizing with another home. Repeating the existing reply schedule or relabelling the same payments cannot supply that comparison. Even an exact ratio would still need an independent link to proper time.

### The one-bit alternative

Give fraction p of the two periods to first receipts after an issue, divided equally, and the rest equally to all receipts. At homes without starts use equal shares. With common transit this fails A since x₀ = 1 − p. With individual transits at least t, **every** 0 < p < 1 and 0 < t < p/2 fits. At 62737 the interval from hearing 63112 to next hearing 62742 is (2+p)/3. Inside it fit two flights and the interval at 62742 from hearing 62737 to hearing 62739, of length 2(1−p)/3. Strict order gives 2t < p. Zero bonus fails, and p = 1 ties adjacent receipts. The [floor reader](intake.py) verifies the three closed triangle vertices allowing ties and a strict interior point. Mixing a small positive share of the latter with the vertices supplies every interior point.

The [larger clock survey](survey/README.md) adds paid marks at the passive receivers and changes the order of the incoming payments. It tests a different timing class.

### Replay

Run `python -IBS count_clock.py`, `python -IBS intake.py` and `python -IBS active.py` here. With native dependencies run `python -IB active_runs.py`. Archive SHA-256 `68d7259756fb68ec9c26c8dfcc062677dad51c25a11439e98a8dd15bf2017175`. The [ordinary train](RECEIPTS.md) tests a different timing premise without the pilot funding.
