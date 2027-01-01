# A second clock tests whether reversing a turn preserves its cost

**2b · Bounded Level 202, seed 1477, q97 at25.** On the [returns to 46](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/LOOPS.md) the same receipt interval can contain different journeys. If those intervals have equal converted duration, just two equalities between the waits for opposite turns at 170 predict a **strictly longer interval at 215** on the probe bought by 178 than on the one bought by 219. The two local payment words at 215 agree, as do the two usual reports. The sign requires no assumption that any journey is as short as possible.

## The measured comparison

Use the [census](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/census.json.gz), [additional labels](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/visits.json.gz) and [opening records](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/past.json.gz). Compare one grant per buyer, on separate copies within one source preparation. Repeat within retention, withdrawal and replacement. As in the [purchase protocol](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/census_native.py), every probe follows the ordinary payments. The buyer labels below select trials for comparison. They are absent from the local reader.

| Reader | Buyers in the core test | New word in hex, including all five bits | Incoming homes | Local credits | Latest from 0 | Latest from 25 |
|---|---|---|---|---|---|---|
| 46 | 170, 178, 219, also 135 and 174 for the sharper test | 0d090c0a0b08 | 71, 31, 27 | 90, 91, 92 | 153, 153, 156 | 110, 110, $z$ |
| 215 | 178, 219 | 0b0a0c080d09 | 170, 260, 264 | 8, 9, 10 | 156, 156, 156 | $z,z,z$ |

Here $z=113$ on retention or replacement and $114$ on withdrawal. The [source price at 12](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers/../README.md) is $z-111$. The table uses all three receipt events per reader. The senders' own credit numbers at issue also match, respectively $(57,105,116)$ and $(17,5,6)$. The local words and 46's two columns are archived. The columns at 215 and the sender counts are reconstructed by following the matched contacts from the opening, keeping the maximum count delivered so far. The replay checks the same reconstruction against the measurements at 46. No value carried over from the opening is treated as a flight duration.

Write $D_b$ for 46's interval from 91 to 92 on buyer $b$, $E_b$ for 215's interval from 9 to 10, and $\delta=E_{178}-E_{219}$. These are proposed translations of local intervals to one additive scale. Only differences matter. A common scale change preserves the test. **Transferring a duration because the listed records match is a calibration hypothesis.** An observer with additional reports can distinguish some of these trials.

## Three launches suffice for a sign

Allow a positive cost for each directed flight and a nonnegative wait for each turn $(a,b,c)$ from the incoming home $a$ through $b$ to $c$. Transfer each cost across occurrences within the preparation. A step includes the turn at its starting receipt, followed by the flight to the next receipt. Let $f>0$ be any lower bound on the finitely many flight costs. For turn $t$ let $r(t)$ denote its wait minus the wait on its reverse. Define

$$
 R=r(131,170,135)+r(215,170,131).
$$

The records give two bounds.

$$
\begin{aligned}
2\delta+2D_{219}-D_{178}-D_{170}+R &\ge 24f,\\
2\delta+2D_{219}-2D_{170}+D_{135}-D_{174}+R+r(219,174,135)&\ge34f .
\end{aligned}
$$

**Proof.** For each interval count the directed flights and the turns. Form the indicated integer combinations before adding the $r$ terms. In the first line the only negative counts are $-1$ on each of the two named turns at 170. Each reverse has count $+1$. In the second line the sole additional negative is $-1$ on the named turn at 174, with $+1$ on its reverse. Thus adding the indicated differences cancels all negative entries. The remaining flights number 24 and 34. [The integer replay](waits.py) checks these statements entry by entry from the paths, without a timing fit.

In particular, transferring one $D$ and setting $R=0$ gives $\delta\ge12f$. Making the third wait reciprocal as well gives **$\delta\ge17f$**, attained below. Even unknown $f$ fixes the sign. Conversely, insisting on equal $E$ and equal $D$ forces $R\ge24f$. At least one of the two named waits at 170 must exceed its reverse by at least $12f$. For imperfect transfer let the spread of the three $D$ values be at most $b$ and $|\delta|\le a$. Then $R\ge24f-2a-2b$. None of these conclusions assumes reciprocal flight costs.

## What follows at 69 if both clocks transfer?

On buyer 178 let $X,Y$ be 69's consecutive intervals at credits 47, 48 and 49. Keep the directed waits unrestricted. The step counts for

$$
 X+D_{135}-D_{170}+D_{219}-D_{178}+\delta
$$

are all nonnegative and include 42 flights. With the common $D$ this gives $X+\delta\ge42f$. The second gap contains six flights, and there are six further flights in $D_{178}$ outside both gaps. Hence with $\delta=0$ the **exact feasible region** for these intervals is

$$
 X\ge42f,\qquad Y\ge6f,\qquad D-X-Y\ge6f .
$$

To see sufficiency, take $f=1$. The directed waits in the [replay](waits.py) give $(D,X,Y)=(54,42,6)$ with $E_{178}=E_{219}=18$. Every one of the 17 original second excursions at 46 costs 54. Add any nonnegative delays to $(44,69,98)$, $(133,98,69)$ and $(31,46,27)$ respectively. Each occurs once in every second excursion and none occurs inside either $E$. They independently increase $X$, $Y$ and the remainder on 178. Rescale to any $f$. The region therefore holds even with all 17 second durations equal. It imposes no further clock constraints elsewhere.

At the minimum $D=54f$, 69 must find $X/Y=7$. Equal gaps need $D\ge90f$. No minimum principle is established. A competing fit with fully reciprocal waits gives $(D,X,Y)=(84,42,36)$, $E_{178}=24$ and $E_{219}=7$ in flight units. It attains the second bound by allowing different $E$.

## One extra bit can change the clock comparison

Among those 17 launches, compare these seven with the same listed word and 0 and 25 reports at 215. In each group the paths before and after the interval have identical step counts, including the turn that follows it. Thus common $D$ implies equal $E$ **within each group**.

| Buyers | Flights in $E$ | Latest count from 268 at credit 8 of 215 | $E/f$ in the reciprocal example |
|---|---|---:|---:|
| 143, 174, 178, 225 | 14, 12, 18, 18 | 0 | 24 |
| 219, 264, 319 | 4, 2, 2 | 2 | 7 |

With reciprocal waits and common $D$ the same strict ordering therefore holds across the groups. Whether 215 has heard a positive count from 268 at its **first** receipt predicts which interval should be longer. The seven-way grouping uses the stated word and two reports. It does not require the earlier payer-credit check outside the core pair.

As a control, reconstruct each of the 168 census buyers as a possible single reporter. Only 174, 219 and 268 separate the groups at 215 by its first or second receipt. By the third receipt 135 and 170 also do so. These are alternative passive columns on the same histories. A different preparation may change them. The extra bit licenses two distinct assignments and predicts an ordering under the stated hypotheses. To choose between the assignments physically, compare an independent phase accumulated at 215 from 9 to 10 on buyers 178 and 219 with the same frequency calibration. The present observations give neither that phase nor an independent flight floor.

Run `python3 -IBS waits.py` in this directory. The replay uses the three archived files above and the Python standard library.
