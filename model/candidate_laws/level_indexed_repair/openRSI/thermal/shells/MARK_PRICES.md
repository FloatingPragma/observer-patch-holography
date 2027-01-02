# Two enclosures test a local price for each advance

**2a and 2b · bounded Level 202 opening 1486.** On just C and D of [the three replies](THREE_REPLIES.md), stationary clocks at 19 and 40 which price each receipt gap by the advance of the other observer's mark, plus a price for the local door used, require a rate contrast **below 52/51**. The [square-root and linear comparisons](FRINGE.md) both exceed it. A third comparison, counting a receipt as 20 and a unit learned from the other station as 19, passes every endpoint path on all thirteen [six-purchase trials](SIX_CUTS.md). This is an order test and a competing prediction. Neither price is a measured proper duration.

[A joint price that fits C and D](JOINT_PRICES.md) · [A bound on four preparations](POOLED.md) · [A six-scan test](SIX_SCANS.md)

[Native archive](six_cuts.json.gz) · [Exact replay](mark_prices.py) · [Price of a return on a different command](ROUTE.md) · [Spread within one trial](TICK_SPREAD.md)

## The readings

Use command, shift and route zero, thresholds 113 and 118. Test each priority separately. From first clearance repeat a purchase without reset. For C and D give the following to (3, 10, 8, 21, 38, 23) each time.

| Trial | Grants | Receipts per purchase L at 19 | R at 40 |
|---|---|---:|---:|
| C | 520, 400, 97, 0, 0, 23 | 198 | 150 |
| D | 520, 406, 96, 0, 14, 4 | 198 | 144 |

Number receipts continuously from first clearance. Let $f_i$ be the latest count from 40 at $19[i]$, subtracting 122. Let $g_j$ be the corresponding reading from 19 at $40[j]$, subtracting 121. The first three purchases give two strict enclosures.

| Trial | Outside interval | Its two marks | Inside interval | Its two marks |
|---|---|---:|---|---:|
| D | 19[77,590] | 40, 430 | 40[43,430] | 77, 587 |
| C | 40[148,448] | 191, 587 | 19[194,587] | 148, 445 |

At D, 40[43] knows 19[77], and 19[590] knows 40[430]. At C the roles reverse. The paths use only local order and the matched payments that carry the marks. Use positive time along each path.

## The rate bound

Let $x_i$ denote proper time at 19 per unit of proper time at 40 in a stationary comparison on trial i. The clocks may have arbitrary offsets. Assume this conversion through the indicated intervals including any gaps across purchase cuts. At each station use any fixed price for the **difference** of the incoming marks on consecutive receipts plus any fixed price for the intervening issue's position in the three-door cycle. The two price tables can differ between stations. They must transfer unchanged from C to D. This includes a clock that just counts receipts and one that charges extra each time it learns a new mark.

Every interval here contains a multiple of three gaps, one issue per gap in the same repeating order. Its door contribution is therefore the number of gaps times the mean door price. The only mark differences on these intervals are 0 and 3. Write $p,q$ for the respective prices at 19 including its mean door price and $s,t$ for those at 40. They are positive because each difference occurs at every door phase and elapsed readings increase strictly. The replay counts every gap. The enclosures require

```math
x_D(217s+170t)<383p+130q,\qquad 294p+99q<x_C(168s+132t).
```

Divide and compare coefficients. Then

```math
\frac{x_D}{x_C}< \max\left(\frac{383}{294},\frac{130}{99}\right) \max\left(\frac{168}{217},\frac{132}{170}\right) =\frac{52}{51}<\sqrt{\frac{25}{24}}<\frac{25}{24}.
```

The last two ratios follow from the counts under the square-root and linear hypotheses, with any fixed gains. These prices read the incoming mark when dating the receipt. An independent [comparison of dates chosen in advance](NEXT_GAP_PLAN.md) uses a different class of clocks. No simultaneous starts, equal delays or separate durations of whole purchases enter the exclusion. It does not cover a price depending jointly on door and advance, earlier readings, additional instruments or an extra wait at each cut.

**One comparison to reserve.** Measure a stationary rate ratio on D against the same ratio on C, for example by repeated identified signals with independently controlled changes in delay. A lower confidence bound above $52/51$ rejects this class of additive prices. In the [three-turn comparison](FRINGE.md#what-the-launches-determine), with a, b, c in order D, E, C, test the equivalent condition $v(1-u)/(u(1-v))\lt (52/51)^2$ if both measured weights are available. Neither test requires the absolute clock gains.

## A rule which passes the order test

At 19 and 40 date receipts by $20i+19 f_i$ and $20j+19g_j$ respectively, in each station's own units. These are local readings from the carried counts in the archive. The first receipts are positive even with marks one below the opening. From the last receipt of purchase one onward, every pair of corresponding receipts one purchase apart in the six-purchase archive differs by

```math
A=20L+19R,\qquad B=20R+19L
```

respectively. The period follows by checking the delivered increments. No future grant enters a local reading.

**Try $x=A/B$**, taking the repeated intervals as matching durations. This last identification is a hypothesis. The replay multiplies the dates at 19 by B and those at 40 by A. All dated receipts strictly follow every opposite mark they carry in the exposure. The last receipts on both sides precede the first on either side in the next purchase. All dates fit between zero and $6AB$. Since every cross-station path in one purchase transfers a mark and the endpoint issues alternate with receipts, the other finite postings and clearance boundaries can be inserted in order. Interior stations may choose arbitrary dates. The two prices were chosen after inspection to give a competing fit. Neither an independent travel time nor a local energy law follows.

If one requires only these two endpoint rates in the static vacuum comparison, a varying mass is possible. In arbitrary units take $r_{19}=2,r_{40}=1,\lambda=0$. With $z=x^2/\min x^2$ over this panel take $M=(z-1)/(2z-1)$. Then $0\le M\lt 1/2$ and $F_{19}^2/F_{40}^2=z$. A single gain ratio fits all the rates. This supplies no comparison for a third station.

The rule gives $x_D/x_C=139748/139605$. On D, E, C the [short hold fraction](FRINGE.md#compare-two-clocks-on-the-same-preparation) is **1107/2234** (about 0.49552), compared with about 0.49235 and 0.48980 for the two excluded comparisons. Testing this requires that the assignment continue over the registered hold and use the same two-level instrument.

**Failure control.** At [Y = 780](WIDE.md), $L=432,R=192$. Try one unit per receipt and $c\ge0$ per unit of incoming advance. Use the corresponding period ratio $(L+cR)/(R+cL)$. At the two endpoints the records force

```math
19[395]\to40[188]\to40[355]\to19[643].
```

The advances over these intervals are 168 at 19 and 243 at 40. Thus even with arbitrary offsets,

```math
(248+168c)(192+432c)>(167+243c)(432+192c).
```

At $c=12/13$ the left side falls short by $45840/169$. At $13/14$ that one test passes by $1056/196$. The all-record control uses $c=19/20$. This illustrates why agreement of the two mean periods alone is insufficient.

Run **python3 -IBS mark_prices.py** for both priorities and all thirteen trials. The four intervals were selected after inspecting the archived records. The independent rate and interference comparisons remain open.
