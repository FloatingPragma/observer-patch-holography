# Can an unordered pair of readings give a signed count?

**Level-indexed repair v0.1 · 1, 2a and 2b · bounded Level 202, seed 1477.** The final law remains open. On the [earlier flights](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/RADAR.md) from 81, 33 and 52, one pooled number at each of two cuts sufficed. Subtract the numbers in either order. The result gives how many transfers separate the cuts and which came first. If the two delivery sites differ, it also identifies both inside the panel, with one common name for all exits.

[Plan](FLIGHTS.md) · [Local meter](meter.py) · [Replay](flights.py) · [Comparison of clocks](PRICES.md)

## 1 · How the workers form the number

Take one unit released on cleared, occupied sites. A payment to a vacancy or collection ends the flight. Use the site of the grant as the initial point. Each later point follows delivery, except that a final issue to collection has no receiving book. Pair payments by local order, direction and ordinal. The laboratory supplies membership, the contact chart, the launch cut and the grouping of reports at a later cut. The decoder sees no intervening books or dates. The grouping itself requires access to the matched flight. The law does not send this sum as a message.

Use an integer cost $c(u)$ per issue. Put $h=0$ outside and solve
$$
 3h(u)-\sum_{v\sim u}h(v)=3c(u).
$$
The three increments $h(u)-h(v)-c(u)$ sum to zero. Set the three door readings to the first increment, the sum of the first two, and zero, in payment order. Each participating worker reports its last setting less the setting just before its **first** issue since launch. It can save these two doors as it goes. Report zero until the first issue. No initial door needs to be inferred at a previously silent worker. Discarding full turns leaves this number unchanged.

## 2a · What the difference predicts

Let $S$ sum the reports. From $x$ to $y$ the increments telescope, giving
$$
 S_2-S_1=h(x)-h(y)-\sum_{\rm issues} c(u).
$$
The sum is signed in the order of the arguments. For unit cost the fractional part identifies the displacement whenever the [pair sums](README.md#1--what-is-left-after-discarding-complete-turns) are distinct modulo one. A zero residue leaves a common endpoint unknown. The integer cost still follows, including its sign. For the cost that counts only issues at $w$, subtract one if $x=w$ and add one if $y=w$ to obtain the signed receipt increment. Equal endpoints cancel. A grant adds no receipt.

The 27 payers of the first three A flights give 406 different pair sums including exit. On the separate [survey of 161 occupied sites](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/rotation/README.md) all 13,203 sums differ. These results depend on the chart. Two adjacent workers with two exits each give the same unit potential and fail the test.

**Rounding.** Round each of the three settings at each worker to the nearest multiple of $2^{-b}$. In the difference between two cuts the initial setting cancels, including the case when a worker first participates between cuts. The error over $n$ workers is at most $n2^{-b}$. The exact minimum circular separations of the distinct displacement residues exceed $1.50\times10^{-5}$ and $2.64\times10^{-9}$ respectively. The replay verifies twice the error is smaller using 22 and 37 fractional bits. For a known displacement, including a return, round the inferred cost to the nearest integer. Nine fractional bits suffice even for 161 workers. The sums use signed integers with room for their whole parts. These bounds cover rounding alone.

**Control on the first door.** The sign of the raw difference alone gives the order for a return. For different endpoints use the displacement table first. On A, 109 pays through door 0 to a vacancy at 80. The rounded reader recovers 109 to exit in one transfer. If 109 reports door 2 as its first door and 0 as its last, the reader reports exit to 109 and a signed count of $-1$. The reading passes the residue check. The first door since reset or the correct prior setting is essential.

## 2b · Comparison with the books

On the nine flights in A, C and B there were 492 transfers through the first exit, always to 118. Of 28,458 ordered comparisons, 1,144 had equal endpoints. All signed counts and identifiable endpoints agreed, including in reverse order. A second sum gave the receipt differences at 16. The 18 separate reports of 16 at the returning launchers 81 and 33 matched after adding the opening count at 16. Two of them still equalled the opening count.

The larger survey uses the same chart for all three openings. On each, 158 launches exclude 3, 21 and 65. All 13,336 comparisons from launch agreed in both directions. They include 608 returns to the launcher and six final issues to collection. Of 237 reports of 8 at 65, 162 were above 8's opening count, 69 equalled it and six were older. The reader predicted the increase above the opening, clipped at zero. It could not date the older news.

Exactly 66 launches gave a full triple at all three readers. For 396 gaps the signed counts and the changes at 3, 21, 65 and 8 all agreed. Grouping by opening, reader and ordinary word through the third receipt gave 14 groups. Eight admitted different transfer counts. Doubling the issue price at 8 changed the second to first interval ratio in 106 of 198 triples. The choice of instrument matters even with a common chart and a known order.

The tests reuse published releases, including C as a control. They are comparisons on overlapping books. They establish neither a universal clock nor that these payments follow a physical light path. The [archive reader](flights.py) checks SHA-256 on the decompressed marked flights, earlier 52 observations, opening books and three-reader survey before comparing their records.
