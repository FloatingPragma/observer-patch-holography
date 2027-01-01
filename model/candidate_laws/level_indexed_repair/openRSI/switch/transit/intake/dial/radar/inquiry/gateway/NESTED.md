# Which observer's tick takes longer?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observers 10 and 3 each record an issue followed by one credit tick. Their door and receipt codes agree. When they compare payments, 10's interval contains 3's interval and an extra receipt. On another pair in the same trial, the roles reverse. This excludes a common conversion from local codes to elapsed time with a fixed multiplier for each observer.

## Two comparisons on one preparation

Use row 7 of [the pulse records](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/pulse.json.gz). Start 19 first with ordinary priority and a single at 10. Observer 23 receives one grant after entry 186, its 64th receipt from 40. [Preparation](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/pulse.py)

Count entries from one. Digits 0 to 2 are outgoing doors. Digits 3 to 5 are receipts in incoming slots 0 to 2. Match each issue and receipt by sender, recipient and ordinal on that directed link. Each row shows the outer observer's issue and receipt and the intervening entries of the inner observer. Bold entries delimit the matching inner word.

| Word | Outer issue | Inner observer | Outer receipt |
|---|---|---|---|
| `23` | 10 entry 4 → | 3 receives at 2, records **3–4**, receives again at 6 and issues at 7 | → 10 entry 5 |
| `14` | 3 entry 91 → | 10 receives at 89 and 90, records **92–93** and issues at 94 | → 3 entry 92 |

Consider any additive comparison of elapsed times that respects local order, advances strictly on each receipt and places each delivery no earlier than its issue. The extra receipts at 3 entry 6 and 10 entry 90 force both containments to be strict. Even zero transfer time works for the argument. Observers need no shared time zero, matched issue spacing or common delay.

Let $s_i F(w)$ be the proposed duration in comparison units for observer $i$ reading signed word $w$. Both factors are positive. The first row forces $s_{10}>s_3$. The second forces $s_3>s_{10}$. **No fixed pair of multipliers works.**

Local codes omit peer identity. The outer issues go to the other observer. Both inner issues go to collector 42. A conversion that uses peers or earlier history remains possible. As a control, the [grouped comparison](SERVICE.md) at delay 100 respects all payments and orders. It gives outer and inner durations of 14,350 and 7,398 for `23`, then 9,850 and 6,499 for `14`. These numbers illustrate a compatible assignment in chosen units. The orders alone supply no duration scale.

## Can matching work bills identify equal intervals?

Use the [five-grant preparation](SERVICE.md#what-was-measured), row 391 of [the visit records](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/books.json.gz). Observer 21 reads `4204` at entries 102–105 and 8 reads it at 204–207. Each gains one credit. Observer 21 issues at 103 and receives at 105. Between these contacts 8 receives at 203, records the matching word and issues at 208. The receipt at 204 advances 8's clock before the interval from 204 to 207. Hence 21's interval is strictly longer.

On separate copies buy three issues, granting one unit after each refusal. At entries 102, 104 and 105 for 21 and 204, 206 and 207 for 8, both pay **1, 3 and 2 grants** and record the same outgoing words `201`, `120` and `120`. Even with those bills the common word leaves a difference. This separate trial allows unequal observer multipliers. The peer records differ.

Run `python3 -IBS nested.py` for the [exact check](nested.py) including [the purchase records](nested.json.gz). With model dependencies, `python3 -IB nested_prices.py` [repeats the purchases](nested_prices.py) in both traversal orders and checks the original eight journals and both report lists.
