# The eighth tick can stay regular. The ninth tests the clock.

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.**
Observer 40 can predict whether its next payment to 23 will be booked
before 23 pays for 38's eighth tick. One report makes the prediction
on all 84 ordinary preparations. At the ninth tick a stronger comparison
survives every registered pair of readers.

If repeated transfers take the same time in each direction, and clocks
preserve interval ratios on identical local histories, **the same number
of ticks at 38 must represent different relative durations**. Allow
variable waiting and all its ticks can stay regular. This separates two
clock hypotheses without attributing the difference to gravity.

[Signed records and bills](eighth.json.gz) · [Additional registrations](ninth.json.gz)
· [Native replay](eighth_native.py) · [Checks and example clocks](eighth.py)
· [Earlier outgoing clocks](OUTGOING.md) · [Waiting controls](WAITS.md)

## What the observers can predict

Use the [same opening](PING.md) and the twelve intake priority pairs.
After 38:9 supply $a=0,\ldots,6$ units to 38. From there use only
ordinary service. A separate copy measures the cost of six jobs there.
Reaching the same signed entries on copies with different reader pairs
lets us check each report. The two native traversals agree on every
book, bill and report for each registration. There are 84 settings,
each with 16 registrations. These are finite comparisons on matched
copies. No observer reads sixteen devices at once.

* Count signed entries from one. At **40:42** read 23's latest credit.
  Observer 40 then issues to 23 at entry 44. With a report of **17**
  that payment enters 23 at entry **35**. With **18** it enters at
  **37 or 38**. In every case 23:36 pays for 38's eighth receipt.
  The change comes at two grants, when the bill falls to four.
  The zero and two cases suggested the test. The other five doses
  give 60 further checks.
* For **one through six grants**, compare 8:34 with the issue from 21
  that pays for 38's ninth receipt. A bill of **five or four** predicts
  8's payment enters 21 first. A bill of **three or less** predicts
  the opposite. This second pattern was found in the records. With zero
  grants the corresponding issue at 8 has a different index.

## How a report keeps the eighth tick regular

Write $W_i$ for receipt $i$ at 38 and $[i,j]_u$ for the elapsed interval
between signed entries at $u$ in a proposed calibration. Give each
observer its own origin and positive unit. To compare intervals use
constant conversions over the tested window. A repeated delay includes
all work from issue through booking. It may differ by direction and
trial.

Match the three issues at 40 numbered 33, 37, 44 to entries $25,p,j$
at 23. Here $p$ is 27 or 28. The issues at 23 numbered 24, 30, 36
pay $W_5,W_7,W_8$. If each of these two sets of three transfers has
a repeated delay, subtraction gives

$$
 X=\frac{[33,44]_{40}}{[33,37]_{40}},\quad
 C=\frac{[24,25]_{23}+X[25,p]_{23}}{[24,30]_{23}}
   =\frac{[24,j]_{23}}{[24,30]_{23}},\quad
 R_8=\frac{W_8-W_5}{W_7-W_5}=\frac{[24,36]_{23}}{[24,30]_{23}}.
$$

Thus $R_8>C$ at report 17 and $R_8<C$ at 18. At each fixed priority,
the signed prefixes through 23:30 and 40:44 are unchanged. If those
alone determine interval ratios, one common $R_8$ fails. The new report
at 40:42 distinguishes the two cases in time to change $X$. The
construction below realizes $R_8=3/2$ throughout.

## Why a ninth regular tick fails

Keep the same priority pair and use positive grants. The only
required repeated delays now concern 8 → 21 and 21 → 38.

| Issues | Matched receipts |
|---|---|
| 8 entries 10, 23, 34 | 21 entries 3, 9, $k$ |
| 21 entries 4, 10, $q$ | 38 receipts 3, 6, 9 |

For one or two grants $k<q$. For three through six $k>q$.
Specifically $q=17$ with two grants and 16 otherwise. The following
threshold uses only ratios of local intervals.

$$
 Y=\frac{[23,34]_8}{[10,23]_8},\qquad
 T=\frac{Y[3,9]_{21}-[9,10]_{21}}{[4,10]_{21}},\qquad
 R_9=\frac{W_9-W_6}{W_6-W_3}.
$$

Repeated delays give $Y[3,9]_{21}=[9,k]_{21}$. Thus
$T=[10,k]_{21}/[4,10]_{21}$, while $R_9=[10,q]_{21}/[4,10]_{21}$.
All offsets and unit factors cancel. By strict order,

$$
 R_9(1),\,R_9(2)>T>R_9(3),\,R_9(4),\,R_9(5),\,R_9(6).
$$

**Why the same threshold?** Through 8:34 and 21:10 the signed
prefixes and every registered peer credit agree across the six doses.
Following all earlier matching tickets recursively gives the same
signed causal past too. Require the ratios in $T$ to repeat on these
prefixes, including the intervals joining receipts and issues at 21.
The clock may otherwise change rate. Uniform receipt spacing at 38
would give $R_9=1$ on both sides of a strict inequality.

A grant log, a communicated bill or a clock sensitive to additional
local information falls outside this test. The signed past at 8:34
reaches 38:12, hence passes the grant at 38:9 without recording its
amount. The past at 21:10 reaches only 38:7. At **8:35** the two
reports of 21 and 23, read on separate copies, distinguish the groups.
The pairs $(6,12)$ and $(9,18)$ select the first group. This later
information cannot set an earlier clock in the tested rule.

## Full controls and what remains open

For each priority pair the checker constructs dates for all seven
complete recorded windows together. At each observer give identical
local prefixes identical dates. Use the signed word, the grant amount
after 38:9 at 38, and three reports on registered copies (3 reads 8,
21 reads 38, 40 reads 23). These dates are feasibility examples in
arbitrary units. They are fitted to complete windows.

1. Give 38 a spacing of 200,000 through receipt eight, with entry 9
   one unit before receipt six. Require a delay of 20,010 on 38–23
   and 20,000 elsewhere. All books fit. The exact ratios obey both
   tests. A second fit uses distances on a static line with eight
   distinct positions as the fixed delays.
2. Keep the first set of travel times and allow nonnegative waiting
   before booking. Uniform spacing at 38 now works for **every**
   receipt. No changed travel distance is needed.

The checker identifies dates by local prefix, enforces one unit of
minimum separation between successive entries, and represents each
transfer equality by two opposite bounds. Removing its upper bound
allows waiting. It propagates the bounds and then checks all tickets,
orders and fixed readings directly. The [fresh request](PING.md) uses
separate settings and a different timing control.

The remaining physical comparison is to time or bound variation in
the two delivery intervals independently of the receipt spacing being
tested. The measured reversal alone determines neither a change in
optical distance nor a gravitational clock shift. OW-26 and OW-27
remain conditional.

Run `python3 -IBS eighth.py` here. With model dependencies run
`python3 -IB eighth_native.py` and `python3 -IB ping_native.py` to
reproduce the compressed records.
