# Two receivers agree on a scale for three trips

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
Observer 4452 can compare two returns. Observer 4468 can compare a
reference with a journey that takes those same two trips in succession.
Ten readings fix an additive scale that predicts **all 44 other
readings**. Each receiver reads four entries in its own book. The
scale describes this apparatus. Its relation to proper time and the
final law remain open.

[Plan and opening menus](NESTED_PLAN.md) · [Books](nested.json.gz)
· [Acquisition](acquire_fork.py) · [Independent replay](nested.py)

## What the two observers read

Use separate copies. Seed 1477, placement zero. Only the receiver
starts above one unit. No one intervenes during repair. With two
units the receiver issues once, waits for the return, then issues
again. With three it issues twice in one visit. Read what follows.

| After two issues | Reading | Sign |
|---|---|---:|
| First route returns, then an issue | First earlier | − |
| Both return before the next issue | Balance | 0 |
| Second route returns, then an issue | Second earlier | + |

A balance is a local distinction. The receiver has enough stock to
issue on its next visit after either return. So two receipts before
that issue mean one intake. Reversing priority reverses their order.
At every unbalanced setting the earlier payer stays the same.

At **4452**, call the trips X and Y. They end from 4363 and 4455.
At **4468**, a reference returns from 4427. The other route goes to
4452, takes X and Y in succession and returns from 4471. How do we
know they are the same trips?

* Match each payment by door and ordinal in the two signed books.
  In the serial controls the entire list of directed contacts on X
  repeats at both receivers' preparations. It depends only on i.
  The same check holds for Y at j and the reference at k. All
  payloads on the compared paths are empty.
* The approach to 4452 has four payments and the way back has 14.
  Both lists are fixed. In the 4468 comparison, 4452 receives
  from 4477, 4363 and 4455, issuing between receipts and after
  the third. Those six postings agree in **every** setting, even
  where the result at 4468 changes.
* The [two-path check](FORK.md) follows both routes in the
  comparison runs through the first return. Even the shortest
  reference reaches 4468 after the other trip has left 4452.
  No conclusion needs the losing route to survive later encounters.

Thus 4452 also participates on the 4468 run. Its separate
comparison uses another opening. Matching the paths uses pooled
records. The law does not send one receiver the other's book.
In a [follow-up](MARK.md) one extra unit lets both identify
which trip contains a detour, even when the sum is unchanged.

## A scale from the readings alone

Give each trip a score. Ask whether **one additive description**
works. Use the sign of $X_i-Y_j$ at 4452 and $T_k-X_i-Y_j$ at 4468.
The reference score $T_k$ absorbs a fixed cost for the approach and
return. The descriptions can use different origins and positive
units. A balance means equality **in this description**. Neither
service counts nor lengths enter the following calibration.

The three diagonal balances at 4452 give $X_i=Y_i=s_i$.
The positive reading at $(1,0)$ gives $s_1>s_0$. At 4468 both
$(0,0,0)$ and $(-1,1,0)$ balance. Thus

$$
s_{-1}+s_1=2s_0 .
$$

Choose the middle as zero and the positive step as one. Then
$s_i=i$. The other four planned balances set $T_k=k$ for the
remaining references. This determines all scores up to the
choice of origin and unit. Moving the trip origin by a adds
$2a$ to the reference.

| Other settings | Predicted first earlier | Balance | Second earlier | Disagreements |
|---|---:|---:|---:|---:|
| 4452, sign of $i-j$ | 3 | 0 | 2 | 0 |
| 4468, sign of $k-i-j$ | 18 | 3 | 18 | 0 |

All 54 settings ran with both intake priorities and both traversal
orders through settlement. The opening calculation selected the
apparatus and gave the predictions before the native runs. The
44 settings were withheld from calibration. They are designed
comparisons on one opening family.

## Must both contributions have the same gain?

Allow 4468 to use $T_k-g_X X_i-g_Y Y_j$ with separate fixed positive
gains. The **withheld** balance $(1,-1,0)$ matters. Put
$a=s_0-s_{-1}$ and $b=s_1-s_0>0$. Comparing the two crossed
balances with the centre gives

$$
g_X a=g_Y b,\qquad g_X b=g_Y a .
$$

Hence $a=b$ and $g_X=g_Y$. The common gain can be arbitrary.
With only the first equation unequal steps and gains would work.

For a finite resolution suppose the inner diagonal residuals have
magnitude at most $\epsilon_I$ and each of the three outer central
residuals at most $\epsilon_O$. Write $A=X_1-X_{-1}$ and
$B=Y_1-Y_{-1}$. Subtracting the crossed readings gives
$|g_X A-g_Y B|\le 2\epsilon_O$. The inner readings give
$|A-B|\le 2\epsilon_I$. Therefore, for $A+B>0$,

$$
\frac{|g_X-g_Y|}{g_X+g_Y}
\le \frac{2\epsilon_I+4\epsilon_O/(g_X+g_Y)}{A+B}.
$$

The records give exact categories. They supply no value for either
tolerance in physical seconds.
Allowing [unknown balance widths](SEVEN.md) makes gains from
just above a quarter to just below four times the other gain
possible on this menu. A wider menu tightens both limits.

**One receiver alone.** At 4452 alone the levels 0, 1, 3 give the
same signs as 0, 1, 2. At 4468 alone equal sums at fixed k force
equal increments in an additive description. But adding a constant
to every X and subtracting it from every Y preserves those sums
and can reverse the comparison at 4452. The two readings constrain
different aspects of the scale.

## What remains free?

A second description reproduces every window. Count one payment on
each active path per alternating service until the first return.
The trip counts are $8+2i$, $8+2j$ and $34+2k$ for the reference.
The fourth route has $18+(8+2i)+(8+2j)$ payments. These counts
predict the signs exactly. The detector never reads an elapsed
duration. The [freedom to assign relay waits](../../openRSI/thermal/shells/REISSUE_TIMES.md)
remains. For instance, an increasing clock can give the two issues
dates 0 and 1 and two ordered receipts dates 4 and 6. Changing 6 to
4.5 preserves the book and reverses the relative round-trip durations
when the first issue returns first. The dates illustrate freedom
in translating records.

A clock test needs an independent reading that can distinguish
these translations and a check that a trip keeps its duration
when taken alone, in sequence or beside another. The result here
is agreement on the recorded comparisons within this finite menu.

Run `python -IBS nested.py`. Repeat with `python -IB acquire_fork.py nested`.
The decompressed SHA-256 is
`779c30aacfa0ddd812444b322d485e47a5a4bb7b839817430740e489db4a1890`.
