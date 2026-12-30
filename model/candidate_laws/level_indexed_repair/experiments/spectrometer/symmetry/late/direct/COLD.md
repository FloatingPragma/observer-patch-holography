# Can one observer tell when the next echo is due on both clocks?

**Yes, on a domain the receiver can identify before the reply.**
Across 64 ordinary settlements we made 3,922 forecasts. On each,
the next ticket in the same direction existed and came one intake
later at both ends. Extending that equality to all adjacent
comparisons fails 7,000 times.

This is [level-indexed repair v0.1](../../../../../RULE.md).
The final law remains open. The [prepared returns](README.md)
suggest counting one tick per uninterrupted group of receipts.
This [test](COLD_PLAN.md) uses no grants after the opening.

## 1 · Substrate

Use complete Levels 0 to 3, eight seeds 109061 through 109068 per
level, placement one, opening four and both priorities. Reversing
independent work reproduced the books and fingerprints. Ada and
Bea are at 0 and 11 on Level 0 and at 0 and 7 otherwise.

An [intake](../../../../collective_current/flight_clocks/interval_transfer/CLOCK.md)
is a consecutive run of receipts. Any receipt leaves at least one
payable unit. At least one debit must therefore separate different
nonempty arrivals at a station. Increment a counter on the first
receipt of each run, starting from zero. The chart gives no date
in seconds or common time origin.

## 2a · Observer measurements

Let V receive directly from U. Reconstruct U's debit \(d\) and
credit \(c\) from V's book [as before](README.md). U has
\(3+c-d\) spares just after this issue. Use the following rule.

1. Require \(c>0\). U must have discharged all its spares on
   some previous service. Lane zero does so on its first one.
   For lane one require an earlier direct report with zero
   remaining.
2. Require exactly two spares left at U after this direct issue.
3. V must already have issued. Count the cyclic steps through
   the next door toward U, including that payment. Require V's
   current spare count to cover those steps.

Use V's prefix only through this receipt. Later slots in the
same intake cannot undo its ability to reply.

**Why it works.** After one complete discharge U can receive
at most three units between services and will spend them all.
Thus the two remaining spares certify the first of three issues.
The next two use the other doors at the same credit. V's reply
guarantees U another intake. U spends its first unit back to V.
The two tickets are consecutive in this direction. Each station
receives on both relevant opportunities with no intermediate
intake. Other payments may change the number of receipts in those
groups. The proof uses the service rule to predict what each
station writes. The reader needs no service numbers.

## 2b · Shared events

| Level | Direct receipts | Selected | From Ada | Third comparisons | Raw credit failures on thirds | All adjacent comparisons | Unequal intake steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1,078 | 117 | 112 | 105 | 22 | 1,030 | 116 |
| 1 | 6,176 | 734 | 732 | 713 | 20 | 6,128 | 552 |
| 2 | 26,752 | 1,967 | 1,388 | 1,498 | 255 | 26,704 | 3,338 |
| 3 | 17,728 | 1,104 | 820 | 844 | 160 | 17,680 | 2,994 |

There were 47,812 direct receipts where this reader made no
forecast. Adjacent comparisons require a next ticket and positive
starting credit at the issuer. In each selected case we checked
the actual intervening reply, both outgoing tickets and the
sender's full intervening intake. Raw credits advanced by unequal
amounts on 745 selected intervals.

If the next ticket is itself selected, use the first two
comparisons to transfer the third. For matched readings \(x,y\)
the [affine test](../../../../../../../../Lean/Time/ClockComparison.lean#L168)
requires
\((x_3-x_1)(y_2-y_1)=(y_3-y_1)(x_2-x_1)\).
All 3,160 selected triples pass with intake counts. With credits,
457 fail. For example, on Level 0, seed 109063, ordinary priority,
tickets 11 through 13 from Ada give intake dates 10, 11, 12 at
Ada and 11, 12, 13 at Bea. The credits are 30, 33, 36 against
31, 34, 36. A fit to the first two credits predicts 37 at Bea.

**Where transfer stops.** On Level 0, seed 109061, ordinary
priority, Ada's tickets 25 and 26 go from intake 24 to 25
at Ada, but from 25 to 27 at Bea. Exact agreement on the
selected exchanges does not extend to an autonomous clock for
all contacts. [Other observers](EXTERIOR.md) can test where the
missing comparisons belong. An interpretation as metric time
would also have to distinguish travel from local processing.

These are exact counts of tests. Successive triples can overlap
and the priorities share the opening directions. No independence
or sampling error model enters the comparison.

Run `python -IB cold.py` here with NumPy and the native build
dependencies. [Reader and acquisition](cold.py) · [Books](cold.json.gz).
Use `--read` for the books alone. The uncompressed JSON has SHA-256
`08ac19b6e3a134ecdec2a65f15a6c7204810e13fd5f43d571a9494f208fa6598`.

[Replay the selected forecasts, wider control and withheld books in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=next-direct-receipt).
