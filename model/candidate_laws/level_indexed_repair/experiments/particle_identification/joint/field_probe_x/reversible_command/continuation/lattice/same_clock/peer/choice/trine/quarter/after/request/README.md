# A late choice J can verify on the third receipt

**2a and 2b · Level-indexed repair v0.1, two bounded Level 202 placements.** At 32674306, J records two signs. A payment leaves J and reaches D at 32676947. D now chooses the reference question Z or the phase question M. By the third receipt J can tell **which question was asked and how it came out**. Changing the order of two earlier operations leaves J's whole Z payment word unchanged on every matched trial. In the balanced preparation it changes the positive M fraction from 48/96 to 72/96.

[Plan](PLAN.md) · [Width five](books5.json.gz) · [Width six](books6.json.gz) · [X reports](reports.json) · [Independent replay](check.py)

## When is the choice made?

In the [earlier measurement](../README.md) the controller chose which member of the third pair to fund after seeing the first two receipts. Here neither member gets a grant. The [contact list](wires.py) and [acquisition](acquire.py) give the following sequence.

1. Prepare the same three pairs and ask the first two questions. J receives signs $a,b$ and issues. Thirteen successive payments carry their joined mask to D's first receipt.
2. For M, D makes one funded issue. Its path to Y takes 19 payments. For Z, D makes three. The first continues to Y, the second returns to the previous relay and the third starts a two-payment path to X. At its own first receipt X makes five issues, Y four. These fixed bursts each pay the adjacent member of the third pair twice.
3. The first responding member pays its partner and sends its sign to the outlet. On Z the X branch gets there first. The other branch finishes with its sign erased. On M only Y is triggered. The reply at J is its third incoming sign $c$. Score the product $abc$.

The [replay](check.py) matches each directed issue to its receipt, checks masks, door rotations and causal order, and traces the actual reply back to the selected branch. Stopping the chain at its second downstream station leaves J's first two receipts and issue intact on all 128 Z prefixes per placement. D gets nothing and J has no third receipt. The apparatus supplies the grants, paths, decisions and precedence of the local bursts. Reversing traversal within each service lane preserves the books. Arbitrary delays of one branch were never assumed to preserve priority. No step count serves as a duration.

## Can J tell which question was asked?

The first two signs use masks 3 and 5 for plus, 7 for minus. The third uses 15 and 23 for plus, 31 for minus. A negative third sign makes the two choices indistinguishable in J's payment word alone. At each fixed pair of earlier settings four of the eight possible words for one choice also occur for the other. Comparing D's issue record resolves this.

There is a local alternative. [Register X with J](register.py) under the law's existing passive clock reports. On Z, X receives the request and then the reply from U before forwarding that reply. On M, X gets no payment. The report of X's latest credit at J's first three receipts is therefore **0,0,2 for Z** and **0,0,0 for M**. A zero means no report. This inference needs the two allowed commands and the delivery checks above. We checked the report by propagation on all 1,024 protected histories per placement and directly in native service on all 64 distinct combinations of setting and J word per placement. Every payment word stayed unchanged with registration.

For example, on instruction `111` J records `3c 1b 38` before D acts. The incoming signs are minus and plus. D receives `3c`. With one issue J finishes with `fd f9`, the X report is zero and the product is positive. With three issues J finishes with `7d 79`, X reports two and the product is negative. Drop the low three bits of each incoming byte to read the mask.

## A forecast for a choice that depends on the earlier reports

Use the [earlier calibration](../../PROOF.md) unchanged. The census covers all 64 writer instructions in both orders and all eight settings. Every product agrees with the earlier forecast. Fix the first two questions. The first D payload and its forwarded pages distinguish all four sign pairs. The pages matter because the same joined mask can arise in several ways. For each setting the **entire exterior payment history and forwarded pages**, including later service, are fixed by the three signs. This excludes the 39 private stations' books and the controller's accounts.

On each of the six enrolled axes, either pole and either gate order, every earlier pair occurs one quarter of the time. Conditional on any one pair, the fraction of each answer $r$ under command $q$ is the old $P_q(r)$. Thus for a choice rule $p(q|a,b)$ based on these earlier reports, with any additional randomization independent of the preparation,

$$
P(a,b,q,r)=\tfrac14 p(q|a,b)P_q(r).
$$

Both continuations of each history were run. The following policies are deductions from those branches. Use two copies of L+ and one of Z+ and the first two questions of Z. Here a joined mask 3 means both earlier signs were positive.

| D chooses M | Straight positives per 96 | Turned positives per 96 |
|---|---:|---:|
| Never | 48 | 48 |
| Only on mask 3 | 48 | 54 |
| Except on mask 3 | 48 | 66 |
| Always | 48 | 72 |

All sixteen deterministic rules for the four earlier pairs give 48 straight and $48+6k$ turned, where $k$ counts the pairs that select M. These are exact frequencies for the supplied tickets. The [phase representation](../../PROOF.md) survives this enlarged choice of questions. A classical account using the private instructions still fits. The experiment establishes neither spontaneous preparation probabilities nor general quantum conditioning.

## What fails with shared labels?

The third pair's extra bits protect the sign against union with the request. Revert just this pair to the original labels. Then even a request labelled 3 overwrites a positive V mask 5 with 7. Of 128 instructions and orders on each placement, 64 M products and 48 Z products change. The balanced M count stays at 48 in **both** orders, and Z gives 60 in both. The comparison needs separation between the command and the signal it probes.

Run `python3 -IBS check.py` here. With the [native dependencies](../../../../../two_returns/README.md#replay), run `python3 -IBu acquire.py` and `python3 -IBu register.py` to verify the archives. The two placements return identical trials. Reused tickets and copies supply no independent statistical precision.
