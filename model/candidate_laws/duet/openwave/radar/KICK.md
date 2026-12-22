# How long does the first move show up in later positions?

**After four further ready replies the randomized move versus hold
contrast is 0.901 contact steps along the launch tangent.** It shrinks
to 0.389 by 64 replies. The opportunities subsequently offered to
the traveller tend to reduce the initial displacement. Later choices
between moving and holding are consistent with fair settings.

[Reader](kick.py) · [First 96 releases](../frames/launch.json.gz) ·
[Next 48](../frames/second.json.gz) · [Original experiment](../frames/FREE.md)

## 2a · The random comparison

Follow only the sign launched at home 0. Its opposite starts at 13.
Reverse both signs on alternate releases. All homes begin with
reserve 8.5 and hand $e_4$, all contacts blank. The first comparison
reuses two previously examined simulation archives. A separate
check below uses a further 192 releases.

Use the first approved, funded odd question involving this sign.
Its partner $j$ names the comparison direction even on a hold.
[Duet](../../candidate.py) draws the setting fairly, the ready test
ignores that setting and the budget test requires **both** branches
to be funded. Thus conditional on the history, contact and approval,
the sign moves with probability one half. The first setting gives
77 moves and 67 holds. Record $b=+1$ for a move and $-1$ for a hold.

Starting **after** that question, count all the current holder's
ready replies, including faces, reserves, partner waits and unfunded
questions. Count a transfer once at departure and continue on the
receiving list after the shared entry. The two detector answers on
an odd question identify a move, checked independently from the
setting and sign. At a strict meeting count that reply and freeze
the last live address for all remaining comparisons. This convention
assigns no further ticks or motion to a cancelled sign. A meeting
before any eligible question would contribute zero everywhere.
No such release occurred. No chronology between disjoint lists enters.

## 2b · The direction read from contacts

The first release of each archive supplies all 30 contacts by name.
Use [the three-mode chart](REGISTRATION.md) on their common graph.
For contact distance $d$, the Gram entry $G$ takes the values
$(1,c,1/3,-1/3,-c,-1)$ at $d=0,\ldots,5$, with $c=\sqrt5/3$.
Project the address $h$ onto the launch tangent toward $j$ in units
of that neighbour's projected displacement,

$$
X_j(h)=\frac{G_{hj}-cG_{h0}}{1-c^2},\qquad X_j(0)=0,\quad X_j(j)=1.
$$

This is a bounded projection on a supplied spherical reconstruction.
It requires no port orientation, absolute length or fitted speed.
For the two other neighbours $p<q$, the transverse control
$(X_p-X_q)/\sqrt3$ starts at zero in both arms. Its later value
checks sideways bias under this naming convention.

## Separating the initial displacement from later choices

At each horizon use $Y=2b X_j(h)$, averaged over **all** releases.
Fair assignment gives the mean position under the first move minus
the mean under the first hold, with the subsequent lottery left free.
This compares the whole setting, including any changes in budgets,
turns and field. The initial response has expectation one per eligible
launch and observed mean $154/144=1.06944$.

At every later eligible question let $m$ indicate a move and
$\delta=X_j(\text{partner})-X_j(\text{holder})$. The actual
increment $2bm\delta$ splits exactly into the half-chance contribution
$b\delta$ and the residual $b(2m-1)\delta$. The reader checks this
identity on every path. Offers count all later eligible questions.

| Further ready ticks | Cancelled | Offers | Response ± SE | Opportunity sum ± SE | Residual | Transverse ± SE |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 203 | 0.901 ± 0.107 | −0.187 ± 0.061 | 0.019 | −0.133 ± 0.090 |
| 16 | 6 | 754 | 0.623 ± 0.127 | −0.523 ± 0.099 | 0.077 | 0.007 ± 0.133 |
| 64 | 61 | 2,427 | 0.389 ± 0.132 | −0.859 ± 0.187 | 0.178 | −0.100 ± 0.149 |

All sums in the response decomposition are per release. SE uses
the sample spread across $N=144$ independent releases divided by
$\sqrt N$. Since $|X|\le (3+\sqrt5)/4$, Hoeffding's inequality
gives a conservative simultaneous 95% half-width 0.6751 for the
three response means. The bounds concern this fixed comparison and omit any adjustment
for other retrospective analyses.

The residual is a martingale sum $R$ before division by $N$.
Each increment uses the offered direction before revealing the
fair setting. Future opportunities may depend on that setting.
With $V=\sum\delta^2$ over all releases, the observed scales
$\sqrt V/N$ are 0.062, 0.118 and 0.208. Conditioning on the
entire realized route would invalidate the fair-coin argument.
For a finite bound, $\exp(\lambda R-\lambda^2 V/2)$ has expectation
at most one by the fair-sign cosh bound. Mixing over a centered
normal $\lambda$ of variance $1/N$ and using Markov's inequality
at each horizon gives, jointly with probability at least 95%,

$$
|R|/N\le\sqrt{2(N+V)[\log(3/0.05)+\tfrac12\log(1+V/N)]}/N .
$$

The three limits are 0.304, 0.441 and 0.716. The comparison leaves
room for memory through which directions become available. A
displacement can persist simply because the first step has yet to
be undone. These records alone establish neither a continuing
velocity nor an inertial mass.

## Check on a separate 192 releases

Keep the original reader, projection and horizons. Apply them to
[releases 144 through 335](fresh.json.gz) from the [same generator](fresh.py).
All reached the first setting, with 102 moves and 90 holds. The initial
mean was 1.0625. The check uses its own denominator throughout.

| Further ready ticks | Cancelled | Offers | Response ± SE | Opportunity sum ± SE | Residual | Transverse ± SE |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 273 | 0.836 ± 0.086 | −0.201 ± 0.057 | −0.025 | 0.018 ± 0.076 |
| 16 | 14 | 998 | 0.549 ± 0.114 | −0.484 ± 0.087 | −0.029 | 0.010 ± 0.122 |
| 64 | 93 | 3,114 | 0.422 ± 0.122 | −0.680 ± 0.157 | 0.039 | 0.080 ± 0.127 |

The response half-width from the same bound is 0.5847. The three
residual scales are 0.057, 0.104 and 0.185, with limits 0.271, 0.388
and 0.634. The decline recurs in this group. Almost half the
64-tick comparisons now use a frozen location.

Run `python -B -m model.candidate_laws.duet.openwave.radar.kick`
from the repository root. `pooled` covers the original 144 and
`new` covers the subsequent 192.
