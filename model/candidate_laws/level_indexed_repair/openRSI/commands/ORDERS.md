# Two reversible commands on the same two answers

**2a · A finite prediction on the seven-buyer circuit.** On opening 3, ask U
whether C pays in the same intake as U's fourth primary mark. The answer
after T then J is **yes**. After J then T it is **no**. Each order uses 44
payments by the seven sites, no extra funding, the same outside payments
in every service round and the same final analyzer. On opening 14 both
orders cost 40 payments, and both answers reverse.

This forecast uses the [rim records](../../experiments/collective_current/phase_transport/half_rate/independent_time/RIM.md) and the specified permission
rules below. The [native intervention check](RUN.md) subsequently reproduced
both orders, the inverse controls and a control with both callbacks disabled.
The controls use local receipts as triggers, as in the [two-payment pulse](../../experiments/collective_current/phase_transport/half_rate/independent_time/turn_pair.py).
A laboratory supplies the two permission rules, the service stops and
the repeating outside drive. It never selects a desired outcome. The
ordinary release alone carries out neither new command.

## What is retained

Use the third six-stripe preparation, with the two other circuits blank.
The first row names the complete Level 5 experiment. The second gives its
[local Level 202 chart](../../experiments/collective_current/phase_transport/half_rate/independent_time/PASSIVE.md). The arithmetic applies while the
four exterior comparisons repeat. The replay reads the Level 5 books.

| | U | C | B | H | V | D | W | P | S |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5 | 2034 | 2039 | 2036 | 1995 | 1998 | 1993 | 2032 | 2045 | 1941 |
| 202 | 65180 | 65183 | 65176 | 65165 | 65166 | 65163 | 65178 | 65157 | 65171 |

P and S each pay U. U counts them separately on its own book. Begin after
the entire intake of the first S. End each command at the next S, after
any immediate internal replies. Only the ordering of services enters.
No service index is an elapsed time. Use the sign and door of each
payment without its optional source marks. The [passive controls](../../experiments/collective_current/phase_transport/half_rate/independent_time/PASSIVE.md)
strip those marks on all 96 preparations.

At an S cut allow four alternatives. On a separate copy give one buyer
twelve jobs, granting a unit only on refusal. The number immediately
available is twelve minus its price. Its first payee identifies the
ready door. These seven single-buyer tests are taken on separate copies.
For bits \(x,y\) the reports in table order U through W are
\[
 n=(1+x,0,y,0,3-y,0,2-x),\qquad
 d=(2,x,2y,2y,0,1,x).
\]
Here the indices of the three doors at each station start at zero, from
the earliest interior neighbor in table order. U's price is \(11-x\),
B's \(12-y\). More simply, without any purchase, U can read both bits
on a passive continuation. Its next P and S intakes have a payment from
C exactly when \(1-x\) and \(1-y\) respectively equal one. This is the
common analyzer. It looks only for co-receipts in blocks of receipts
bounded by issues. The first preceding issue and the next issue are
present on these readings. If another command is issued, use a passive
copy for this question. On opening 3 U reads 10 at P2,S2 on the original
free run and 11 during J. The two orders are compared after the final
command by exactly the same passive test.

The archived single-buyer tests are at the fifth S. [orders.py](orders.py)
also reconstructs the first S by the opening dispatch and the recorded
boundary. It checks U's first ten intakes and all seven archived prices
and first payees against this reconstruction. The fifth S repeats the
first S on these reports. The bits do not identify the complete journals.

| Opening in aliases.json.gz, from zero | Bits at the first S | U's two later answers under passive service |
| ---: | --- | --- |
| 54 | 00 | 11 |
| 3 | 01 | 10 |
| 14 | 10 | 01 |
| 1 | 11 | 00 |

## Permissions

After an S cut, serve the next two alternating pairs of lanes, through
the next P and then the next S. Each paying site ordinarily spends its
available surplus up to three. The following two gates can be enabled
independently. The first two half-services are untouched.

* **B gate.** At the even dispatch just after P, allow B up to two
  payments. At the next S intake, if B has just received a payment from C,
  allow B then H one payment each immediately, holding all other sites.
* **W gate.** At that same even dispatch allow W up to one payment.
  At the next S intake, if W has just received a payment from D,
  allow W then C one payment each immediately, holding all other sites.

Evaluate the triggers on the completed ordinary intake before any extra
payments. If both fire the paths are disjoint. No one chooses a payee.
On the allowed reports B pays H and H pays V, or W pays C and C pays U,
as dictated by the next doors. A held unit remains with its owner.
Without a qualifying receipt there is no immediate permission even if a
unit is waiting. This last distinction is essential.

The lab supplies the cuts relative to U's payer ordinals. There is no
assumption that a distant observer learns U's ordinal instantly. During
each command the exterior and the other sites run as in the passive
trial except for the specified holds. The extra paths are internal. The
replay checks every ordinary outward contact at each of the four
comparisons against the reference book. Thus by induction the next
external inputs, priorities and unmarked payer records stay the same.
A claim about equality of payloads or internal journals would require
additional tests.

## Derivation

Right after P the available jobs at U, B, V and W are
\((2-x,2+x,y,2-y)\). B's first two payments go to C and outside, and
its possible third to H. W's first goes outside and its possible second
to C. At the S intake C pays B exactly for \(x=0\). D pays W exactly
for \(y=1\). Those two tests survive either cap on the earlier dispatch.

The B gate holds back B to H to V for \(x=1\) and advances it for
\(x=0\). The W gate holds back W to C to U for \(y=0\) and advances
it for \(y=1\). The other jobs and next doors follow by cycling the
three contacts. The terminal report is always one of the same four.
The replay checks the entire fourteen-entry report, each funded debit
and every next readout, including the versions without a pulse.

| Command | B gate | W gate | New bits | Inverse |
| --- | --- | --- | --- | --- |
| F | off | off | \((1-y,1-x)\) | F |
| T | on | off | \((1-y,x)\) | L |
| L | off | on | \((y,1-x)\) | T |
| J | on | on | \((y,x)\) | J |

Each inverse uses ordinary forward payments on the continuing circuit.
In particular there is no reset between commands. For any word of
length \(k\) taking \((x,y)\) to \((a,b)\), the number of payments
by these seven sites is \(21k+2(a-x-b+y)\). This follows by adding
the four one-command counts in the replay, with the bit differences
telescoping. An energy interpretation would require a calibration.

* T then J takes \((x,y)\) to \((x,1-y)\).
* J then T takes \((x,y)\) to \((1-x,y)\).
* T then J then L then J complements both bits. T then L, L then T,
  J twice, and T four times restore both.

U's first later P intake distinguishes the two orders on **every** input.
The following S intake also distinguishes them. After
the two commands these are P4 and S4. The four-command test can use P6.
The observed exterior repetition through the first 22 comparisons
suffices for all these predictions. Further repetitions require the
same drive. The same-site reader, labels, ticket ordinal convention and
permission rules are fixed in advance. The occurrences of a given P or
S on U's clock can fall at different total local credit numbers.

| Opening | T then J, P4 and S4 | J then T, P4 and S4 | Payments in those orders |
| ---: | --- | --- | --- |
| 54 | 10 | 01 | 40 and 44 |
| 3 | 11 | 00 | 44 and 44 |
| 14 | 00 | 11 | 40 and 40 |
| 1 | 01 | 10 | 44 and 40 |

This is a reversible action on the algebra of the two retained future
answers for these preparations. It is the eight symmetries of a square.
The actions fail to commute even though both answers are jointly
readable and all tests are classical. A complete opening or a journal
can retain more information. The result alone cannot identify a
quantum phase, establish a noncommuting measurement algebra or show a
twelve-port gauge response.

## Why the trigger matters

This four-report experiment admits a short obstruction for fixed
permissions. Order the reports by increasing \(x\) and decreasing
\(y\). The bottom is 01 and the top is 10. Increasing \(x\) advances
W and C by one job each. Decreasing \(y\) advances B and H by one job
each. In each case the available jobs change by exactly the corresponding
transfers.

Compare two such ordered reports on the same predetermined list of
site permissions and outside inputs. Count the issues at each station
from a common reference, including the extra initial issues just given.
The vector of cumulative issues remains ordered. Indeed if one station
has made \(d\) issues and received \(r\) jobs including its opening
supply, a grant of up to \(k\) permissions takes its count to
\(\min(d+k,r)\). Its incoming supply is nondecreasing in every
neighbor's cumulative issue count. The claim follows inductively, also
for lane-wide service.

If both outputs again lie among the four reports, the cumulative count
difference is uniquely determined by their doors and holdings. Two
solutions would differ by full three-job turns at each site. The net
effect of these turns is minus the matrix \(3I-A\), with \(A\)
the internal adjacency. Its determinant is 816. Therefore their
difference must vanish. The outputs are ordered too. A permutation of
a finite ordered set preserving the order is an order automorphism.
Here it must fix the bottom and top, leaving only identity or their
intermediate pair exchanged. They commute. The actual early-pulse
route alone, if tried unconditionally on the four S reports before
the first dispatch, simply sets \(y=0\). It merges alternatives.

The new permissions use one specified **incoming contact** at each
gate. On these four inputs the [two local receipt counts](MEMORY.md)
suffice. A permission conditioned only on current availability omits
this information. The
[larger panel](ORDER_LIMIT.md) tests the restriction to these four
reports independently.

## Replay

Run `python3 -IBS orders.py` here. It uses [rim.py](../../experiments/collective_current/phase_transport/half_rate/independent_time/rim.py) and its archives. The archive reader verifies the
original SHA-256. This calculation alone runs no new service. For acquisition and the
independent reader see [the native intervention check](RUN.md).
