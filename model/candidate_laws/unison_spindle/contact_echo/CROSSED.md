# Can a later launch return first?

Test a specific ordering prediction from the actual [relay
settlements](RELAY.md). The two launches have the same endpoints,
the same appointments and the same relay. If both legs always
preserve the order of the decisions, so must the round trip. This
uses no conversion of reports to seconds.

## Selection

Search the first 192 settled pairs of the relay panel for a
counterexample. This is retrospective. Trace the two unit changes
from reversing an odd decision as in [the contact test](METHOD.md).
At each new home note the first transaction with a changed input.
Require two launch decisions at the same appointment in one home,
both reaching the same appointment in another home at least three
steps away. Both remote totals must be odd. Trace both remote
decisions the same way back to the original appointment. Look for
returns in reverse order. Use reports 1 to 47 counting from zero,
less than 16 reports in appointment order on each leg. Require
both launches before both remote comparisons and both remote
comparisons before both returns. Tracing one change at a time
can give a false match if the two signals need one another.
Check all four choices together.

## Prediction before the controlled runs

Use L2-4286093. Receivers 0 and 319 can compare the reports.
The [input controller](crossed.mjs) uses the complete standalone
Spindle and Loom kernels pinned in [the relay results](relay.json).
At the four listed local comparisons, exchange the two Gaussian
opening draws to realize every choice of which home wins on
an odd total. Keep all other draws in sequence. The settlement,
analogue readings, signs and delivery must run to completion on
each preparation. Reproduce the original setting exactly.

| Pair | Home | Peer | Local slot | Earlier launch | Later launch |
|---|---:|---:|---:|---:|---:|
| Launch | 7 | 6 | first | 22 | 27 |
| Relay | 78 | 66 | third | 37 | 35 |
| Return | 7 | 6 | first | 41 | 38 |

For each column let \(x\) be one if the opening favours 6 at
launch and \(y\) one if it favours 66 at the relay. The
calculation on the original records predicts the pair of
incoming loads in the order home, peer.

* At launch the earlier pair is (2,1) and the later (1,2).
* At the relay the inputs are \((1,1+x)\).
* At return the inputs are \((1,1+x(1-y))\).

The predicted inputs hold separately in every column regardless
of both settings in the other column. Varying a launch must first
change a local transaction at 78 at the listed relay slot. Varying
its reply must first change a transaction at 7 at the listed
return slot on the enabled branch. On the disabled branch all
transactions must agree. Keep the two orders of service and both
deliveries. A discrepancy in any controlled execution defeats
the stated table. This prediction concerns transaction words.
The loop and electric meters can respond at different events.
No run supplies a speed of light by declaration.
