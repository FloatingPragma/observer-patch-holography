# When the two teams agree at the wrong price

**Both teams can separately report \(N/4\) while the joint sweep price is \(N/16\) or \(N/8\).** This control changes only the supplied tap preparation, keeping the two free guides, clock and phase convention of the [joint comparison](README.md). It tests the need for the matched launch family.

## 2a · One occupied profile on each path

At the chosen pre-A appointment use taps 1542–1545. Specify the launch by the profiles there, as for one term of the [signed preparation](../row_26/mark_limit.md). At an earlier release supply their inverse images under free evolution, with the same untouched collar. Use blank probability \(p=1/2\), and on each trial prepare \((\Omega-i\sigma\,a\otimes b)/\sqrt2\) with the usual hidden fair sign. Keep the charge fixed. Write
\[
 e=(1,1,0,0)/\sqrt2,\quad d=(1,1,-1,-1)/2,\quad o=(1,-1,0,0)/\sqrt2 .
\]
The ordered single-sweep means of F on e,d,o are respectively \((1-i)/2,(1-3i)/4,(-1-i)/2\). Thus the all-attempt score \(-N\langle\Im(F\otimes F)\rangle/p\), zero on blank, gives the following prices divided by N. The [test](test_marginals.py) also reconstructs them by simultaneous terminal colour signs with \(S\otimes R+R\otimes S\).

| First, second | e,d | e,o | o,d | o,o |
|---|---:|---:|---:|---:|
| Joint | 1/2 | 0 | −1/4 | −1/2 |
| E decoder | 1/2 | 1/2 | −1/2 | −1/2 |
| D decoder | 1/2 | 0 | 1/2 | 0 |

The E decoder uses \(4SR\) with factor \(-N/p\). The [D decoder](difference.md) uses its original anchor zero. Changing e to o alone leaves every D statistic fixed. Changing d to o alone does the same on E. Only the first column belongs to the original pair of taps.

## 2b · A control on agreement

Hide a fresh lottery over the four columns, with respective weights
\[
 (x,\ 3/4-x,\ 1/2-x,\ x-1/4),\qquad 1/4\le x\le1/2 .
\]
Both paths have fixed local mixtures and the same blank probabilities for every x. Even complete local histories on either isolated path have the same distribution, since the free turns are separate and no lottery label is supplied. Each team reports \(N/4\), but the joint price is \(Nx/4\). A rule using just the two marginal distributions must therefore err by at least \(N/32\) on one endpoint. The joint signs separate those endpoints with absolute error below \(N/32\) on each estimate.

This check concerns a signed action current. The negative entries outside the calibrated pulse family are allowed. They carry no identification with negative physical energy. Checking the launch coupling or comparing same-trial records remains essential before transferring the marginal readings.
