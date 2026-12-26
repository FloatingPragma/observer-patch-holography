# Can two local return rates be distinguished from one turn?

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests an active clock for OPH-09 and a restriction on local memory for OPH-03. It uses [the alternating instrument](PROOF.md). The pulse sequence is supplied.

## 1 · Substrate

Each contact runs two histories, one starting at each end. Use every contact. Assign X to the history from the lower address and Y to the other. Start each at port 1. Alternate reports back and forth. A pair uses the forward comparison in frame $U$, then the reverse in $UF$, where $F$ is the proper port turn taking 5 and 7 to their opposites. Frames act on the calibration of the comparison. Between comparisons leave the response in the common chart.

Mark the pair successful if its two reported products agree. On a mismatch end that attempt. Keep the failed reports and use the signed returned port for ordinary repeats. Never retry. After the appointed number of pairs ask the terminal sharp question even on failures. Use ordinary repeats after it. Issue and relay all pages until coverage and final delivery. No global time enters the appointments.

One cycle consists of two pairs. Start with the identity frame and then use the turn fixing 0 and advancing the ring of 0 by one place for X or two for Y. Repeat this same cycle for the second appointment. In a successful pair the opposite analysing directions cancel the preference for either sign. The residual action is a rotation $R$ in the first frame. Its transverse cosine is $2C^2/(1-d)-1$ in the [local coordinates](law.py). The cycle is $U R U^{-1} R$ using the second frame $U$.

## 2a · Held predictions

Use 2,048 releases on 20 homes starting at seed 39100000 for one cycle. Use 512 on 80 homes starting at 39200000 for two cycles. Use the seed modulo three for the service order. Use independent indexed tickets per directed appointment. At one cycle choose port 1 with probability one half. Otherwise draw uniformly on the face 0, 10, 11 for X or 2, 4, 11 for Y. At two cycles use port 1. Freeze success before drawing the terminal ticket. No comparison uses a fitted angle or a phase from the simulator.

* On each hand at each size measure the fraction of all starts reaching the challenge with every pair successful. With $g=1/\sqrt5$ and $d=(3-2g)/5$ the predictions after $j$ cycles are $[(1-d)/2]^{2j}$.
* On successes measure the mean sharp product on port 1. The forecasts at one cycle are $-g/5$ and $-(5+4\sqrt5)/25$, respectively. At two they are $(90+11\sqrt5)/125$ and $(5-16\sqrt5)/125$. The first draft copied the X coordinate from the straight continuation. Before drawing tickets, multiplying the specified one-place frames gave this correction, also required by the return ratio below.
* On successes in the face arm measure the mean product across that random question. For both hands the forecast is the average of $(9\sqrt5)/25$, $(5+4\sqrt5)/25$ and $(20+\sqrt5)/25$.

For these ten scores use simultaneous 95 percent Hoeffding intervals with radius $b\sqrt{\log(400)/(2n)}$ where $b=1$ for success and $2$ for products. Use the applicable trial count $n$, conditioning on membership for a selected score. A missing score is inconclusive. Require all forecasts within their bands. Require both face lower ends above $(1+2g)/3$, the maximum for a mixture of ordinary signed resets made before the fresh question.

For each hand form the interval for $(1-m_2)/(1-m_1)$ from its port 1 bands intersected with $[-1,1]$. Require positive denominators and disjoint intervals. This challenges a shared return of the form $1-m_{ij}=a_i f_j$ with fixed sensitivity $a_i$ on both charts. It includes a single rotation observed with different tilts at the same two angles. The predicted ratios are $2-(17+\sqrt5)/10$ and $2-6/5$. This comparison assumes calibration transfer across sizes.

## 2b · Comparisons and limits

Both ends must read identical signed pages from their own reports and direct receipts. Audit every choice, product, relay, opening copy and final receipt independently. Repeat the first release at each size under all service orders. Keep the failures and whole-book digests. A discrepancy invalidates the run.

Two rates in selected replies would leave open independent clock calibration, changes of detector across sizes, a finite controller reproducing the answers and arbitrary waits between messages. Each hand has its own success condition. The quoted bands do not test two successful hands on every single release or determine a proper time.
