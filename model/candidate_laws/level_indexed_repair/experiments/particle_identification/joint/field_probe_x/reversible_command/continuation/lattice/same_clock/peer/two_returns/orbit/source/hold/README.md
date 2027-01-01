# Does stretching the gaps rescue the held sign?

**2a · An exact check on a proposed readout.** F compares two outgoing payments. Suppose a display holds F's answer between comparisons and the reader starts uniformly in elapsed time inside the specified window. No assignment of positive durations to those gaps makes the display's exact first two lag moments fit a stationary self-adjoint Euclidean transfer at every lag. The durations can vary on every occurrence.

This result is about the hold and sampling convention. A finite path alone cannot exclude a stochastic generator. The measured records supply the signs and their order. They supply neither a continuously held signal nor a uniform elapsed-time start.

## What F actually knows

Use the 32 free releases in the [source archive](../books.json.gz). F is 663005 or 1727667 on the two Level 202 placements. Take the [source comparison](../DETECTOR.md#how-to-reproduce-the-source) at every group. F reads +1 for agreement of U's payment bit at j with V's at j + lag, and −1 otherwise. The lag is one or two. F can display the result on its next receipt from P, number j + lag + 1. Both payment blocks have ended.

Start at j = r + 4 using the source's early reference r. The [reader](read.py) checks a preceding minus, **38 complete runs** of two identical signs each, one further positive run and the change after it. All readings are available by P receipt 103, before the funding at 104. Each release gives the same alternating runs. This is a retrospective window on the finished books.

## Exact finite-window bound

Give the 78 consecutive gaps between these F readings any positive durations on F's proposed clock. Call the shortest m, the longest M, and the duration of the first N = 38 runs L. Use the last run only to finish comparisons. Choose a start uniformly in the first L units and write K(t) for the mean product of the displayed signs at that start and t later.

For 0 ≤ t ≤ 2m, each run lasts at least t. Exactly the last t units of each of the N runs give a different second sign. The last run of the window can be compared too, with no wrapping. The two marginal means agree because the first and extra runs have the same sign. Thus

$$K(t)=1-2Nt/L,\qquad q=2Nm/L\ge m/M.$$

If M/m < 2 then K(2m) ≤ 1 − 2m/M < 0. Subtracting the squared mean leaves negative covariance as well. This sign test has a limit. Give every interior gap length 2 and the two extra gaps length 1. The mean is zero and K(2m) = 0.

For **any** positive durations the raw moments obey

$$K(m)^2-K(2m)=q^2\ge(m/M)^2>0.$$

A stationary time-even sign represented by a unit vector v and a self-adjoint transfer T for lag m requires $K(2m)=\|Tv\|^2\ge |\langle v,Tv\rangle|^2=K(m)^2$. Hence at least one of the two raw moments must change by at least $(m/M)^2/3$ for such a fit, since squaring on [−1,1] changes an error by at most a factor of two. The lag m depends on the proposed durations.

## What the comparison leaves open

In the length-two example K(m) = ½. A stationary symmetric two-state chain switching with probability ¼ per step gives that same first moment and a second of ¼. Every finite sequence of signs at its observation steps has positive probability under this chain, including F's sequence. Testing a generator would require independent evidence about sampling and uncertainty. The inequality also says nothing about an unobserved signal between contacts if holding the last answer is only a display choice.

Run `python3 -IBS test_hold.py` here. The [test](test_hold.py) checks 624,017 transfers through settlement and compares exact interval overlaps for uniform, stretched and nonrepeating gaps. The gap assignments are illustrative.
