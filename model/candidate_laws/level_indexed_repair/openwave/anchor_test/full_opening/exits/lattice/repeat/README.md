# All 64 frequency assignments fit the same loop records

**2a · OW-03 and OW-30.** On the [seven repeating patterns](../clock/README.md) at 1744 the work reading can be made to predict an exact oscillation, one turn per six issues of observer 32 for one grant saved, two turns for two. There is precisely one such linear loop detector up to scale if the same weights cover the last two issue intervals. Yet **every choice of slow or fast on each of the six nonblank patterns** also has its own unique fit. None of the 64 fits transfers to the other preparations tested. A good fit here can be entirely a property of how the instrument was chosen.

[Transfer plan](PLAN.md) · [Integer checker](read.py) · [Signed records](../../rhythm/README.md) · [Work prices](../../rhythm/doors/README.md)

## What 32 can compare

Use the same complete Level 0 releases as the [two-loop comparison](../clock/README.md). Clear A at 34, B at 37, neither, either order of both or two copies of one. Include the delayed admissions in that panel. Load worker 1 first and 0 on its second new receipt. Count on **every outgoing payment of 32**. The index counts issues at 32 without assuming equal elapsed intervals.

Match issues to receipts on each contact by ordinal. Take the recorded past through each issue of 32, using local order and these matches. Count the issues added since the preceding cut along a closed path minus those against it. These comparisons require sharing the books. A spanning tree leaves 17 independent loops. Each unused edge closes one loop. Subtracting its multiple from any circulation removes that edge, and a tree supports no remaining circulation.

Let $v_t$ contain those 17 interval counts. Read $x_t=w\cdot(v_t+v_{t-1})$. Use the first 24 issues after the same offset as in the earlier test, including the previous two cuts for history. The 150 records under setting two reduce to seven distinct six-issue patterns. Two grants at B give two different patterns depending on the admission dates. Use only the first six interval vectors of each pattern to solve for the weights. The checker verifies all four repetitions and the actual preceding interval needed for the first sum.

## Which frequencies can be read?

Silence means $x_t=0$. A pure slow or fast signal here means a nonzero real solution of

$$x_{t+2}=\sigma x_{t+1}-x_t,\qquad \sigma=+1\text{ (slow) or }-1\text{ (fast)}.$$

This is a measurement in issue counts. For the work assignment the unaveraged detector $w\cdot v_t$ gives rank 17 in the homogeneous constraints, so only silence fits. In fact among all real filters $w\cdot(a v_t+b v_{t-1})$ **equal weights in time are necessary**. Each six-issue vector record sums to zero. On its nonconstant Fourier components a nonzero real two-tap filter can annul only the alternating component, and only for $a=b$. Otherwise it is invertible on this space and any filtered fit would give an unfiltered one.

With equal weights the constraints have rank 16. The alternating harmonic disappears and the sum over one turn vanishes. This leaves four real Fourier coefficients. Silence on blank sets all four to zero and each of six tone requests eliminates two. At most sixteen constraints on seventeen loop weights automatically leave a nonzero weight vector. The exact rank and the nonzero responses still require checking. The [checker](read.py) eliminates exactly, prints the integer weights and checks the signal on every preparation. For instance the first three readings on A are 306673, −211526, −518199, and on AB they are 965262, 224866, −1190128. Changing the requested frequencies on any subset of the six nonblank patterns still gives rank 16 and still leaves each required signal nonzero. Those are 64 different instruments. The frequency assignment was used to construct each instrument.

## The correlation prediction and its failure at higher order

Average over the six consecutive phases with equal weight. Each translated window has the same distribution as long as it fits in the repeating stretch. From the first two autocorrelations the recurrence predicts every lag through 18 on the measured continuation. The normalized first lag is $\sigma/2$, the second $-1/2$. This is a positive Fourier pair on the issue clock. A positive mixture of Euclidean decays, or stationary reversible diffusion sampled at equal intervals, cannot give the negative second lag. A classical periodic signal suffices. The later correlations check the same periodic releases, so they test continuation, not transfer to a new preparation.

For each nonblank fit let $q=6$ or $3$ be its period. Test time reversal by comparing

$$\sum_{t=7}^{12} x_t^{d-1}(x_{t+1}-x_{t-1}).$$

Below degree $q$, every scalar product moment agrees under reversal. Expand the cosine into its two exponentials. Phase averaging retains only terms whose total signed frequency is a multiple of $q$ in units of the basic frequency. Below degree $q$ only zero remains and reversing the dates conjugates the sum without changing it. **At degree $q$ the displayed difference is nonzero on all 384 instrument and nonblank pattern combinations.** It is also nonzero at degree six, so reversing the sign of the current along with time does not restore the symmetry. The overlapping windows have specified phase weights and share the same underlying payments.

## Reuse without adjusting the detector

The transfer tests reuse earlier archives. The plan followed the fit on 1744. On 519 with A at 33 and B at 34, both priorities and all seven preparations give neither pure frequency nor silence. In the [frequency archive](../../rhythm/frequency/README.md), take the next 24 issues after posting 120 with loads of 240 each. The fitted work instrument still matches all 14 original checks across both receipt priorities. **All 216 other releases** give neither frequency nor silence with **any** of the 64 instruments. Of these, 50 save nothing, 70 save one bid, 20 save two and 76 cost more than the blank.

Run `python3 -IBS read.py` here. The result concerns exact pure signals at these two frequencies, this causal cut, fixed loop weights and the stated preparations. A physical time calibration, a detector selected independently of the target frequencies and a particle energy remain open.
