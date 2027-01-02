# Four intervals can imitate a coupled wave

**2a · OW-03 and OW-30.** After release, observer 32 and its neighbours compare signed payments. A fixed linear instrument using up to three consecutive intervals cannot give a nonzero signal that follows one reversible second-order wave equation across the preparations below. **Four intervals suffice.** The resulting equation predicts further readings on a second opening, even though its apparent coupling comes entirely from how the same loop counts are grouped.

## A forecast at observer 32

Use the [17 loop currents](../README.md) on complete Level 0. Each issue of 32 closes an interval. Include all earlier payments that can be traced back from it along local books and matched issues and receipts. For each loop count the newly included issues along it minus those against it. Call the vector $v_t$. The observers compare their books afterwards. Time here counts issues of 32.

Read two vectors together,

$$a_t=v_t+v_{t-1}+v_{t-2}+v_{t-3},\qquad b_t=v_{t-1}+v_{t-2}.$$

From two successive pairs predict the next pair by swapping and subtracting,

$$a_{t+1}=b_t-a_{t-1},\qquad b_{t+1}=a_t-b_{t-1}.$$

For example on opening 519 with A at 33, start after posting 180. The first loop follows 0, 3, 6, 9, 4, 1, 2, 13, 14, 11, 0. The first five readings are $2,-1,-1,2,0$, giving pairs $(2,-2),(0,1)$. The forecast $(-1,2)$ is correct. Start instead after the second issue of 32. The first five readings are $-2,2,-2,0,0$. The forecast $(0,0)$ fails against $(1,0)$.

* **Calibration.** At 1744 use all 230 [frequency records](../../../rhythm/frequency/README.md) with 240 at each reserve. Load 1 first and 0 on the intake reaching its second receipt. Start after posting 120 at 32. All 230 give the next 19 pairs exactly from the first five intervals, without refreshing the forecast.
* **Transfer.** Keep the same rule for [setting two](../../clock/README.md) on the 150 timing records of 1744 and 14 records of 519. Use the same offsets as the [earlier loop test](../README.md). Every continuation passes. Moving the window to just after 32's second issue breaks the forecast on **all 164**. Both priorities are included. This is a retrospective test on existing archives. The repeating words were known.

## What the payments force

All six consecutive vectors in each repeating stretch sum to zero. Thus the first five predict the sixth by negating their sum, then the seventh and so on. This predicts the raw vectors as well as the pairs above. Only the first of the two coupled equations tests the sum. The second follows from the definitions.

**Five intervals are necessary for a common homogeneous linear forecast of the raw vector.** Take the first six overlapping windows of five intervals in each calibration release. Each window gives a row of 85 integers. The checker finds rank **85** modulo seven, hence over the reals. This holds separately for each priority, separately for the 39 preparations saving one bid and the 26 saving none per priority, both before and after subtracting the aligned blank. Savings refer to the [separate probe job](../../../rhythm/frequency/read.py) at 13 and 16. The remaining 12 preparations per priority save two and 38 cannot buy the job with two bids. They are included in the forecasts. A linear rule predicting the fifth vector from the preceding four would contradict full rank.

**Four intervals are necessary for a wave reading.** Allow any number of outputs, arbitrary spatial mixing and any fixed real matrix $K$. Write $z$ for one issue of delay. For a causal linear readout $x=P(z)v$ using up to four intervals, require

$$x_{t+1}+x_{t-1}=Kx_t.$$

Then $(I-Kz+Iz^2)P(z)$ annihilates six successive inputs. On the measured windows the only linear constraint on six vectors is their vanishing sum, since the first five span all 85 dimensions. Thus each of the six coefficient matrices must be the same matrix $R$, counting omitted powers as zero. With at most three intervals the last coefficient vanishes, forcing $R=0$ and then $P=0$. With four, comparison from both ends and then the middle gives

$$P(z)=R+(I+K)R(z+z^2)+Rz^3,\qquad K^2R=R.$$

Conversely these conditions suffice. Stacking the identity above zero for $R$ and swapping the blocks for $K$ gives the detector above. Its sum and difference channels evolve separately with coefficients $+1,-1$, one and two turns per six issues. Both channels are active in every tested continuation. The zero-saving trials alone have full rank. Any such linear detector silent on all those trial windows would also be silent on every other repeating preparation.

**A smaller obstruction.** Even the seven original patterns at 1744 rule out an instantaneous readout $Pv_t$. Span the real cosine and sine coefficient vectors across these patterns at each of the three nonconstant frequencies. Their ranks are 14, 14 and 7, or 12, 12 and 6 after subtracting blank. Every pair spans all 17 dimensions. The three images under $P$ would have to lie in distinct eigenspaces of $K$ with eigenvalues $1,-1,-2$. Each image is contained in the sum of the other two and must vanish.

The two apparent sites of the swap equation are two histories of the same current. No distance between them was measured. A spatial wave interpretation would need independent ranging and a response to a changed launch at a different station. This test leaves nonlinear instruments, other clocks, unobserved components and other preparations open. It supplies neither a particle frequency in physical units nor a massive dispersion measurement.

Run `python3 -IBS read.py` here. The [checker](read.py) reuses the earlier book matching, loop basis and bid search. It checks the finite records, ranks and forecasts without a new simulation.
