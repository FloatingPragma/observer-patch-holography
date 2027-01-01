# Three neighbours recover both decays from two circulations

**2a and 2b · Level-indexed repair v0.1, two bounded Level 202 placements.** Every 14 new receipts, N (33358336) has a pair of ternary readings. Its neighbours W (32670721), P (33363969) and Z (33358343) can independently find the corresponding intervals in their three payment books. Two signed sums of payments recover all nine answers. The sum of their squares retains both rates of decay and a measurable dependence on the preceding reading.

On each placement N predicted **2,305 of 2,305** later signed pairs correctly. The neighbours used neither N’s book nor the longer command list. This is a new comparison on the [earlier calibration tour](../records.json.gz) and [longer tour](../later.json.gz). The comparison between books is retrospective. No communication time is inferred.

## Which loops the observers can measure

Use the [optical apparatus](../../README.md) with a centre N, three leaves and two passive buyers per leaf. For this comparison pool the six outlets as one boundary. For each leaf $i$ count from the start of the measurement, including the commissioning payment sequence, and form

$$
J_i=2\,\#(N\to i)-2\,\#(i\to N)+\#(i\to\text{either buyer}).
$$

The leaf sees every term locally. Define $X=J_W-J_P$, $Y=J_P-J_Z$ and $Q=X^2+Y^2$. Each difference measures twice a circulation through the centre and the pooled boundary, traversing one branch outwards and the other backwards. Each of the two parallel boundary contacts gets half weight. With this choice one full turn at a leaf contributes zero and a full turn at N adds the same amount to every $J_i$. The pooling is a convention for comparing currents. There is no payment returning through the buyers. The [earlier closed walks](../../collective_test/continuation/README.md) through a different preparation use actual internal contacts throughout.

After commissioning, match one interval to each 28 further buyer receipts. For example the commissioning sequence W to N, N to W, W to its first buyer gives $(X,Y)=(1,0)$. The neighbours can subsequently find the ends of these intervals without seeing the buyer order.

1. Use the short tour to register, for each preceding pair, the 16 possible triples of leaf words until the next cut. For every two choices, at least one leaf has words that disagree before either word ends. The [reader](check.py) checks all such pairs.
2. Match the next unused entries in all three books to the unique compatible triple and add its current differences. Start the next comparison at the end of each matched word. The commissioning word and the instrument table are supplied.
3. **Control.** Whichever one of the three leaves is omitted, the short tour contains two commands from the same preceding pair with identical complete words at both remaining leaves but different next $Q$. This obstruction concerns those two words over one interval.

After the longer comparison the matched cuts agree with every reconstructed terminal cut in both 180,657-payment ledgers. N separately uses the [seven-receipt decoder](../replay.py) within each 14-receipt interval. Neither procedure assigns the same duration to every interval.

## From N’s two readings to the neighbours’ records

Write $n,w,p,z$ for the four [calibrated door offsets](../../../SECTORS.md) at the cut. N pays W, P, Z in order. The leaves pay N, then their two buyers. Exactly one leaf has offset 2 and the others have offset 0. Removing complete turns gives

$$
X=2[n=1]+(p-w)/2,\qquad Y=2[n=2]+(z-p)/2.
$$

The leaves use only their payments to score the prediction. N infers the offsets from its readings $A,B$. Here are the signed predictions, each occurring at a different address in the table.

| $A$ | $B=0$ | $B=1$ | $B=2$ |
|---|---|---|---|
| 0 | (0,3) | (1,1) | (−1,2) |
| 1 | (3,−1) | (1,0) | (2,1) |
| 2 | (0,1) | (1,−1) | (−1,0) |

## Predictions for the squares

At uniform weight on the nine pairs, $Q$ has mean 4 and variance $98/9$. The short tour gives transition counts $1+2[A=A']+[(A,B)=(A',B')]$ out of 16. Under independent uniform choices, the [transfer argument](../../MODES.md) gives stationarity and reversal symmetry, and positive reflection forms through and between readings. Relabeling the nine pairs preserves these results. Restricting a test to functions of the squares also preserves positivity.

Averaging $Q$ at fixed $A$ gives $16/3,16/3,4/3$, with variance $32/9$. This fraction of the variance decays with factor $7/16$ and the remainder with $1/16$. The normalized centred correlation is therefore

$$
C(k)=\frac{16}{49}(7/16)^k+\frac{33}{49}(1/16)^k .
$$

The longer tour contains every two-command choice from each start once. Its 2,304 windows on each placement give **$C(1)=145/784$ and $C(2)=817/12544$**, as predicted. The second exceeds the single exponential prediction $C(1)^2$. A single undamped sinusoid at equal steps predicts $2C(1)^2-1<0$. The classical two-rate diffusion reproduces both. The long tour tests two lags. The all-lag statement assumes continued independent choices.

**A further check on conditioning.** At $Q=5$ the signed pair can be $(-1,2)$ or $(2,1)$. Starting from $Q=9$ the transition weights into those possibilities are 3 and 1. Starting from $Q=10$ they are 1 and 3. The weights leading on to 10 are 1 and 3 respectively. Thus among windows with the last two squares 9,5 the next square should be 10 on **6/64**, against **10/64** after 10,5. Both counts hold exactly. Treating the current square alone as a complete Markov description fails even though all triple frequencies agree under reversal.

Run `python3 -IBS check.py` here. The replay uses exact arithmetic and checks both archived tours. The chosen drive, boundary grouping and funded correction remain inputs. These payments supply no independent energy, wave speed or conversion to proper time.
