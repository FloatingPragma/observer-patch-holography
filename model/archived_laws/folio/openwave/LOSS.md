# Does a receiver know the direction of the proposed current?

**Two complete local reports can be identical even when the proposed
current reverses.** The sender's history distinguishes the two. Using
both reports, the observers can also estimate a proposed loss directly
from waits instead of calculating its value from payment counts.

[Supported histories](test_receiver.py) · [Mask reader](mask_loss.py)
· [Three comparisons](mask_loss.json) · [Balance comparison](BALANCES.md)

## 2a · An exact ambiguity at a single receiver

Write $h=1/144$. On a payment from $i$ to $j$ use both **prior**
payment counts. Define

$$
a=1+h k_i,\quad b=1+h k_j,\quad
\mu=(\sqrt{a+h}+\sqrt a)/2,\quad r=\sqrt b/\mu.
$$

The proposed signed comparison is $2(1-r)$. To see where it comes
from, let $U_i=1+h k_i$ and consider the sum
$E=(144/6)\sum_{\{i,j\}}(\sqrt{U_i}-\sqrt{U_j})^2$ over undirected
contacts. Incrementing $k_i$ changes $E$ by the average of $2(1-r)$
over its twelve possible destinations. Uniform routing gives this same
conditional mean for the actual recipient. A single sample can differ.

Now use the [20-home release](RELEASE.md). Address $12H+t$ means home
$H$, tab $t$. Start with the following payments.

~~~text
6 → 17 → 30 → 17 → 30 → 17 → 6
~~~

* In the first history refuse twice at 6.
* In the second make two payments, 6 → 53 → 6.

Finish both with 6 → 30 → 19 → 8 → 21 → 10. For every immediate
approval take four zeros. On a refusal take 144 in the first
column and zero elsewhere. Both refusals occur at rank one, so
144 is a possible ticket. The [test](test_receiver.py) uses these
finite draws in the same service and checks delivery and both
version lines. All these choices have positive support. They are
constructed witnesses, separate from the sampled histories.

On the payment from 6 to 30, the sender's rank is 1 or 2 and the
receiver's rank is 2 in both. This puts $\mu$ on opposite sides
of $\sqrt b$. The receipt in both cases is

~~~text
[sender, version, balance, word, receiver, version, balance]
[     6,       5,       1,   15,       30,       5,       0]
~~~

The total number of attempts agrees. **Every page except those at
homes 0 and 4 agrees**, including the entire local history of home
2, the receiver. The sign is not identifiable from that page. After
delivery, the observers can compare both histories using the sender's
record. This leaves open what other preparations might establish
statistically and whether a separate work detector sees this current.

## 2b · A separate clock measurement on 80 homes

Consider the nonnegative comparison $\ell=2(r-1-\log r)$. It appears
when the gradient sum above is combined with
$K=\sum_i q_i\log U_i$. On payment, $\Delta K=\log(b/a)+(q_i-1)
\log((a+h)/a)$. Hence $\Delta(E+K)+\ell$ has the same conditional
mean as the sender reading
$(q_i-1)\log((a+h)/a)+\log(\mu^2/a)$.
This balance includes a path-dependent term. The test of
[static accounts alone](ACCOUNT.md) allows no such term.

Use the [three complete 80-home histories](BALANCES.md) on
which homes 0 and 79 agree. Each visit ends with four yeses.
For any column count the attempts $W$ through its **first** yes.
All four counts are available, even when the visit takes longer.
Conditional on the paid route, a column has a geometric wait of
mean $U$ at the start of that visit. The four underlying draw
sequences are independent, and the paid destination is drawn
independently of the waits. No alignment of distant clocks enters.

For a function $f$ used below, let $c_n$ be the coefficient of
$z^n$ in $f(1/(1-z))/(1-z)$. Then

$$
\mathbb E[c_{W-1}\mid U]=
\frac1U\sum_{n\ge0}c_n(1-1/U)^n=f(U).
$$

The four functions have convergent expansions for $|z|<1$.
Use one sender column on this visit and a different column on the
receiver's last completed visit before the receipt. The receiver's
clock on that visit has mean $b-h$. When there was no earlier visit,
use $\sqrt b=1$ and $\log\sqrt b=0$ exactly.

| Endpoint | Two coefficient readings from the same wait |
|---|---|
| Sender | $A$ estimates $1/\mu$, $C$ estimates $\log\mu$ |
| Receiver | $Y$ estimates $\sqrt{U+h}$, $Z$ estimates $\log\sqrt{U+h}$ |

Then $2(AY+C-Z-1)$ estimates $\ell$ without using a numerical rank
in the clock reading. A single estimate can be negative. Use
columns one and two, repeat on three and four, then average the
two estimates. The two pairs are independent conditional on the
route. They use the same payments.

## Comparison and uncertainty

Keep all 301,556 payments. For the control, order by sender then
local payment count. Cyclically shift the receiver references forward
one position. This preserves the lists on each side and breaks
the original pairing. The table shows the total and its change
under that shift. Errors are conditional standard deviations, with
the shared data retained in the difference.

| Stream | From counts | From waits | Shift predicted | Shift observed |
|---|---:|---:|---:|---:|
| 20270718 | 175.70 | 140.73 ± 50.35 | +83.29 | +106.45 ± 55.87 |
| 20270719 | 173.68 | 228.83 ± 50.37 | +81.04 | +52.97 ± 55.83 |
| 20270720 | 165.90 | 80.20 ± 47.54 | +76.47 | +137.00 ± 52.77 |

Each shift gives the predicted direction. The last unshifted reading
is 1.80 conditional standard deviations low. These are comparisons
on existing releases. The control uses the same detector and provides
no additional independent trials.

For reproducibility, let $g(i)$ index the receiving visit reused by
sender event $i$. Let $a_i=\mathbb E A_i$ and $y_g=\mathbb E Y_g$
in this variance calculation. Subtract the means and expand each
product. The variance of the sum **before the factor of two** is

$$
\sum_i \mathrm{Var}(C_i+y_{g(i)}A_i)
+\sum_g \mathrm{Var}\left(Y_g\sum_{i:g(i)=g}a_i-n_g Z_g\right)
+\sum_i \mathrm{Var}(A_i)\mathrm{Var}(Y_{g(i)}),
$$

where $n_g$ counts the uses of $g$. The terms are uncorrelated
by independence across columns and visits. In the shifted difference
the log terms cancel. Use the difference of the two assignments
in each remaining term, counting zero when the same receiver visit
is used twice for one sender event. The code sums the geometric
moments through 2,048 terms. The maximum observed wait is 16 and
the highest starting rank is 210. The four mean checks at every
rank agree within $2\times10^{-10}$.

The comparison establishes that a second detector can estimate a
particular **information cost**. Calling that cost dissipated energy
would require independently measured work or a compensating sink.
The receipt ambiguity and the mean identity do not supply that
physical calibration.
