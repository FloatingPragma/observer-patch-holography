# Can short trips replace a long one?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
Receiver 5521 can tell whether it gets two returns before
it issues again. Six such balances calibrate a scale on which
a four-payment detour replaces two shorter ones. That scale
predicts all 30 other readings. Its relation to elapsed time
and the final law remain open.

[Plan](BALANCE_PLAN.md) · [Books](balance.json.gz) · [Acquisition](acquire_fork.py)
· [Replay](balance.py) · [Test at two receivers](NESTED.md)

## Reading the balance

Use the [extra payment](FORK.md) on launch 5298, seed 1477,
placement zero, stock one. Vary four initial hands. Check on
serial copies that the approach to 5521 stays fixed. The only
route changes are the following detours. Each ends where it began.

| Menu | Where | First addition | Second addition |
|---|---:|---|---|
| i on P | 5247 | via 5240 | via 5244 before 5240 |
| j on P | 5200 | via 5577 | |
| k on P | 5152 | via 1857, 1952, 1857 | |
| l on Q | 5307 | via 5310 | via 5300 before 5310 |

In each comparison the first three postings are a receipt
from 5616 and issues through doors zero and one. Read the next
two postings. A receipt from 5160 and an issue mean P arrived
first. A receipt from 5526 and an issue mean Q arrived first.
Two receipts mean balance. Both then precede the next issue
and the order follows intake priority.

## Calibration from six balances

Test an additive score for P minus Q. Assume the additions
at i have scores $x,x'$, those at j and k have $y,z$, and
the two at l have $v,w$. Write $c$ for the starting excess
of Q over P. A balance sets the score to zero.

| Setting ijkl | Equation |
|---|---|
| 1000 | $x=c$ |
| 0100 | $y=c$ |
| 2001 | $x+x'=c+v$ |
| 1101 | $x+y=c+v$ |
| 0011 | $z=c+v$ |
| 2102 | $x+x'+y=c+v+w$ |

Take the 5200 addition to have positive score and set $y=1$.
Then all unknowns equal one except $z=2$. This gives the
sign of $i+j+2k-1-l$ without using path lengths. The six
balances alone leave the overall orientation free.

**Other readings.** P arrived first on ten, Q on 18. The two
remaining settings 0112 and 1012 balanced. No prediction failed.
Reversing priority reversed the payer order at all eight balances
and changed none of the 28 other answers. Both traversal orders
agreed. This tests the planned combinations of known detours,
including the original opening at 2002.

## Sensitivity

Allow each calibration equation a residual of magnitude at most
$\epsilon$ in the chosen unit. Subtract the right side from the
left and call those residuals $a,b,c_3,d,e,f$ in table order.
Substitution gives

$$
\begin{aligned}
x &= 1+a-b, & x' &= 1+c_3-d, & z &= 2+a-b-d+e, \\
c &= 1-b, & v &= 1+a-d, & w &= 1+c_3-f .
\end{aligned}
$$

For a nominal nonzero difference n, the sum of absolute error
coefficients is at most $6|n|-1$ on this menu. The replay checks
each coefficient by changing one residual at a time. Thus
$\epsilon<1/6$ keeps every nonzero prediction outside a balance
band of half-width $\epsilon$ on the correct side. At 1112 the
difference is $1+a-b-c_3+e+f$. Choosing all five contributions
negative attains the band edge at $1/6$.

The two further balances have weaker guarantees. The residuals
are $-c_3+e+f$ and $a-b-c_3+e+f$. The calibration permits
deviations of $3\epsilon$ and $5\epsilon$ respectively. Their
observed balances are extra checks. These bounds describe
the score model. The law has supplied no conversion from an
intake to physical seconds.

Run `python -IBS balance.py`. Repeat with `python -IB acquire_fork.py balance`.
The decompressed SHA-256 is
`f44a435d95ee14926d9474f40d6eae58597b36048054ad313df542981e7c95bd`.
