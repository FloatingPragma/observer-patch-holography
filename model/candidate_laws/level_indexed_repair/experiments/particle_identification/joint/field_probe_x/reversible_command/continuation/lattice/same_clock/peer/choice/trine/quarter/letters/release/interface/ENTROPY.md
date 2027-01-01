# Two entropy readings agree to first order and then move in opposite directions

**2a and 2b · One reader, two receipts.** Reader 31 on Level 4 or 33360897 on either bounded Level 202 placement can make the [B comparison](TWO.md) alone. The first receipt carries the outlet's sign. The second carries the registered writer's credit. A change in how often the signs agree preserves both marginal frequencies. The entropy of their joint record initially responds at the same rate as the entropy of the private preparation instructions. The two responses then separate.

## Keep the readings and change the preparation

Use the [direct N series and eight permissions](TWO.md) with the B writer fixed. Start with two L+ panels and one Z+ panel, 96 tickets. For each of the eight original sign triples, move weight $t-1$ from split number 7 to 5. Negative moves reverse the direction. This comparison, suggested in the community proof review, reweights the same archived instructions. Each trial uses one copy. It assumes that the source weights can be varied independently of the chosen reader. The original census is $t=1$, and all weights are nonnegative for $0\le t\le5$.

There are three different questions about information here.

* **The earlier fixed E and R.** On [all four choices](README.md) the two endpoints give identical quadruple distributions. By linearity and the first-door proof, every permitted exterior history has the same distribution throughout this variation. Any entropy of these observed histories is constant.
* **The B reader.** Register the other B writer before starting. Use mask 5 or 7 at receipt one for the first sign and credit 0 or 1 at receipt two for the second. The [check](entropy.py) also compares the entire payment word and reported credits. These have exactly four possibilities, one per sign pair. The analogous C reader, 73 or 32676907, gives an unchanged distribution.
* **A controller retaining the instructions.** This observer distinguishes the original sign triple and split number. Count each distinct instruction once with its aggregate weight. The choice of a particular copy of a repeated instruction is excluded.

For the B reader the counts in units of 1/96 are

| First sign | Second plus | Second minus |
|---|---:|---:|
| Plus | $36-4t$ | $12+4t$ |
| Minus | $12+4t$ | $36-4t$ |

Both signs are fair for every $t$. The agreement fraction is $p=(9-t)/12$. Thus the entropy in bits is $H_B=1+h_2(p)$, where $h_2$ is binary entropy. The controller has four instructions of weight $t$, four of weight $t+3$ and eight of weight $5-t$ among the changing entries. This gives the two slopes

$$
H_B'=\frac1{12}\log_2\frac{9-t}{3+t},\qquad
H_{\rm instructions}'=\frac1{24}\log_2\frac{(5-t)^2}{t(t+3)}.
$$

At the original census **both slopes equal 1/12 bit per unit of $t$**. The second derivatives in units of $1/(96\ln 2)$ are $-3$ and $-7$ respectively. Strict concavity places the maxima along this line at $3$ and $25/13$. The reader predicts 23/39 agreement at the controller's maximum, compared with 26/39 in the original census.

## A finite comparison without derivatives

Move from $t=2$ to $t=3$. B's agreement count goes from **56 to 48 out of 96**, increasing the joint entropy. The controller's entropy decreases because both settings lie above its maximum. The earlier fixed-registration observers can detect no change at all. These conclusions use the same preparation change in each series.

This comparison shows why agreement of a single entropy slope cannot select the source of a gravitational response. It establishes neither fixed proper volume nor a link to stress or focusing. A gravity test would have to predict an independent optical or motion reading under the specified change, holding other sources fixed. Merely changing which records are pooled after a trial cannot change any earlier reading.

Run `python3 -IBS entropy.py` here after the [two-reader check](check_two.py). The [direct](../../../books.json.gz), [follow-up](two.json.gz) and [four-setting](README.md) records are reused. No extra simulation or clock scale enters.
