# One passive witness certifies funding at station 3

On the bounded Level 202 opening, observers 0 and 5 held incoming payments while **observer 19 kept paying through its ordinary doors**. Their receipt clocks advanced by **9,545, 1,848 and 11,467**. Those three counts require **at least 14,065 units admitted at station 3**, even with an unknown total grant, arbitrary initial door directions and any number of other funded forwarding stations. This is a conservative lower bound on the externally supplied work. It applies during a cleared exposure with this measured contact roster, two held gates and an absorbing outlet. [Exact readings and bounds](readings.json)

| Preparation | Receipts at 0 and 5 | Receipts at 19, from 34 / 8 / 6 | Required at 3 |
|---|---:|---:|---:|
| 16,384 at 3 | 9,545 / 1,848 | 3,093 + 5,838 + 2,536 = 11,467 | ≥14,065 |
| 15,182 at 7 and 1,848 at 18 | 9,545 / 1,848 | 746 + 561 + 1,324 = 2,631 | ≥0 |
| 16,384 at 7 | 9,530 / 1,788 | 645 + 488 + 1,138 = 2,271 | ≥0 |
| Blank | 0 / 0 | 0 / 0 | ≥0 |

The [earlier experiment](../../../../../../observer_trials/README.md) names 19 as a witness on this same opening. We selected it on that basis before reading its totals. The three named payers' outgoing counts match 19's incoming slots. Each count is a local credit increase during the common funding exposure. Both mixed payment orders give the same result, as do both copies with different subsequent gate reopening orders. A zero bound leaves funding at 3 undecided. [Archive, clocks and preparation](../README.md)

## Why the third clock constrains every mixture

Use the score $S=10C_0-55C_5+C_{19}$. Let $H$ take values 10 and −55 at the held gates and zero at the outlet. At each forwarding site $i$, require

\[
3H(i)=\sum_{j\text{ reached by its three doors}}\big(H(j)+\mathbf1_{j=19}\big).
\]

Only an actual incoming transfer to 19 advances its receipt clock. An external grant at 19 contributes its initial holding at $H(19)$ and earns no receipt. The edge contribution for a transfer from $i$ to $j$ is $H(j)-H(i)+\mathbf1_{j=19}$. Their sum over the entire run telescopes to $S-\sum_i N_i H(i)$, where $N_i$ is the external funding at $i$. This uses the opening with one resident per working station, the clearance of every forwarding site and the absence of direct funding at either gate or the outlet.

The three contributions at one forwarding site sum to zero. Every complete turn cancels. A final tail of one issue equals the first contribution, and a tail of two equals minus the omitted contribution. Thus the absolute remainder is at most the sum, over forwarding sites, of the largest absolute single-door contribution at each. This bound applies once to the combined history for all donors. [Finite cyclic-tail lemma](../../../TwoGateCount.lean)

The [integer certificate](read.py) encloses the unique solution using the measured contact graph and its previously published positive Laplacian barrier. For the rounded array $z/F$ it takes the maximum absolute interior residual $r$ in integer units. The discrete maximum principle bounds the error at site $i$ by $r w_i/(F\beta)$ for the archived barrier $Lw\ge\beta>0$. Boundary errors are zero. Both endpoint errors enter the bound on every door contribution.

We chose the score in this follow-up using the contact calibration. Fix the coefficients at 0 and 19 to 10 and 1. A penalty of 54 at 5 leaves station 7 with a certified positive response. At 55 every eligible site other than 3 has a strictly negative upper bound. As gate 5's harmonic measure is nonnegative, 55 is the smallest integer penalty with this separation. The counts and true grant total are absent from this coefficient test. The exact certificate gives $H(3)<0.320139$ and a total remainder below 774.527. Nonnegative funding then implies $S\le N_3 H(3)+774.527$. The measured score is 5,277. Taking the ceiling with exact rational arithmetic gives the stated 14,065.

This is a **2a** result about inferring paid work and a **2b** comparison of matching tickets and clock increments. The inference permits repeated arrival of work at the same forwarding observer. A force on an identified charged body and its strength at a measured separation require further observer readings.

Run `python3 -IBS read.py` here for the cold check using only the standard library. Run `python3 -IB column.py` with NumPy and SciPy to repeat the passive-column solve. Its [rounded output](column.json.gz) is treated as a proposed certificate. The cold check recomputes its residual and verifies the enclosures using exact integers.

The finite bound for a recorded payment that its recipient can spend again is `passive_meter_bound`. Take its reward to be one on each arrival at 19. [Lean proof](../../../TwoGateCount.lean)
