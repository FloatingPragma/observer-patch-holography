# Counting ticks from a local loop report

**2a · Observer measurements.** At each active write home 0 gets
two numbers from the same corner. Can it count at most one positive
tick per write using just these numbers? Yes. For repeated preparations
of fixed return magnitude the rule below has that magnitude as its
limiting rate. The rule supplies the conversion from intensity to
ticks. It needs no phase reference.

The eight local histories are too short for the bounds below to
distinguish the candidate rates. A pooled detector check separates
several response curves. Pooling has no interpretation as one
observer's elapsed time.
Unison Loom is a candidate. The final law remains open.

[Counter](tick.py) · [Tick locations, receipts and bounds](tick.json)
· [Checks](test_tick.py) · [Detector analysis](LAPSE.md)

## One clock for each settlement

Take home 0's least numbered incident hexagonal corner. Use its
two-block loop report \(b\) from the [active packet](../../archived_laws/unison/observer.py).
For each new report compute
\[
 Q_k=(|b_k|^2-6)/4,\qquad S_k=S_{k-1}+Q_k,\qquad
 C_k=C_{k-1}+\mathbf1\{k S_k\ge(C_{k-1}+1)^2\}.
\]
Start at \(S_0=C_0=0\). Count active writes from one. Keep negative Q.
The offset removes the known detector noise. Every decision depends
only on this corner's prefix. A later low reading can postpone another
tick. It cannot erase an earlier one. These are counters computed
from the archived reports. They have no feedback into repair.

| Settlement | Corner | All active writes | Local ticks | Ticks in forecast window | Window writes |
|---|---:|---:|---:|---:|---:|
| L1-6092 | 13 | 25 | 21 | 20 | 24 |
| L1-7092 | 13 | 6 | 3 | 3 | 6 |
| L1-8092 | 13 | 18 | 17 | 17 | 18 |
| L1-9092 | 13 | 9 | 5 | 5 | 9 |
| L2-6093 | 43 | 165 | 127 | 16 | 24 |
| L2-7093 | 43 | 87 | 48 | 12 | 24 |
| L2-8093 | 43 | 66 | 50 | 14 | 24 |
| L2-9093 | 43 | 44 | 25 | 10 | 24 |

The two [receivers](manifest.json), 0 and 79 or 319, agree on the
active records. They can repeat the calculation after settlement.
For each individual corner, all four response curves below give
the full interval from zero to the window length at 95% coverage.
Keep the complete clock even where the [numerical forecast](ACTION.md)
ends after 24 writes.

## Which limiting rate follows?

Let the noiseless magnitude be \(2|w|\), with \(0\le|w|\le1\).
For independent repeats of fixed magnitude, the [quadrature noise
model](lapse.py) gives \(E Q_k=w^2\). The phase may change.
By the strong law, \(T_k=\sqrt{k\max(0,S_k)}\) satisfies
\(T_k/k\to |w|\). Each tick leaves the count at most \(T_k\),
so \(C_n\le\max_{k\le n}T_k\). At the last missed tick j,
\(C_j>T_j-1\), and \(C_n=C_j+n-j\). If all ticks occurred, use
\(j=0,T_0=0\). For any \(\epsilon>0\) the eventual lower bound
\(T_j\ge j(|w|-\epsilon)\) extends to all j by subtracting a finite
constant. Since \(|w|\le1\), the two bounds give
\(C_n/n\to |w|\) almost surely.

When \(|w|=\sqrt{1-r^2}\) and the centre has unit magnitude, this
is the relative rate in the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
The paper's paired binary answers and fair tallies specify another
instrument. This counter uses a chosen squared threshold. Identifying
either one with a proper clock requires a separate physical comparison.

**Changing preparation.** The same proof works if the empirical mean
of the squared heights converges and the independent errors have
bounded variance. The limiting rate is then the square root of that
mean. Finite counts can depend strongly on order. Feeding in fifty
zeros then fifty ones gives 50 ticks. Reversing the list gives 70,
despite the same final mean. There is no exact root-mean-square rule
for arbitrary paths.

## A check with the complete sequence of predicted means

Keep each hexagon once per active write, up to write 24 of each
settlement. The [forecast](lapse.py) uses the contrasts and load
transactions. It supplies a conditional squared height \(m_k=w_k^2\)
to compare with the separate Q readings. The alternatives assign
unit magnitude, squared magnitude or zero. Each keeps the same noise
and recorded design. Conditional on this design, detector errors are
independent across corners and writes. Neither the sign of a hand nor
the loop errors choose when the history stops.

For the pooled checks only, order the settlements by [booking](law.py),
then by write, then by increasing corner. Start a separate statistical
counter at zero for each panel. The bounds below use the full ordered
paths. They include the weak L1 panel and the sensitivity check that
drops the longest settlement, L2-6093.

| Panel | Reports | Count | Reference, m = w² | Unit, m = 1 | Squared, m = w⁴ | Zero |
|---|---:|---:|---:|---:|---:|---:|
| L1 | 1,710 | 1,210 | 1,041–1,359 | 1,448–1,710 | 809–1,170 | 0–545 |
| L2 | 14,400 | 9,813 | 9,545–10,456 | 13,648–14,400 | 7,662–8,701 | 0–2,668 |
| L2 without longest | 10,800 | 7,276 | 7,046–7,840 | 10,148–10,800 | 5,616–6,524 | 0–2,152 |

Each interval has at least 95% conditional coverage for one fixed
response and panel. These retrospective comparisons share reports.
The JSON also gives the count from feeding the means themselves to
the counter. The nonlinear threshold makes that quantity different
in general from the expectation of a noisy count.

## Proof of the finite bounds

For either quadrature the independent normal error has variance
three. Integrating both squares gives, for \(|d|<2/3\),
\[
 \log E\exp[d(Q-m)]
 =-\log(1-1.5d)-1.5d+\frac{1.5m d^2}{1-1.5d}
 \le \frac{d^2(2.25+3m)}{2(1-1.5|d|)}.
\]
The bound follows by the power series for the logarithm. Put
\(A_k=\sum_{i\le k}m_i\), \(V_k=2.25k+3A_k\).
Exponentiating \(d(S_k-A_k)-d^2V_k/[2(1-1.5|d|)]\)
gives a nonnegative supermartingale starting at one. For
\(x=\log(2/\alpha)\), set
\[
 h=\sqrt{2V_n x}+1.5x,\qquad
 |d|=\frac{\sqrt{2x/V_n}}{1+1.5\sqrt{2x/V_n}}.
\]
If the centred sums cross h in the direction of d by n, the
supermartingale reaches at least \(e^x\). Its maximal inequality
on both signs gives \(\Pr(\max_{k\le n}|S_k-A_k|>h)\le\alpha\).

Run the counter on the two partial-sum paths \(A_k-h,A_k+h\).
A higher path cannot fall behind a lower one. When the counts tie,
the higher path sees the same threshold. With a lead of one or more
it can lose at most one per write. Thus the two paths bound every
prefix count on the same event. Use the final endpoints in the table.

~~~sh
python -B -m model.candidate_laws.unison_loom.tick
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_tick.py
~~~
