# Does the freely carried orbital retain a common phase on the negative-tick clock?

**The counter works, and its readings retain the motion between negative ticks. The counted tick number does not sustain an autonomous orbital phase in this release.** Two observers find the mark at least two seams from its launch port on **858,036 / 9,437,184** trials at the first negative tick. The exact probability is **1/11**. After one ordinary encounter the same event occurred zero times in 9,437,184 trials. At exactly eight negative ticks the recorded route still predicted which orbital comparisons were more likely to be negative against a fixed parked reference. OW-03 stays locally Partial and on full-credit HOLD. [Free-flight design](../../row_03/free_carried_clock/DESIGN.md) · [Original observer counts](../../row_03/free_carried_clock/counts.json.gz) · [Independent verifier](free_clock_check.py)

## Stopping at the recorded negative sign

For both signs the marked stock has equal probability to stay put or reach a uniformly selected adjacent port. Let \(P=(I+A/5)/2\) be its spatial transfer, with \(A\) the icosahedron’s ordinary adjacency matrix. The unknown number of positive encounters before the negative has geometric weights. Summing those actual moves gives \(P(2I-P)^{-1}\) for the position at the first tick. I reduced this transfer to four graph-distance classes and inverted the resulting four-dimensional rational matrix exactly. It puts mass 1/11 outside the launch port and its first ring. A protocol that discards positive encounters or holds the stock still during them assigns zero to this event. The comparison includes all terminal optical deadlines and counts the original starts. [Stopping rule and reconstructed records](free_clock_check.py)

## A separate quantitative bound on every fixed orbital dial

Write \(G\) for the orbital-and-address channel conditional on a negative encounter and \(P\) for the conditional positive channel, which preserves the orbital while allowing motion. The true negative-tick channel is \(G(2I-P)^{-1}\). In the direct sum of the twelve address blocks, take the Hilbert–Schmidt norm. For the five neighbors of port \(p\), let \(D_{pq}\) be the difference between conjugation by the two actual negative turns with ordered labels \((p,q)\) and \((q,p)\). The two orders are equally exposed. Pair them before applying Jensen’s inequality independently at each available destination. This gives

\[
\|G f\|^2\le\|f\|^2-
\sum_p\left\langle f_p,\left(\tfrac1{20}\sum_{q\sim p}D_{pq}^{*}D_{pq}\right)f_p\right\rangle .
\]

I reconstructed the native rotation from its geometric generators and bounded all twelve local Gram matrices. The checker uses fixed-point intervals with outward rounding, exact rational enclosures for π from Machin’s formula and an explicit next-term bound on the matrix-exponential series. It evaluates Gershgorin lower bounds in each port’s radial frame. The minimum defects exceed 0.0377691 on the five real traceless-symmetric components and 0.0187502 on the three imaginary antisymmetric components. Since \(\|(2I-P)^{-1}\|_2=1\), the following conservative upper bounds apply without numerical diagonalization.

| Fixed-dial component | Per actual negative tick | Per ordinary encounter |
| --- | ---: | ---: |
| Real traceless symmetric | 0.98094 | 0.99047 |
| Imaginary antisymmetric | 0.99059 | 0.99530 |

After \(k\) ticks each traceless component is bounded by its initial norm times the corresponding bound raised to \(k\). The trace at each address evolves by the connected lazy walk, whose sole unit-modulus mode is constant. Thus every fixed single-stock linear orbital-and-address reading in this instrument has a stationary long-time limit. No nonconstant phase can survive on those observables. The original donor is real and already lies in the first row of the table. The second row tests whether switching to a fixed circular or other complex orbital observable could remove the result. The carrier, fair orientation and autonomous offer law delimit this statement. [Producer’s separate peripheral-spectrum proof](../../row_03/free_carried_clock/PROOF.md) · [Independent interval arithmetic](free_clock_check.py)

## Same count, physically different recorded histories

For each donor and laboratory I reconstructed the marked ray from its sphere bytes and composed the negative native rotations on each explicitly logged eight-tick path. Every intervening positive move updated the current physical port before the next turn was formed. For each donor and station I divided the 32 uncorrected paths into equal halves by their predicted disagreement probability with the parked stock, without using terminal outcomes. This retrospective challenge fixes both donor and tick number. The lowest within-donor, within-laboratory spread between predicted path probabilities was 0.43845. The higher-probability paths returned **215/576** negative readings and the lower **65/576**. The observed difference is **0.26042 ± 0.09591** at 99% conditional counting coverage. On the independent paths where the observers explicitly undid the recorded route, the terminal sign was positive on all 1,152 paths. A transported reference recovers genuine history-specific orientation. Computing a reference phase from that route requires the recorded turns in addition to the count. [Path and terminal counts](../../row_03/free_carried_clock/counts.json.gz) · [Actual source bytes](../../row_04/sphere_coincidence/formation.json.gz)

The charged stock remains identifiable and the observer clock is operational. The measured counter is stochastic. Its negative records and the path-following controls do not yet supply a common self-starting phase at an independently measured rest energy. Longer-range collective degrees of freedom or a different physically justified stopping clock would require their own measurable premise. [OW-03 clauses](../../row_03/submission/CLAUSES.md)

Run `python3 -I -B free_clock_check.py` from this directory or pass the candidate’s OpenWave directory. It binds the original clock and formation ledgers by SHA-256 and imports no acquisition code. I separately reran the original acquisition, its bounded reader and its four regression tests.
