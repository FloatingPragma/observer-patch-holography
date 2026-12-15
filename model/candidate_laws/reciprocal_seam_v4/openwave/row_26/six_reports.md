# Six possible messages suffice at cut 12

**Observers can discard the distinction among A, B, E and F without losing any information about the source. They must preserve the other five names.** This is minimal among fixed reports of the terminal position preserving the local source information at the calibrated centre. No source label has to be sent with the arrival.

[Calculation](six_reports.py) · [Six and nine outcomes](six_reports.json) · [Tests](test_six_reports.py) · [Two-bin identity](SourceReveal.lean) · [Three-dimensional response](source_metric.md)

## 2a · What the receiver can reconstruct

Compare the two [terminal distributions](source_metric.json) at s=1/4 and 5/12 on each of the four preparations. Let \(P_i\) be the midpoint, \(Q_i\) six times the difference, \(u_i=Q_i/P_i\), and \(J=\sum_i P_i u_i^2\). J measures how accurately the positions discriminate nearby s in Fisher units. For a fixed, possibly randomized report Y of the position I, its score is the conditional mean of \(u_I\). The loss is therefore

\[
 J_I-J_Y=\mathbb E[\operatorname{Var}(u_I\mid Y)] .
\]

Equality requires identical scores among all positions contributing to any one report. At cut 12, [contact order](first_rank.md) makes A,B,E,F blind throughout the launch neighbourhood. C,D,G,H,I have distinct nonzero scores even at the centre. For example, for the upper tag at zero GH flux they are −.472833, 1.189186, .009187, −.032613 and −.280657. Any lossless report thus has at least six possible values. The report ABEF, C, D, G, H, I meets this bound.

This equality at one launch has a stronger consequence here. A fixed channel has to keep each sensitive position separate everywhere. It may split a sensitive name randomly, which does not change its score or summed weight. The blind outcomes have zero score gradient. Hence the entire [metric](source_metric.md), curvature and derivative agree locally for all such lossless channels. This uses the structural blindness and the distinct centre scores. Equality at a point alone would be insufficient in a general family.

For a deterministic merger the loss from any two differently scored positions is at least \(P_i P_j(u_i-u_j)^2/(P_i+P_j)\). Arb verifies a strict lower bound of \(10^{-6}\) on every such pair in each panel with simultaneous absolute errors up to \(2\times10^{-10}\) per endpoint probability. The closest case is B,G in the upper zero-flux panel, about \(1.054\times10^{-6}\). This lower bound does not extend to arbitrarily rare random mixing.

## A spatial comparison without a hidden source label

Toss a fair coin to launch at \(x\pm\epsilon v\). Estimate J as above with the coin known and with it hidden. By the [merge identity](SourceReveal.lean) the difference is

\[
 \frac12\sum_i\frac{P_i^+ P_i^-}{P_i^+ + P_i^-}(u_i^+-u_i^-)^2 .
\]

Divide by \(\epsilon^2\) and take the limit. The result is \(v^T g v\) with \(g=\sum_i P_i\,du_i\,du_i^T\). The [fourteen-launch inversion](spot_counts.md) gives those derivatives directly without taking noisy small differences. The receipt checks a finite direction (1,−1,1) in the rescaled chart. The tests also split a sensitive name, merge a blind name with D as a failing control and erase the source contrast entirely.

**2b · Limit.** The proof fixes a question that is independent of the format of a lossless position report. It does not force this question to measure proper distance or to be invariant under changing the physical probe.
