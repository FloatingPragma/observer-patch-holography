# At one site the labels already give the position

**Remove the source and keep only the chosen record numbers. The inferred direction and distance stay exactly the same.** Thus the distance dependence in the [two-source comparison](pair_rim.md) tests the supplied angular timing. The v4 readings contribute the source strength in the calibrated clock units.

[Expectations](one_site.json) · [Experiment](one_site.py) · [Exact bin and held checks](test_one_site.py) · [Four sites without the stop labels](rim_bearing.md)

## 2a · What A records

At A, give B the chart position \(de\) relative to A, with \(e=(2,-3,6)/7\), d either 1/16 or 1/8. Use the [same B signs](mark_limit.md), \(N=960\), two continuing writes per sweep on each copy. At comparison label \(m=17/32\) choose a uniform ν and use the nearest stop to \(m+d\nu\cdot e\). The delay controller knows the position. With the two tap answers multiplied to give b, report \(w=s_j b\) if the selected sweep j is in 347…379 and zero otherwise. All attempts count. This guard covers the wide pulse including the six-sweep translation.

Record three means, \(C=\langle w\rangle,\ H=\langle(m-s_j)w\rangle,\ D=\langle\nu w\rangle\). The edges of these bins have \(7/640\le m-s\le29/640\). Even the nearer centre gives full bins. The conditional mean of ν at j is \((s_j-m)e/d\). With conditional mean of b independent of ν within a bin,
\[
 K=-D/H=e/d\qquad(H\ne0).
\]
Thus a single site gives \(V=E_A(4N^2 C/c_B^2)K\) in the [rim test](pair_rim.md), using A's [independent energy reading](single_stop.md) and B's blank probability. No rim average or input d enters the decoder.

| B | H | Length of K | Length of V |
|---|---:|---:|---:|
| Near | 1.42557 × 10⁻⁶ | 16 | 48838.83 |
| Far | 7.12784 × 10⁻⁷ | 8 | 12209.71 |
| Far, six sweeps later | 5.77003 × 10⁻⁷ | 8 | 12362.33 |

These are simulated expectations. For errors ε in vector norm on D and δ on H with \(\delta<|H|\), the error on K is at most \((\epsilon+|K|\delta)/(|H|-\delta)\). Gain and counting errors on C, c and A's energy enter separately.

## Controls that distinguish the inferences

1. **Labels alone.** Replace b by 1 throughout the guard. No tap outcomes or even pulse preparation enter. Both positions are recovered exactly. The six-sweep energy change disappears. A separate analytic control uses the [sign identity](mark_limit.md). With independent hidden signs on the duplicates, H and D both vanish and the ratio is undefined.
2. **Withheld stops.** Give A only ν and b at each of \(m_\pm=1/2\pm8/N\), with no guard or clock weighting. Then \(r(m)=\langle\nu b\rangle/\langle b\rangle=(E_B/M_B-m)e/d\). The difference \( [r(m_-)-r(m_+)]/(m_+-m_-)\) recovers K even with different overall gains at each date. It requires a nonzero source. The same controller still assigns the delays.
3. **Directional bias.** Retain a sign with weight \((1+\nu\cdot a/4)/1.25\), \(a=(3,2,0)/\sqrt{13}\), scoring zero otherwise. The longitudinal answer survives and a spurious transverse component appears. Shortening the distance until bins are cut also breaks the exact formula.

## 2b · What would turn the distance into a shared reading?

Supply the delays from identified send and receipt events with local clocks whose relation is checked independently. Keep the direction convention fixed across those events, including the blanks. Then the same algebra could test the proposed geometry. The [material control](rim_probe.md) illustrates why changing a controller input cannot by itself establish a physical response to B.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.one_site` from the research repository root.
