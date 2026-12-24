# Can a passing pulse change what the next one does?

[Hinge Pairs](README.md) · [Plan](CROSSING_PLAN.md) · [Experiment](crossing.py) · [Checks](test_crossing.py)

**On Hinge Pairs, changing a stored repair changes the signal downstream. Crossing a second pulse through the first produces interference while leaving the transfer unchanged.** This separates two potential sources at fixed calibrated readers. The final law remains open.

## 2a and 2b · Six regions on a single settled sphere

Use the [six settings](CROSSING_PLAN.md) in order at Level 5 centres 832, 1856, 2880, 3840, 8000 and 10048. In each region read all nineteen homes up to three contacts away, indexed by the [same chart](../hinge/packet_clock/field.py). External inputs and their replies give the three [corner means](README.md#2a--what-the-two-comparisons-measure) at each arrival. The first two deliveries also fix the gain on each panel. Use corresponding chart slots and normalize by that gain to the power of the local arrival count. Contact correspondence, the preparation, local grouping of reports and the linear reader are supplied. Neither the setting numbers nor the arrival counts give physical times.

With $m_0,m_A,m_B,m_{AB}$ denoting **settings** at the same local count, predict $m_{AB}=m_A+m_B-m_0$ without its records. For the squared sum $I(m)=(\sum_i m_i)^2$, the corresponding mixed difference should instead give

$$
I(m_{AB})-I(m_A)-I(m_B)+I(m_0)
=2\sum_i(m_A-m_0)_i\sum_j(m_B-m_0)_j.
$$

This distinguishes a detector's nonlinear reading of two passing signals from a change of one signal's propagation by the other. The intensity is a specified comparison. Its relation to physical stress is open.

| Release | Triples predicted | Nonzero mixed intensity | Mixed intensity at centre, arrival 4 | Transmission factor after the tree edit |
|---|---:|---:|---:|---:|
| [14130260](crossing_14130260.json) | 266 of 266 | 55 | $32768/7^8$ | $7/5$ |
| [14130261](crossing_14130261.json) | 266 of 266 | 55 | $-32768/7^8$ | $7/5$ |
| [Hinge Corners 14130260](../hinge_corners/crossing_14130260.json) | 266 of 266 | 55 | $32768/5^8$ | $1$ |

Both pulses first reach the central detector at 4. Changing the carrier reverses the sign of their interference there. Every later comparison through 14 obeys the linear prediction. The receipts use exact integers, without rounding or a fitted intensity normalization.

## 1 · Why the cancellation holds beyond these settings

Fix an opening and negate the three signs incident on each of a set of homes. On a side the resulting factor is the product of the two home signs. Every corner vote is unchanged by cancellation around that corner. Hence the same tree with the same priority performs the same repairs, and the counts, memory sizes and internal returns stay fixed. Multiply every coordinate at a flipped home by minus one. In that frame the external signs return to their original values, the local reflection commutes with the frame change and the initial vectors at the flipped homes are negated.

For two **disjoint** flip sets the aligned initial change is therefore the sum of the two separate changes. The same linear update acts for every delivery. This proves cancellation for all aligned linear readings on one construction for as long as that update continues. On the disjoint experimental disks the proof only needs matching interiors. The most distant report used is four contacts from its centre at arrival 15, so all dependencies lie within the prepared radius of 30. The nineteen mean receivers avoid the switches, so their frames need no further correction.

## 2b · A change the same receivers can detect

On the last two disks remove the prescribed reversal on the tree side of the centre before repair. Compare the pulse from settings 6 minus 5 with 2 minus 1. The sole shortest route from A to the downstream receiver at $(1,0)$ uses six contacts of colours 0 and 1, passing through the centre at contact four. The other home touched by the edit lies off this route on colour 2. At first arrival each traversed home contributes [the factor $2/d$](README.md#2a-and-2b--what-arrives-at-the-other-end) to the leading term apart from a common launch factor. Only the centre changes from seven inputs to five. Thus the factor $7/5$ applies both there and downstream. The control keeps five inputs throughout.

The sum of the launch counts measured at the centre changes from eight to six. At the downstream receiver it stays eight in all six settings. All three components of its first pulse change by the predicted factor on Hinge Pairs. Its first arrival stays at six. This control tests sensitivity to altered transfer, even at an unchanged receiver.

**Consequence for OPH-14.** Through this linear channel, disjoint sign switches cannot produce a source-dependent change of propagation at fixed repair pattern. Frozen storage can change the amplitude. Neither finding supplies an independently measured trajectory, clock change or curvature. A different source, an adaptive detector or a medium that continues to respond after settlement needs a separate analysis. In particular this experiment gives no general exclusion of effective gravity.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_pairs.crossing 14130260
python -B -m model.candidate_laws.hinge_pairs.crossing 14130261
python -B -m model.candidate_laws.hinge_pairs.crossing 14130260 --control
python -B -m pytest -q model/candidate_laws/hinge_pairs/test_crossing.py
~~~

Each run uses its own pilot and the [independently checked execution](README.md#replay). The receipts give the SHA-256 digests of the pilot and fifteen complete deliveries.
