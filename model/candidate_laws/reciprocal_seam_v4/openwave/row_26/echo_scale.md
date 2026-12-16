# What two returns on one clock can say about expansion

**The same echo bins at the beginning and end of 4,096 writes permit both a constant clock scale and a 20% increase in scale.** Under the prompt comoving interpretation they exclude a 40% increase. The test bounds a proposed conversion of records into intervals. It measures no change of curvature caused by matter.

[Return records](../row_27/return_spacing.md) · [Bounds](echo_scale.json) · [Calculation](echo_scale.py) · [Integer endpoint checks](test_echo_scale.py) · [Bin implications in Lean](EchoScale.lean) · [Three-echo discrimination](../row_28/echo_interval.md)

## 2a · The record

Observer 346 uses its own clock at face 127. On separate Level 3 runs it sends twice to a permanent mirror on either face 41 or face 40 of observer 84. The first signed mirror contrasts are at writes 2 and 4 respectively. After the second send they are again at 2 and 4 relative to that send. No clock at the mirror sets the return time. For the apparatus, source digest, errors and changed-launch control see the [permanent mirror experiment](../row_27/return_spacing.md).

## 2b · Test the expanding half-line clock

On a vacuum conformal net, interval modular flow is related to dilations by the [Bisognano–Wichmann property, equation (3)](https://arxiv.org/pdf/hep-th/9703129#page=5). Borrow the expanding half-line form as a hypothesis. Assume the measured modular intervals between successive writes are constant on one fixed clock algebra. In light propagation coordinates the optical label of write n then has the form
\[
 T(n)=b-C z^{-n},\quad C>0,\quad z=e^h>1 .
\]
Here \(h=2\pi|\Delta s|\) for a modular interval \(\Delta s\) in that convention. In a common conformal metric with comoving stations and proper duration proportional to this clock, the ratio of scale factors across S writes is \(R=z^S\). Neither that metric nor equal modular intervals per write follow from the register count.

Assume a first response at integer k locates an optical arrival in \((k-1,k]\) relative to a launch at a count boundary. Name the two exact return ages \(u_i\in(1,2]\), \(v_i\in(3,4]\) on launches \(n_0=0,n_1=S=4096\). These are paths to different ports on **one** observer. They can have distinct optical lengths only with an additional interpretation of the apertures or of path delays. Here are three nested tests.

1. **Constant optical difference.** Require the difference between the optical labels at the two returns to be the same at both sends. A common optical offset at each send cancels. A common constant reception delay in sender writes multiplies both differences by the same factor. Thus
   \[
   R(z^{-u_0}-z^{-v_0})=z^{-u_1}-z^{-v_1}.
   \]
   Each parenthesis lies between \(z^{-2}-z^{-3}\) and \(z^{-1}-z^{-4}\). Therefore \(R<z+1+1/z\).
2. **Fixed common latency.** Require a fixed optical journey for each path and a common fixed additive latency \(0\le D<2\) in sender writes. The long path gives \(R=(1-z^{-(v_1-D)})/(1-z^{-(v_0-D)})\). Its upper envelope uses ages 4 and 3. The resulting ratio increases with D, giving \(R<1+1/z\).
3. **Prompt.** Require fixed optical travel and zero extra latency. Then \(R<(1-z^{-4})/(1-z^{-3})\) from the long path alone.

| Assumptions | Upper limit on h per write | Upper limit on R |
|---|---:|---:|
| Difference | .000268216 | 3.000001 |
| Fixed common latency | .000169205 | 1.999831 |
| Prompt | .000070227 | 1.333287 |

These are necessary bounds rounded outward. For each bound the ratio of the increasing left side to the envelope increases strictly for \(z>1\). For the first, the logarithmic slope of the envelope in z is less than one. The other two envelopes decrease. The [checks](test_echo_scale.py) bracket each threshold in z to \(10^{-14}\) with integer arithmetic. The [Lean proof](EchoScale.lean) checks cancellation and the first and third bin implications.

A fixed clock with travel times 1.5 and 3.25 fits. For a second example take R = 1.2 and the same two initial ages q. The predicted later ages \(-\log(1-R(1-e^{-hq}))/h\) are 1.800012 and 3.900056. Both still fit. The known null and expanding examples are alternative readings of the same four bins. A change of just the launch pattern can also push the long arrival to five. A comparison of [tagged returns](../row_27/pulse_return.md) tests a different preparation on the signed source.

The next physical check is an independent modular interval per write and a verified comoving path. Only after that calibration could these inequalities rule out a proposed vacuum expansion. The matter response would require the change of the same readings under an independently weighed source. Neither the half-line hypothesis nor the clock bound supplies Newton's constant.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.echo_scale` from the repository root.
