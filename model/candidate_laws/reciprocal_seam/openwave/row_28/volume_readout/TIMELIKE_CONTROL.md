# Can three clocks give the volume without timing light?

Three travelling clocks can determine the curvature scale and thus a central observer's diamond four-volume **if** their shared records already admit the four-dimensional de Sitter description. The comparison times no light signal and does not count delivered reports. The results below are analytic controls, not new Reciprocal Seam measurements.

## Three junctions and a held reunion

At junction `O`, the central clock and a released clock agree on one event ID. A separately calibrated local comparison gives their relative rapidity \(\chi\), or equivalently their relative Lorentz factor \(\gamma=\cosh\chi\). The released clock meets a third clock at `A`. That third clock later meets the central clock at `B`. All three legs must be freely falling timelike geodesics on the same effective branch. At the junctions the clocks compare identities and read their own elapsed proper times. No common time origin or distant synchronization enters.

Let \(T=\tau_{OA}\), \(\beta=\tau_{OB}/T\), \(r=\tau_{AB}/T\) and \(x=HT\), where \(H=c/R>0\) is the vacuum curvature scale. To derive the reading, use length-time units \(c=1\). From the apex point \(P\) on the de Sitter hyperboloid, a clock with unit timelike tangent \(u\) has trajectory \(P\cosh(s/R)+Ru\sinh(s/R)\). At `O` the two tangents have inner product \(-\gamma\). The endpoint inner product of `A` and `B`, divided by \(R^2\), is \(\cosh(rx)\) on the timed geodesic branch. Expanding this product gives

\[
\cosh(rx)=\cosh x\cosh(\beta x)-\gamma\sinh x\sinh(\beta x).
\]

With \(\beta=3\) and \(r=1\) this reduces to \(\gamma=\tanh(3x/2)/\tanh x\), which strictly decreases from \(3/2\) to \(1\). Its logarithmic derivative is \(3/\sinh(3x)-2/\sinh(2x)<0\). Thus that comparison identifies \(HT\) without fitting a travel delay or a density per report. [Timelike de Sitter embedding and invariant separation](https://physics.lnu.edu.ua/jps/2022/3/pdf/3002-14.pdf#page=3)

| Analytic control, with fixed launch \(\gamma=35/27\) | Calibration trial \(\tau_{OA},\tau_{OB}=T,3T\) | Held trial \(\tau_{OA'},\tau_{OB'}=T/2,3T/2\) |
|---|---:|---:|
| de Sitter, inferred from the first reunion | \(\tau_{AB}/T=1\) gives \(HT=\log 2\) | \(\cosh(H\tau_{A'B'})=121/108\), so \(\tau_{A'B'}/(T/2)\simeq1.40190\) |
| Flat, same release and clock durations | \(\tau_{AB}/T=2\sqrt5/3\simeq1.49071\) | Same ratio \(2\sqrt5/3\) |

Both de Sitter trials fit in the central clock's static patch. At calibration, the released clock meets the third at central areal radius \(R\sqrt{\gamma^2-1}\sinh x=R\sqrt{31}/9<R\), and the held meeting is nearer. The central clock dates `B` and `B'` on its own geodesic. The held trial repeats the launch rapidity without fitting its reunion duration.

The error check does not require exact time ratios. Rewrite the equation as \(\gamma=1+2\sinh(a x)\sinh(b x)/[\sinh x\sinh(\beta x)]\) with \(a=(\beta-1-r)/2\) and \(b=(\beta-1+r)/2\). For the tested box \(0<a<1\) and \(0<b<\beta\). Each corresponding ratio decreases in \(x>0\) because \(y\coth y\) increases. The original quotient increases in \(\beta>1\) and decreases in \(r>0\). These monotonicities reduce the error envelope to its corner functions. For simultaneous bounds \(\beta\in[2.99,3.01]\), \(r\in[0.99,1.01]\) and \(\gamma\in35/27\pm0.001\), the executable encloses \(HT\) in \([0.6801,0.7057]\) and excludes the flat control using rational arithmetic. [Executable control](timelike_control.py)

On that same branch, the causal diamond whose tips on the central clock are separated by \(D\) has proper four-volume \((4\pi/3)R^4[2\log\cosh(HD/2)-\tanh^2(HD/2)]\). This is an interval volume of agreed events, not a simultaneous spatial volume. The triangle also fits within a two-dimensional section and cannot establish spatial rank three. To call \(H\) an expansion rate rather than a curvature scale requires the identified expanding congruence. The triangle itself measures time in the clock's units. Expressing \(R=c/H\) in length units uses the clock and speed calibration. [Diamond volume](https://arxiv.org/abs/0706.0603) · [Vacuum branch and level scaling](../LEVEL_SCALING.md)

## What finite matching clock intervals cannot show on their own

Even if all the timelike pairs among finitely many witnessed events had **exact** geodesic clock readings, the records need not fix a proper volume without a branch or a density theorem. In a flat comparison diamond, choose a small interior open region disjoint from the finite set of recorded clock paths and the maximizing lines for all measured pairs. Pick a smooth positive conformal factor \(\Omega\) that is one off that region and strictly below one on a smaller open set. Multiplying the effective metric by \(\Omega^2\) keeps the causal order and null paths, so the diamond has the same tips and same event set. Every measured path keeps its length. No competing path can get longer, so the unchanged maximizing lines still give the same exact timelike separations. The proper four-volume, however, is \(\int\Omega^4\,dV_4<V_4\). The control concerns what the records distinguish among smooth effective descriptions. It does not claim that both metrics satisfy the same effective field equation or that either is a Reciprocal Seam solution.

## What a native trial would need

The native transported hand tested on Level 202 retained its phase during booked transfer. It counted remote dwell and matched the parked duty control at reunion. It therefore does not supply the freely moving proper hand for this test. The nearest Level 13 archived hand belongs to observer `67108864`, one enrolled crossing from observer 0, and its terminal booking does not date a travelling clock. A bounded trial would qualify a carried hand that keeps running through free motion, identify the junctions and geodesic legs, and independently calibrate the local launch rapidity. It would hold the shorter reunion out. This calculation reads no new archive bytes. A passed trial would qualify the instrument on that preparation. Bypassing a direct Level 202 expansion measurement still requires a law-level implication that attaches the Level 202 screen and its area calibration to the same physical horizon and branch. [Native transport and parked control](../../row_21/signal_order/CLOCK_SIGNAL.md) · [Archived Level 13 hand](../THREE_LEVEL_FRONTIER.md) · [Same-horizon premise](../fixed_capacity/README.md)

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout.timelike_control
```
