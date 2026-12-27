# Can a tie retain a measurable turn without losing exact repeats?

**Janus Normals · 1, 2a and 2b.** A proposed change to Janus v1. The final law remains open. This test concerns two consecutive records of the same author. No proper time, distance or transport between authors follows.

## Change and prediction

Use the [Janus schedule, contacts, pulses, verdict, reset and collection](../janus/SPEC.md). Keep the twelve requests. Replace the private poles by the oriented unit normals to pairs of distinct request axes. Sample as before with weight proportional to the absolute projection of the request. The request never ties. When the current direction ties, resolve its sign against the cross product of the current and preceding distinct **published** signed directions in that order. In the absence of that pair use a fresh fair sign. The orientation uses the positive determinant convention of [the earlier turn reader](../janus/split_reader/TURN_PLAN.md). Test the reversed cross product and a fresh fair tie as controls. All other comparisons use the same dot product signs.

For a signed triple $p,v,r$ keep the middle oblique cases $|v\cdot p|=g=1/\sqrt5$. Let $s=2g$, $f=(v\times p)/s$, $e=(p-g'v)/s$ with $g'=v\cdot p$. An enumeration of the normals gives $a=\sqrt{(5-\sqrt5)/10}$ and $k=as$. With hand $h=1,-1,0$ for the three services, predict the fresh mean $\mathbb E[r\mid p,v]=(v+hkf)/3$. This is a calculation made before the releases. It puts the effective direction outside the qubit ball for either nonzero hand. Test the cost as well as the signal.

## Releases and decision

For each of 20 and 80 homes use 512 fresh seeds for each hand. Start at $49600000+10000L+1000j$ for level $L=0,1$ and hand index $j=0,1,2$ in the order above. Use ordinary random openings and questions. Compare every full Collider settlement to an independent Python implementation, rotating among three ready orders by seed. Require home 0 and the highest numbered home to agree on all signed triples. Count each author once. No prepared second copy, private poles or hidden clock enters the reader.

Check all adjacent repeats in either orientation, including straight middle answers. Any reversed signed direction or inconsistent copy fails the corresponding prediction. For every service and level, on the oblique subset report means of $e\cdot r$, $f\cdot r$ and $(v+hkf)\cdot r/\sqrt{1+h^2k^2}$. Expect $0,hk/3,\sqrt{1+h^2k^2}/3$ respectively. For the 18 bounded means take simultaneous two-sided 95 percent Hoeffding half-widths $\sqrt{2\log(720)/n}$ under independent draws. Separate the two hands from the fair control by the signed transverse mean. Report whether each third interval excludes the upper limit $1/3$ for an ordinary qubit before an independent uniform request. Keep inconclusive intervals. Do not select by the last request or the results.

The design supplies the pole menu, tie rule and handedness. A turn obtained this way would be an observer response to those choices. It would leave the clock, the admissible effective state space and the physical meaning of the response to establish.
