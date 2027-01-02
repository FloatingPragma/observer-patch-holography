# One massive equation fits all three readers

**2a · OW-30 and OW-03.** The first two readings at each station suffice to reproduce all **3,840 later signs** using one Klein–Gordon equation. Three independent local oscillators give the same sampled answers. Four preparations separate these accounts at a quarter interval. That mark is presently unmeasured.

[Exact replay](fit.py) · [Three reader records](../../independent_time/README.md) · [Constraints on missed cycles](README.md)

[A second fit](priced/README.md) matches both job totals on the eight first/opposite preparations and gives a different quarter prediction on ofo and fof. Its speed can be tested against the limiting work ruler.

## What is being fitted?

On the first bounded Level 202 placement, observers 65266, 65180 and 64128 report whether the companion paid alongside their primary or intervening payer. Score presence as $+1$, absence as $-1$. Take all 64 combinations of four local preparations and both scans. Each observer reports twelve signs. Use its first two signs $u,v$ to set
$A=(u+v)/2$ and $B=(u-v)/2$. Then compare the following ten signs per reader. The design used the known patterns. These are retrospective predictions and the two scans are repeat checks.

Supply a chart with centre $(0,0)$, left $(1,0)$ and right $(0,1)$ in units of a distance $d$. Assume synchronized primary marks an interval $T$ apart and a second mark halfway between, writing $s=t/T$. These choices test a possible reading of the signs. The records establish neither this right angle nor these exact relative dates. The chart can be embedded in three dimensions with no variation along the third axis.

## Four plane waves and a standing component

Try $\partial_t^2 f=c^2\nabla^2 f-\mu^2 f$ with $\mu=\pi/T$. A spatially uniform wave now has a half turn per primary interval. Take one spatial half turn per arm for each nonzero component of the wave vector. If one arm gives temporal harmonic $b$ and both give $h$, the dispersion requires $h^2=2b^2-1$. To reverse on successive primary marks both must be odd. The smallest $b>1$ is 5, giving $h=7$ and $(cT/d)^2=24$. This sets the speed by the desired sampled response. It is a fit.

For each $l,r$ equal to zero or one, take $h_{lr}=1,5,5,7$ for $00,10,01,11$ respectively. A pure travelling wave is

$$
F_{lr}(x,y,s)=
\frac{\cos\!\left(\pi[l x+r y-h_{lr}(s-1/4)]\right)}
     {\cos(\pi h_{lr}/4)}.
$$

It has the required dispersion since $h_{lr}^2=1+24(l^2+r^2)$. At any observed point the first two samples coincide and every primary interval reverses both. The time origin of this phase is a supplied choice.

Assign the three $A$ values to the three corners. Complete the square by assigning $A_L A_C A_R$ at $(1,1)$. Use each wave with coefficient $\tfrac14\sum_{x,y=0}^1 A_{xy}(-1)^{lx+ry}$. This reproduces the corner values by orthogonality. When all three initial pairs agree within each reader, only **one** wave is needed. This includes all eight first/opposite preparations. For mixed launches the unmeasured fourth value is a convention.

For the remaining $B$ component take $p=\pi/\sqrt8$ and add

$$
\left[
B_C\cos(px)+
\frac{B_L-B_C\cos p}{\sin p}\sin(px)+
\frac{B_R-B_C}{\sin p}\sin(py)
\right]\cos(2\pi s).
$$

The three coefficients interpolate the three $B$ readings and $2^2=1+24/8$. This term too satisfies the **same** equation. All terms run freely after the initial conditions in the fitted description. The spatial profile uses the three local readings together. It gives no evidence for physical propagation of a disturbance between them.

## A comparison that could fail

Instead let each reader evolve its own signal $A[\cos(\pi s)+\sin(\pi s)]+B\cos(2\pi s)$. Every enrolled sign agrees. At $s=1/4$ the local description reads $\sqrt2 A_C$ at the centre. The wave description reads $\sqrt2 A_L A_C A_R$. For **off, ffo, foo and oof** the signs are opposite. For example, on off only the left launch changes from fff. The central wave signal becomes positive and the local signal stays negative. Here f and o mean first and opposite.

The comparison tests these two fits. Another harmonic choice, spatial completion or instrument could change the answer. A usable quarter reading needs an independently dated, phase-sensitive measurement on the same free preparation. On the eight blank/double combinations the signal uses only the term at frequency $2\pi/T$. Yet the [long job](capital/extended/forecast/transfer/balance/ten/README.md) costs 66 on `--b` and 68 on `bb-`. Reversing every sign preserves the frequency. No nonconstant affine conversion of that bill gives the energy of one quantum on all these preparations. The fitted gap is not a rest-energy measurement. OW-03 still needs the independent energy comparison, and OW-30 still needs a measured matter frequency and wave number at a held setting with the gap and speed already fixed.

Run `python3 -IBS fit.py` here. The reader checks the contacts at both ends, the four dispersion identities, the even component, all later samples and the four opposite predictions.
