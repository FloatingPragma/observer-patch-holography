# Can an unpaid signal set the ruler?

The measured ordering is conditional on the [Cycle](../../duet_cycle/README.md) detector and the supplied Born probabilities and hand updates.

**The ordering reverses.** In units of the paid resting beat on each sphere, the first preparation gives a smaller unpaid beat and a larger paid beat. Changing the motion labels independently on each background cannot restore a common increasing relation between these readings.

[Plan](PLAN.md) · [Instrument](run.py) · [Reader](read.py) · [Checks](test_ruler.py) · [Reports](beats.gz)

This uses the bare [Duet Cycle](../../duet_cycle/README.md) control from [Watch](../README.md) with a supplied interference detector. The final law remains open.

## 1 · Substrate

Ten disjoint vacancy and double pairs undergo strict repair at level 0. Start with six or twenty reserve halves per home before funding. Use the [balance preparation](../balance/PLAN.md) to bring the payment to home 5. After debit each home has one extra half from the repair and one incident unit of squared writing. Together with the opening excess this gives price 2 or 16. The reported counts include all recipients. The execution checks every possible terminal credit.

The [Cycle circuit](../../duet_cycle/READINGS.md) leaves one contact at each home outside the rings. Use it as a reference. Write $v$ for the unit local direction of reflection. Its amplitudes on that third contact and the odd slot are $\sqrt u,\sqrt b$, with $u=h/3$. Let the reference $f$ have just those two entries,

$$
\epsilon_i(\sqrt b,-\sqrt u)/\sqrt{u+b},
$$

where opposite ends of each third contact have opposite signs $\epsilon_i$. The reference is orthogonal to the local direction. Reflection negates it, and exchange negates it again. The same holds for zero payment.

Prepare the equal amplitude over the twenty homes with the Cycle contact tree. Rotate the local direction to $(v+f)/\sqrt2$. After the chosen exchanges each home measures along $(v+f)/\sqrt2$ and $(v-f)/\sqrt2$ and counts all remaining outcomes together.

## 2a · Observer measurements and effective fields

For circuit angle $t$, ready probability $p$ and payment $w$, let $\theta=pw/64$, $h=p^2\,\mathrm{sinc}(\theta)$ and $b=\sin^2(\theta/2)$. The uniform direction $V$ evolves under the exchange $U$ in the span of $V$ and its reversal $SV$. Their overlap is

$$
\cos\omega=\cos\theta-2u(1-\cos t).
$$

Resolving $U^n V$ on $V$ and $(SV-\cos\omega\,V)/\sin\omega$ gives coefficients $\cos(n\omega)$ and $\sin(n\omega)$. Each home sees the same first coefficient. In the second vector the projection onto its local reference, relative to the common home amplitude, is $\epsilon_i\,2\sqrt{ub/(u+b)}/\sin\omega$. Summing the two sign populations separately across homes therefore gives

$$
P_\pm(n)=\frac14\left[(\cos(n\omega)\pm1)^2+
\frac{4ub}{u+b}\frac{\sin^2(n\omega)}{\sin^2\omega}\right].
$$

**Correction to the analysis.** The initial inversion discarded the second term because the total overlap vanishes. That failed already at the first paid exchange. Local squared projections add regardless of their opposite signs. The [check](test_ruler.py) tests both populations separately against the corrected formula and retains the failed prediction. The records, settings, stops and criterion are unchanged.

Subtracting gives $P_+-P_-=\cos(n\omega)$. The observers use only the counts and stops. Form exact binomial limits on each population with tail $0.01/2000$ on either side. Subtract opposite endpoints and keep every compatible branch in $[0,\pi]$ at every stop. These 600 proportions have at least 99% simultaneous coverage. All twelve inversions left one interval each. Divide both moving angles by the paid rest angle on the same sphere and in the same orientation. The bounds below enclose both orientations.

| Price after debit | Unpaid motion / paid rest | Paid motion / paid rest |
| --- | ---: | ---: |
| 2 | 2.99997–3.00007 | 3.16703–3.16713 |
| 16 | 3.00153–3.00165 | 3.16552–3.16564 |

## 2b · Shared readings

Every home receives the same reports. Any common multiplicative time conversion cancels in each ratio. Even if each sphere chooses its own motion coordinate, an increasing unpaid reading followed by an increasing paid reading in that coordinate would preserve the ordering. The two measured pairs violate that prediction. The settings were chosen from the law to expose this small difference. The test does not require the settings to be equal.

### Why matching the unpaid reading exactly also fails

This is a calculation on the law. Allow any fixed positive payment $m=w/64$ in its domain. Write $k$ for the **unpaid** angle divided by $p$. Hold $k>0$ fixed by adjusting the circuit on each background. Within the common accessible band, write $a=\cos(pm)$, $s=\mathrm{sinc}(pm)$ and $z=1-\cos(pk)$. The paid angle satisfies $\cos\omega=a-sz$. Then **$\omega/p$ increases strictly with $p$**. Dividing by $m$ gives the same conclusion for the ratio to the paid resting beat.

For a proof put $g(x)=\arccos x\sqrt{1-x^2}$ and $G=-g''$. Define the difference from the tangent

$$
B(x,d)=g(x)-d g'(x)-g(x-d)=\int_0^d (d-r)G(x-r)\,dr.
$$

Here $g(1)=0$ and $g'(1)=-2$ by limits. Differentiating the paid cosine at fixed $k,m$ gives

$$
(p\,d\omega/dp-\omega)\sin\omega=B(a,sz)-s B(1,z).
$$

The identity $\arccos x/\sqrt{1-x^2}=\int_0^\infty (\cosh t+x)^{-1}dt$ follows by substituting $\tanh(t/2)$. Multiply by $1-x^2$, differentiate twice and substitute $\cosh t=1+(1+x)v$. For $-1<x<1$ the derivatives are integrable uniformly on compact subintervals, and

$$
(1+x)G(x)=2\int_0^\infty\frac{\sqrt{v^2+2v/(1+x)}}{(1+v)^3}\,dv .
$$

This positive expression decreases with $x$ and extends to 1. Since $\tan(pm/2)>pm/2$, we have $1+a<2s$. For $0\le r\le z$, $1+a-sr<s(2-r)\le 2-r$. Thus $s G(a-sr)>G(1-r)$. Integration gives the strict sign above. The intermediate backgrounds are accessible since $(1-\cos(pk))/p^2$ decreases for $0<pk<\pi$.

This excludes one operational clock and ruler pair for Cycle. A [separate bound](LIMIT.md) addresses adding more slots to the circuit. Both proofs concern angular beats in the uniform family. They leave open other clocks and detectors. The comparison supplies no length in three dimensions or measured curvature.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). There are 32,768 independent detector draws at each of 25 stops per preparation and orientation. Each digest covers one ordered sequence of one-byte detector indices. The uncompressed SHA-256 on Windows and Linux is 088d4da8b1512d56a9cb2fb3746f594e8d1c82f00aca961ba0d42838f2507f18.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_watch.ruler.run
python -B -m model.candidate_laws.duet.experiments.duet_watch.ruler.read
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_watch/ruler
~~~
