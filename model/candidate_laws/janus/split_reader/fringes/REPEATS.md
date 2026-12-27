# How much motion could repeated questions miss?

**Janus v1 · 2a and 2b.** The [two-frequency test](README.md) gives an exact implication for a particular hidden rotation between the second and third questions. Fresh releases bound some finite alternatives. They leave late returns unresolved. The final law remains open.

[Plan](REPEAT_PLAN.md) · [Records](repeat.json) · [Calculation](witness.py) · [Replay](README.md#replay)

## A repeat is a sensitive phase measurement

Keep an oblique middle answer $v$. Let the last request be on that same axis, in either orientation. Call the signed last answer $r$. Native Janus always gives $r=v$. If a hidden rotation about the first signed direction $p$ occurs before this question, the original and rotated directions have dot product $g^2+(1-g^2)\cos(\omega\tau)$ with $g=1/\sqrt5$. Under the [stated alternative](REPEAT_PLAN.md) the probability of $r=-v$ is

$$
 \frac25 \mathbb E[1-\cos(\omega\tau)] .
$$

This calculation requires the last request to be independent of that interval. Otherwise the distribution on repeats need not be the same as on other requests.

Homes 0 and 79 agreed on all 4,096 new releases, each checked against independent Python settlement. Of the 327,680 author words the following met the repeat condition. With no errors in $n$ trials the one-sided upper bound on the deficit is $\tfrac52(1-40^{-1/n})$. The two bounds together have at least 95 percent coverage in the independent draw model, separately from the first experiment.

| Middle turn | Repeat errors | Upper mean deficit | First positive endpoint of the allowed interval near zero for a fixed time |
| --- | ---: | ---: | ---: |
| Acute | 0 / 33,315 | 0.00027681 | 0.01830 |
| Obtuse | 0 / 12,641 | 0.00072945 | 0.03969 |

Endpoints are rounded up and are in dimensionless modular units. For a common deterministic interval near zero the smaller endpoint applies. At **19.558** both deficits fit again, at about 0.000153 and 0.000350. This is a genuine ambiguity of the repeat bounds.

## A bound for random intervals

Even with no maximum interval assumption,
$$
 \Pr(1\le|\tau|\le18)<0.00154
$$
at the same simultaneous coverage under this alternative. To see the separation, take $t=|\tau|$ in this band and reduce $At,Bt$ to $x,y$ in $[-\pi,\pi]$ by subtracting $2\pi m,2\pi n$. Here $0\le m\le4$ and $0\le n\le3$ are integers. Write $Q=x^2+y^2$.

* At $(0,0)$ we have $Q\ge A^2+B^2>3/2$. At $(4,3)$ even $(8\pi-18A)^2>3/2$.
* Otherwise $|mB-nA|>0.315$ by the [finite check](test_clock.py), using $1.2859<A<1.2860$ and $0.9624<B<0.9625$. Hence $Q\ge(2\pi\cdot0.315)^2/(A^2+B^2)>3/2$ by projecting onto $(B,-A)$.

For $Q\le4$ the sum of deficits is at least $Q/2-Q^2/24\ge21/32$ by the cosine bound through degree four. Above 4 the chord bound for the sine on $[0,\pi/2]$ gives at least $2Q/\pi^2>21/32$. The stated probability bound follows by dividing the sum of the two measured upper bounds by $21/32$. There is no assumption about the distribution outside the band.

These repeat data constrain a precession of the last retained direction. They neither measure an elapsed duration between the collecting homes nor constrain rotations on a different algebra of joint records. The [memory comparison](MEMORY.md) drops the rotation assumption and asks how well a reader could identify the middle direction while preserving repeats.
