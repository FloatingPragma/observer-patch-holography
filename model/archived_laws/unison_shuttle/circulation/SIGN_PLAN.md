# A sign test with the full error distribution

**2a · Exploratory follow-up.** The [adjacent label test](NEIGHBOR_PLAN.md)
leaves a low mean and an appreciable square mean, with no
resolved negative slopes by those two moments. Test a different
implication of nonnegative response on the same delivery.
This design uses that observation. Include all the preceding
selections, controls and one extra test on all readings. Its
allowance covers these choices only.

For measured slope plus 1/500 write $X$ and call its noiseless
value $u$. Let $v=97/300$. For $w=1,1.5$ and $a=0.4,0.6$ take

$$
H=e^{w^2v/2}\sin(wX)
 -\tfrac12(e^{2w^2v}\sin(2wX-wa)+\sin(wa)).
$$

Its conditional mean is $\sin(wu)(1-\cos(w(u-a)))$ by the
Gaussian characteristic function. It is nonnegative when
$u\ge0$ since $u\le1.002$, and always at least $-2$.
Use the product of $1-bH$ with $b=0.025,0.1,0.2$ for each
of the four choices. The factors are positive by the
triangle inequality. With $M$ values below the target,
the conditional expectation is at most $(1+2b)^M$.
Give the simultaneous lower confidence counts by Markov
with threshold $49\cdot12/0.01$. Report all 49 maxima and
the individual scores. Check the full sample and both
central parities separately. No pooling of different runs.

**2b · Spatial implication.** The corner graph is connected.
One ideal $k<-1/500$ suffices for a negative second variation.
Use displacement 641 on that corner and −1 on every other
corner on its label. Positive terms contribute at most
641/5 against a negative contribution below $-641^2/3000$.
A sum of paths realizes the zero-sum displacement. This
addresses the central potential only. It does not measure
a physical instability, gravitational curvature or dimension.
