# Can the three pushes have different strengths?

**Even with an arbitrary momentum for each push, the third current misses the prediction by 8.25% of the observed value.** This tests whether the mean work and signed current on the [same Level 202 guide](IMPULSE.md) read a single free particle's kinetic energy and velocity from rest. No result here requires treating every localized excitation as a free particle.

Use the three smallest nonzero pulse settings on the negative lead at 1553752664. Compare the odd and quarter-turn counters on separate copies. Keep the same stationary ensemble, including every launch line. The increments K use exchange units. The speed candidate v is the absolute current in links per exchange exposure. Reverse all pulses as a control. These are calculated detector means on replicas. This is a retrospective check.

| Additional load cost | Rest energy fitted to settings 1 and 2 | Predicted speed at work reading 3 | Calculated speed 3 |
|---|---:|---:|---:|
| 0 | 0.692134 | 0.349188 | 0.322581 |
| 8 | 0.134214 | 0.067712 | 0.062553 |

For positive rest energy R and any common speed conversion c, eliminating momentum from the free energy and velocity relations gives

$$
v^2/K = c^2 g(K,R),\qquad g(K,R) = (K+2R)/(K+R)^2.
$$

At two positive energies x < y the ratio g(x,R)/g(y,R) decreases strictly from y/x to 1. Indeed the derivative in R of log g increases strictly with K. The first two points therefore fix both R and c when the ratio is in range. The third work reading predicts the third speed.

There is an exact test even without fitting. The second derivative of g in K is $2(K+4R)/(K+R)^4$, strictly positive. A straight line cannot meet this curve in three distinct points. The [independent reconstruction](test_impulse.py) gives $K=w(1-\cos q)$ and $v=w|\sin q|$ with $w=10/31$ or $74/1183$. Consequently $v^2/K=2w-K$ is exactly linear. Pulse reversal changes the current sign and leaves the conclusion unchanged. [Test and positive controls](test_no_impulse_scale.py)

This excludes the sharp interpretation of these two guide counters at the same three settings, even with nonlinear momentum calibration. A mixture need not obey a sharp energy–speed relation in its means. The [separate packet test](IMPULSE.md#could-a-spread-of-momenta-explain-the-discrepancy) allows mixtures under the additional equal-impulse hypothesis. Neither result assigns a mass to the underlying charge.
