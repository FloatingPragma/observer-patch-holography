# The least recoil cost of one prescribed trip

**1 · The motion hypothesis.** Use the [planned](PLAN.md)
straight flights in a common flat chart with light speed one.
Each discrepancy starts and ends a transfer at rest. During
flight its four-momentum is constant. Only outgoing future
causal radiation can exchange four-momentum with it at launch
and stopping. There is no incoming impulse, external support
or absorption. These are assumptions about how to describe
the delivered tracks.

## 2a · The predicted energy

Let the initial rest mass be $m>0$, the speed $0<v<1$,
the flying energy $E$ and the final rest mass $r$. Project
momenta along the flight direction. Even for many outgoing
rays the sum of their energies dominates the absolute value
of their total projected momentum. Conservation at each end
therefore requires

$$
m-E\ge vE,\qquad E-r\ge vE .
$$

Consequently $E\le m/(1+v)$ and
$r\le m(1-v)/(1+v)$. A backward ray of energy
$w=mv/(1+v)$ leaves the flying pair of components
$(E,p)=(m-w,w)$. An equal forward ray stops it at mass
$m-2w>0$. These rays attain the minimum total loss $2w$.
Changing flight speed or allowing incoming energy changes
the problem.

For an opposite pair at rest with masses $m,n$, let $w,z$
be their respective launch costs at the same speed. They meet
halfway in half a layer. Along the first charge's direction
the total incoming components are $(m+n-w-z,w-z)$.
Two outgoing rays with energies

$$
F=(m+n-2z)/2,\qquad B=(m+n-2w)/2
$$

along the forward and backward directions carry this sum.
Including the launch rays, the emitted energy is $m+n$.
A like meeting leaves both masses in place. A hold costs zero.

## 2b · A weak conservation identity

Let each straight segment carry constant four-momentum
$p^\mu$ with $p^0>0$ and velocity $\dot X^i=p^i/p^0$.
Continue every emitted ray freely. A symmetric stress on the
open time interval is the sum, over segments present at $t$, of

$$
T^{\mu\nu}(t,x)=\frac{p^\mu p^\nu}{p^0}
\delta^{(3)}(x-X(t)).
$$

Against the derivative of a compactly supported test covector,
each segment contributes the endpoint difference of
$p^\nu f_\nu(t,X(t))$. At every junction the incoming and
outgoing sums agree. Thus the distributional divergence vanishes.
The spatial trace integral is $\sum p^0|\dot X|^2$.
Escaping rays must remain in the total or contribute a boundary
flux. This is a possible stress assignment for prescribed paths.
Testing whether the same radiation supplies the recorded electric
work requires the [separate comparison](PLAN.md). The construction
alone gives no calibrated mass, photon identification or
gravitational coupling.

[Kicks.lean](Kicks.lean) checks the finite ray sums, transfer
minimum, attaining construction and midpoint balance. The
distributional argument above uses the stated physical hypotheses.

~~~sh
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/recoil/Kicks.lean)
~~~
