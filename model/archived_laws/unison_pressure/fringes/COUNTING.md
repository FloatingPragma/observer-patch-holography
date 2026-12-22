# Can a hand turn at the rate set by the measured rest reading?

In Unison Pressure a full blink takes longer for a larger
resting packet. Using one hand turn per blink would therefore
give a smaller rest frequency. There is a different local
clock that reverses this dependence. Count the comparisons
made on each transmission. This is a supplied instrument.
The final law remains open.

## 1 · Substrate

### Which counting rules work across the factor pairs?

Let one forward step compare its entry with the opposite
list of length \(b\). Let \(h(b)\) count the turns that this
produces. Use the same rule on return with \(a\) in place
of \(b\). A cycle gives

\[
 Q(a,b)=a h(b)+b h(a).
\]

Here is a restricted uniqueness result. Require the following
for a single rule on all positive integer lengths.

1. The count depends only on the opposite length. It is
   nonnegative, with at most a fixed number of turns per
   opposite entry.
2. One opposite entry gives one turn.
3. The **unwrapped count** per complete cycle stays the same
   under every change of factor pair that preserves the
   interior. This requirement concerns all possible local
   inputs, with sufficient credit for the change.

Then \(h(b)=b\). Indeed, compare \((a,b)\) with \((ab,1)\).
Dividing by \(ab\) and setting \(g(n)=h(n)/n-1\) gives
\(g(ab)=g(a)+g(b)\). Hence \(g(n^k)=k g(n)\).
The two bounds on \(h(n)/n\) make \(g\) bounded above
and below. Thus \(g(n)=0\) for each \(n\). Conversely
one turn per opposite entry gives \(Q=2ab\).

This proof does not infer a unique rule from finite tests.
For example under the total budget 240 a rule can change
just \(h(127)\). In any admissible pair containing 127 the
other entry is at most 113. Primality forces any other
factorization with the same product to retain 127 as an
entry, since a larger multiple of 127 already costs too
much. The only other order exchanges the entries. Thus
that change passes every invariance comparison at this
budget. The unwrapped requirement also has more content
than agreement of a single periodic pointer.

## 2a · Observer measurements and effective quantum fields

### What the two pointer readings predict

Measure the sign against a reference in two quadratures.
Write \(\theta=\pi/6\) for one calibrated free turn and
\(\rho=(3+\sqrt5)/2\). The [probe](probe.py) uses the axial
triplet as reference. A transverse triplet and a doublet
supply the two other directions. In that order the frequency
multipliers are \((1,\rho)\) on the Spindle hand and
\((0,1)\) on the Loom hand. For each multiplier \(r\) a
relative superposition after \(n\) native turns has component
ratio \(\exp(-i r\theta n)\). Projection onto the original
superposition and onto the one with ratio \(-i\) gives
mean signs \(\cos(r\theta n)\) and \(\sin(r\theta n)\).
The two experiments use separate preparations.

In units of one adjacent transmission and one directed
step define \(E=a+b,\ P=a-b\). A positive step gives
\(b\) turns and a negative one \(a\). Hence for either
direction \(s\) the phase increment in radians is

\[
 \delta\phi_s=r\theta(E-sP)/2.
\]

With \(r\ne0\) the sum and difference read a temporal
coefficient \(\omega=r\theta E/2\) and a directional
coefficient \(k=r\theta P/2\). On that measured line,

\[
 \omega^2-k^2=(r\theta/2)^2\,4ab.
\]

The coefficient of time at rest is \(r\theta M/2\)
for \(M=2\sqrt{ab}\). The phase advance of a moving
probe per unit of home duration is instead
\(r\theta\,2ab/(a+b)\). Distinguishing those two rates
matters. Merely measuring a moving frequency cannot give
the stationary frequency. This is a relation between the
two measured changes of phase. It does not show a pole
of a free field or determine a physical action unit.

### What keeps other windings apart?

A sphere of \(H\) homes has \(3H\) tickets in the material
account. Each positive length lies between 1 and \(3H-1\).
For each one step probe enumerate all allowed values,
keeping every one whose four means fall in the recorded
intervals. Form all pairs whose sum fits the budget.

With \(N=131072\) independent signs per quadrature, the
probability of an error larger than \(d\) in one mean
is at most \(2\exp(-Nd^2/2)\) under the ideal detector.
There are at most \(\lfloor H/2\rfloor\) launches and
36 quadrature readings per launch. Put
\(K=36\lfloor H/2\rfloor\) and use

\[
 d=\sqrt{2\log(2K/0.01)/N}+10^{-8}.
\]

The union bound covers each release separately at 99 percent.
The last term is a numerical allowance. This probability
refers to independent draws of the prescribed binary
detectors. A fixed replay is deterministic.

On the first frequency, unequal residues modulo 12 differ
by at least \(2\sin(\pi/12)\) in Euclidean distance.
For equal residues write the difference as \(12j\).
The second frequency gives distance
\(2|\sin(\pi j\rho)|\).
At least one Cartesian component differs by the Euclidean
distance divided by \(\sqrt2\) or more. The finite
enumeration gives minimum maximum component differences of
0.15300 and 0.03616 on Levels 1 and 2. Twice the radii are
below 0.02771 and 0.02919. Thus two lengths cannot both
fit on either test sphere with the Spindle hand. This
separation need not hold on a larger sphere. On Loom every
additional 12 turns repeats both observations exactly.

## 2b · Emergent consensus universe

For a direct cycle with elapsed count \(T=a+b\) and
measured range \(D=|a-b|\), the moving phase advances by

\[
 r\theta\,2ab=(r\theta M/2)\sqrt{T^2-D^2}.
\]

Only when a rest setting is reached does the same packet
calibrate that rate by a stationary cycle. Independent
receipts can determine \(M^2\) without either phase
or time. The comparison uses the [same echo service](../../unison_tally/INFERENCE.md)
as the mechanical experiment. No physical ruler, universal
proper clock or three dimensional propagation follows.
Changing the phase sensor leaves the flight law unchanged.
A coherent response of another body to this phase needs
a further interaction.
