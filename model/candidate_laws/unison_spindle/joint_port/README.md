# Can a clock hide extra turns during a charged crossing?

**Yes for separate pulses. The answer changes if the first
pulse and the clock act together for the entire turn.** In that
experiment observers 0 and 319 receive 15,023 charged signs after
one turn from preparation. They limit a common nonnegative turn
to 0.4962–0.5810 radians per active write. The calculation covers
arbitrarily fast rotations. It tests a change to the apparatus.
Ordinary Spindle retains its ambiguity.

[Design before the new runs](DESIGN.md) · [Instrument](apparatus.py)
· [Manifest](manifest.json) · [Results](signs.json)
· [Reversed experiment](control.json) · [Independent checks](test_joint.py)

## 1 · What is changed?

Keep the [travelling hand](../return_clock/README.md) with a sharp
reset at homes with even ballots and a weak read elsewhere. Let
\(G\) be the [Spindle generator](../law.py), \(H\) the first port
generator seen by the incoming hand and \(z\) the oriented difference
of the two opening readings divided by \(\sqrt{12}\). Compare

\[
 U_{\rm together}=\exp(i(zH-xG)),\qquad
 U_{\rm separate}=\exp(izH)\exp(-ixG).
\]

Both use the same settings, signs and delivery. The forward
experiment sets \(x=\pi/6\) and \(\rho=(3+\sqrt5)/2\) as in
Spindle. Only the first pulse at each active write changes.
In the service, just before that pulse acts, apply its inverse
times the joint operation. The ordinary first pulse cancels the
inverse. A pulse which mixes the clock levels can then reveal how
far the clock turned while they were coupled.

## 2a · What reaches the two receivers?

The [Collider](https://github.com/muellerberndt/large-defect-collider)
settled 64 new L2 preparations, 202093 through 265093 by thousands.
Across 4,664 active writes the repair records, electric and loop
measurements and sign locations agree with ordinary Spindle on
each preparation. Count each receiver pair's matching record once.
The two receivers check their own deliveries at settlement.
A comparison across preparations uses many separate experiments.

Use local labels up through 36, including 19 histories which stop
earlier. The [reader](signals.py) selects signs from the contacts
and ballots alone. Start at initialization or a sharp reset on the
previous write. Follow all exchanges within one write. For the
charged sample require a surviving excess or vacancy and exclude
meetings of equal nonzero charges. The inclusive sample keeps the
other signs too. Each incoming preparation can have only one end.
The retained signs are independent given the non-hand records under
the declared sampling law. No hand sign feeds back into the settings.

| One turn from preparation | Charged | Inclusive |
|---|---:|---:|
| Signs | 15,023 | 32,296 |
| Sharp reads | 7,486 | 16,576 |
| Plus observed | 5,130 | 11,049 |
| Plus expected at the programmed turn | 5,125.4 | 11,064.4 |
| Log test against every joint turn at least \(2\pi\) | 47.10 | 121.26 |
| Log test against separate operations with two free phases | 6.03 | 15.59 |
| Common turn retained, nominal numerator | 0.4962–0.5810 | 0.5058–0.5615 |
| Finite branch retained, grid mixture numerator | 0.4870–0.5914 | 0.4993–0.5680 |

Each stated test uses a cutoff of \(\log(1000)=6.908\) rounded.
**The charged sample leaves separate operations in contention.**
Adding other readings resolves this ordering comparison for a common
instrument. The inclusive set overlaps the primary set.

The [complete sequence](prefix.py) uses the declared rates in both
arms. Predict each sign before conditioning on it. Carry the normalized
weak branch forward and reset after every sharp sign. On 104,372 signs
the joint operation wins by 131.79 in log score. As a retrospective
[control](control.py), reverse the forecast on 64 earlier settlements
with the same weak instrument and separate operations. On 106,002
signs the separate operation wins by 120.50. Its one-turn log scores
are 5.98 on 15,437 charged signs and 9.60 on 32,808 inclusive signs.
These comparisons use the same strength in both arms. The reference
law resets at every active detection.

## How can finitely many readings exclude an infinite range?

### Remove the rapid phases

In the triplet let \(n=N_1\) be the fixed axis of \(G\). For the two
noncommuting first ports the triplet projector \(P\) has
\(n^\dagger P n=2/5\). Set \(k=2\sqrt6/5\) and
\(v=2(Pn-2n/5)/k\). In the \(n,v\) plane the joint generator is

\[
 \begin{pmatrix}2z/5&kz/2\\kz/2&3z/5-x\end{pmatrix}.
\]

The remaining triplet direction has eigenvalue \(-x\). The clock acts
as \(\rho I\) in the doublet. Port 1 commutes and uses the ordinary
pulse. For \(x\ge 2\pi\) put \(u=1/x\), \(t=1-zu/5\),
\(s=kzu\) and \(D=\sqrt{t^2+s^2}\ge k\). The two projectors are
\((I\pm [[t,s],[s,-t]]/D)/2\). Put
\(r=z(zu-2/5)/(1+D)\), the continuous extension of \((D-1)/u\).
Their phases are \(e^{i(z+r)/2}\) and \(e^{-ix}e^{i(z-r)/2}\).

Thus the amplitude after all later contacts has the form
\(a(u)+b(u)Z+cW\) for \(Z=e^{-ix}\), \(W=e^{-i\rho x}\).
Free both phases independently on the unit circle, common to all
readings. Include \(u=0\) in the interval through \(1/(2\pi)\).
This enlarges the alternative. The [same test](support.py) with
constant coefficients covers the separate ordering. A sign has plus
probability \((1-\eta)/2+\eta|a+bZ+cW|^2\), with \(\eta=1\)
or \(1/3\).

### Bound every phase and inverse rate

Before using the signs choose forecast probabilities \(p_i\) at the
declared turn and comparison probabilities \(q_i\) strictly inside
the unit interval. The optimizer uses settings alone. Its accuracy
affects power. For a true plus probability \(r_i\) the expected
ratio of the forecasts for the observed sign is exactly
\(1+g_i(r_i-q_i)\), with \(g_i=(p_i-q_i)/(q_i(1-q_i))\).
Independence and \(1+y\le e^y\) bound the expected product by
\(\exp(\sum_i g_i(r_i-q_i))\). Subtract an upper bound on this
exponent from the observed log ratio. The resulting exponential
has expectation at most one. Linearity also covers a common mixing
law with independent draws per sign. A setting-dependent mixture
would require a different bound.

At each inverse rate the sum depends on the phases through
\(\Re(SZ+(T+U\bar Z)W)\). Maximize over \(W\) by taking a modulus.
Check 2,048 equally spaced values of \(Z\) and 32 subdivisions in
\(u\). Interpolate **before** maximizing, holding \(W\) fixed. For
a phase on a projector the second derivative of the probability in
the phase is bounded by \(\eta/2\), since it is a single sinusoid
of range at most \(\eta\). With \(L=|z|\) the polar angle of
\((t,s)\) has derivative \(kz/D^2\) and second derivative bounded by
\(2L^2/k^2\). The projector derivative norms are therefore at most
\(L/(2k)\) and \(3L^2/(2k^2)\). Integrating \(D'(au)\) over
\(0\le a\le1\) gives \(r\), so
\(|r'|\le L^2/(2k)\) and \(|r''|\le L^3/k^2\).

The product rule bounds the two unitary derivatives by
\(V=L/k+L^2/(4k)\) and
\(A=3(L/k)^2+L^3/k^2+L^4/(16k^2)\).
Writing the effect as \((I+\eta(2P_{\rm read}-I))/2\) bounds the
probability's second derivative by \(\eta(V^2+A)\). Add each
curvature bound times half the squared half-step, weight by
\(|g_i|\) and include \(10^{-6}\) absolute numerical allowance per
probability. The charged fast comparison subtracts 0.0059 for the
sampled maximum and 0.0786 for the allowances, rounded up.

### Check the remaining interval

For \(0\le x\le2\pi\), centre \(G\) by subtracting \(\rho I/2\).
This only changes a global phase. Differentiating the exponential
under the integral bounds its first two derivative norms by
\(\rho/2,\rho^2/4\). Thus either outcome probability has second
derivative bounded by \(\rho^2/2\). On a subinterval of width \(h\)
add \(\rho^2 h^2/16+10^{-6}\) to the endpoint chord. Bound the
logarithm by its tangent at the padded midpoint. The **sum** of
tangents takes its maximum at an endpoint. [Bisect](interval.py)
14 times and keep every interval whose ceiling remains compatible.
The second numerator averages whole likelihoods on a fixed grid of
128 angles. The unbounded test uses the nominal numerator.

These are individual tests at risk 0.001 under the stated instrument,
sampling law and error allowances. For a fixed true turn, exclusion
uses the test covering that turn. There is no simultaneous guarantee
over separate scientific claims. No numerical claim needs a fitted
maximum likelihood solution.

## 2a · Does the rate change in the records a late observer receives?

Reopen the [three local windows](../clock_drift/README.md) on the
same preparations. This is a retrospective check. Keep all 51
settlements with opening 31, required by the last electric
measurement. Let each window have its own common rate. Measure the
electric coefficient independently from the transfer words, opening
means, closings and loop quadratures. Only the opening differences
and transfer records enter the hand predictions. Matching local
labels across preparations tests repeatability of a protocol.
Neither receiver needs to live through the initial repairs.

[Calculation](windows.py) · [Measurements and inclusion list](windows.json)

| Local labels | Charged signs | Fast log test | Retained turn | Electric coefficient |
|---|---:|---:|---:|---:|
| 1–10 | 6,113 | 15.95 | 0.4801–0.5979 | 0.3187–0.3388 |
| 11–20 | 3,024 | 7.42 | 0.4686–0.6800 | 0.3173–0.3421 |
| 21–30 | 2,297 | 8.25 | 0.3405–0.6029 | 0.3154–0.3446 |

Use the nominal numerator throughout. The middle charged comparison
only narrowly clears the individual cutoff. For the six charged and
inclusive turn covers and three field intervals the union bound is
0.009 under the fixed tests. It excludes any allowance for selecting
this follow-up. At the programmed kick the three joint tests of
position and direction have tail areas 0.45, 0.75 and 0.71 on
the chosen survey. Other spatial structure can escape these tests.

Divide the hand turn by the field coefficient. The final ratio over
the first lies in 0.5268–1.3480 for the charged sample and
0.6118–1.2679 for the inclusive sample. Both second-difference
intervals contain zero. These are outer bounds on instrument
comparisons. The [calibration argument](../clock_drift/ClockDrift.lean)
shows why the readings alone leave the evolution of distances open.

## 2b · Can the clock hide a wait?

Yes. Permit an unknown free interval **before** the joint operation.
Add \(2\pi m\) to the total advance, keeping the coupled part fixed.
The extra unitary is identity on the triplet and \(e^{-2\pi i m\rho}\)
on the doublet. For Fibonacci denominators \(m\) this approaches
identity as \(m\) grows. Any fixed finite sequence of these
experiments then has a distribution arbitrarily close to the original
one. The difference in probability of any event is at most the sum
of the operator discrepancies, by inserting one change at a time
and retaining all measurement branches. The [test](test_joint.py)
compares both cases at 832,040 extra turns.

The measured bound concerns rotation during a declared coupling.
A proper-time claim would require a calibrated relation to another
instrument over the same events. Nothing here identifies an electron,
fixes its energy or requires a cosmological clock.

## Reproduce

Use the repository dependencies and set `LDC` to a clean Collider
checkout at `1510d6f5e11f963990f80451bf813f30eab4ccac`.
OPH supplies the instrument. The Collider runs the repair kernel
and checks delivery. Use new output directories.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.joint_port.apparatus" temp/joint "$LDC" --fresh
python -B -m "$p.joint_port.read" temp/joint --fresh --verify
python -B -m "$p.joint_port.windows" temp/joint
python -B -m "$p.return_clock.apparatus" temp/first "$LDC" --fresh
python -B -m "$p.return_clock.apparatus" temp/repeat "$LDC" --repeat
python -B -m "$p.joint_port.control" temp/first temp/repeat
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/joint_port
~~~

The new manifest SHA-256 is
`ef344837e00ff11db4fbde6702c4741d5bf1d89d83239327e5ab3b71bb98ae08`.
Each entry binds the preparation, active count, files and receipts at
0 and 319. The control checks the two earlier manifests byte for byte.
These hashes refer to Windows with NumPy 2.3.5. Rebuilding floating
arrays on another platform can change hashes. Keep the replay files.

The [audit](../return_clock/audit.py) checks every array against
independent repair and compares reconstructed pulses and links to the
generator. The largest discrepancy on the new sample is below
\(2.08\,10^{-10}\) in Frobenius norm. Accumulate two such operator
bounds per layer using the worst discrepancy at each write and add
\(10^{-10}\) per write for numerical slack. A sharp reset clears the
bound. Normalizing a weak branch multiplies the bound by at most
\(\sqrt2\), the ratio of extreme singular values. This follows by
expanding the squared distance between the two normalized vectors.
The largest resulting radius at a read is below \(3.72\,10^{-7}\)
on the new sample and \(2.78\,10^{-7}\) on the control. These are
floating-point checks. The independent forecasts also compare
scaling and squaring against the two-level calculation.
