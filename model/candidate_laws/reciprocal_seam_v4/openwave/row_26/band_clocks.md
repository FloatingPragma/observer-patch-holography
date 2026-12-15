# A finite band on the observers' own clocks

**Use two tagged radial pulses per station, one endpoint and an average over interior stations.** On a stationary spherical band this determines the mean inward change without a clock at infinity, a common origin, infinitely close station pairs or a conversion of record count into four-volume. At finite resolution report the uncertainty of the average. A single band is a mean, not a pointwise law.

[Calculation](band_clocks.py) · [Comparison metrics](band_clocks.json) · [Checks](test_band_clocks.py) · [Local version for changing geometry](clock_balance.md) · [Registered timing](../row_27/paired_returns.md)

## 2a · The output to keep

X stays at independently surveyed areal radius u. Compare first a blank and then a matched source. On repeat copies use Y at x, up to the endpoint v. Y immediately returns both tags. Each observer writes its local marks and identifies the tags. Keep X's send spacing L, Y's reception spacing M, X's mean half trip T and X's return spacing as a stationarity check. Include any waits and measure the actual turnaround. Timing repeated copies cannot recover a sub-tick duration from a deterministic integer without a justified refinement or additional instrument.

Let δ denote the first change per drive. Define
\[
 z(x)=\delta\log(M/L),\qquad
 b(x)=(\operatorname{atanh} x-\operatorname{atanh} u)\,\delta\log T(x).
\]
The supplied unit de Sitter blank fixes the factor multiplying the fractional change. A different fixed multiplier for each local clock cancels across the matched arms. A drift under the drive would not. A fixed additive delay must be removed before taking a ratio. With the half trip already in X's proper units, one may instead use \(b=\delta T/\sqrt{1-u^2}\). Then delays constant in those units drop out.

A relay reports \(f(x)=2x z(x)-(1-3x^2)b(x)\). Average uniformly in x using surveyed stations or randomized repetitions with a known sampling law. X combines this one mean with the endpoint record,

\[
 Q=(1-v^2)[z(v)+2v b(v)]+2(v-u)\langle f\rangle,\qquad
 \boxed{\bar D=Q/(1/u-1/v).}
\]

This is a compact output of the clocks. It should equal the independently predicted GE if the inverse square holds. No value of E, G or entropy is used to compute it.

## 2b · Why it works

Assume the same interpretation of clocks, radial light and free release as in the [local argument](clock_balance.md), stationary over the trip. Write \(q^2=1-x^2,\ \nu=\delta\log N,\ w=-\delta F/(2q^2)\). Since \(M/L=N(x)/N(u)\) in calibrated units and \(T=N(u)\int_u^x dr/(N\sqrt F)\),
\[
 z=\nu(x)-\nu(u),\qquad b'=(w-z)/q^2,\qquad b(u)=z(u)=0.
\]
The [release identity](ClockBalance.lean) gives \(D/x^2=q^2 z'+2xw\). Substitution followed by integration by parts gives exactly \(Q=\int_u^v D(x)x^{-2}dx\). This derivation uses calculus on the proposed geometry. The measured data need no spatial derivative. The observer comparison also replaces the [weighted event count](release_count.md), since \(x(M/L)^2dT=x N(x)\,dx/[N(u)\sqrt F]\).

For v≤1/2, uniform absolute errors \(e_z,e_b\) in the two reconstructed responses and additional error \(e_f\) on the mean contribute at most
\[
 (1-v^2)(e_z+2ve_b)+2(v-u)[2v e_z+(1-3u^2)e_b+e_f]
\]
to Q, with exact radii. For a midpoint survey with step h, \(e_f\le h^2\sup|f''|/24\) if the bound is independently available. Include sampling, finite drive and clock errors. Arbitrary unresolved variations between stations cannot be excluded by a finite table.

## Timing, controls and scope

At the four adjoining bands in the receipt the longest blank double trip plus .01 reference separation takes .26132 or less in the comparison chart, inside the [.28 window](incoming.md). Use independently matched releases. These durations only check support in the supplied field. Test that the actual light, marker widths and margins fit before applying this to a source.

The 256-station controls recover normalized means +1, −1 and 0 within .000002. Changing \(\nu=w=x-u\) preserves each sender half trip exactly to first order, yet gives a nonzero mean identified by Y. The [actual H–P protocol](../row_27/paired_returns.md) resolves successive local entries and a mirror wait. Its stopped handoff supplies no driven propagation change. Use a common evolving source and independent proper radii.

A [single vanishing curvature component](one_ricci.md) across the stationary domain suffices to extend one mean. One weak sign and matching normalized means on two separated bands also suffice. Otherwise compare [all prefixes](prefix_test.md) or give a regularity bound. Two successful isolated averages alone leave other profiles possible.
