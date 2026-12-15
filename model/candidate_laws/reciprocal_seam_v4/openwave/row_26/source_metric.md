# Can the source comparison itself define a spatial ruler?

**On the registered contacts it defines three independent directions and a shrinking small boundary at one stop.** The result is about how a launch can be distinguished by terminal records. A separate test of whether it measures one physical geometry across probes [fails](matched_gains.md).

[Launch calibration](spot_counts.md) · [Predicted frequencies and stops](source_metric.json) · [Calculation](source_metric.py) · [Independent immersion](test_source_metric.py) · [Lean identities](SourceReveal.lean) · [Error bounds](source_bounds.md)

## 2a · Two ways to obtain the same metric

On the [nine-holder release](spot_metric.md) write P for the terminal probabilities, d for a spatial launch differential and \(u_i=\partial_s\log P_i\) for the response to the calibrated GH source s. The probabilities are positive near the reference launch at cut 12 and affine in s. A single record has one outcome i. From two calibrated source frequencies the observers can form

\[
 g=\sum_i P_i\,du_i\,du_i^T .
\]

* **Vary the launch and keep the source question fixed.** Compare the information about s before and after identifying the two nearby launch settings as one. The [loss per squared half-separation](six_reports.md) tends to g in that direction. This uses the terminal distributions without any disclosure of an individual trial's source choice.
* **Vary the source and keep the launch question fixed.** Choose \(s\pm h\) with equal probability. After the terminal records are complete, disclose the source choice. With \(F(s)=\sum_i dP_i\,dP_i^T/P_i\), the added spatial information per squared half-separation is
\[
 g_h=\frac{\tfrac12(F(s+h)+F(s-h))-F(s)}{h^2}
     =\sum_i\frac{P_i}{1-h^2u_i^2}\,du_i\,du_i^T .
\]
  The conditional plus probability is \((1+hu_i)/2\). The identity follows directly from that Bernoulli comparison, or from `SourceReveal.reveal` applied in each direction. Thus \(g=\tfrac12 F''(s)\). It is determined by the calibrated family P. A changing choice of disclosure can [answer a different question](source_arms.md).

## First regular stop

For each fixed marker and j with separate terminal reports, the [rank proof](first_rank.md) gives zero through cut 8, two at cuts 9–11 and three at 12. The first return uses only two complex input amplitudes. Their ratio carries two real directions. A third input becomes available at the CD contact just before cut 12. Merging a sensitive and a blind position can produce an earlier third direction while losing source information. Keeping [all source information](six_reports.md) prevents that ambiguity at cut 12.

For curvature, \(g_h=\sum_i P_i\,d\theta_i^2\) with \(\theta_i=\arcsin(hu_i)/h\) and \(\theta_i=u_i\) at zero. For each outcome use the three coordinates \(\sqrt{P_i}(\cos\theta_i,\sin\theta_i,1)\) with signs (+,+,−). The radial terms cancel. The induced positive metric is exactly \(g_h\), and the signed Gauss contraction checks the direct calculation independently. These auxiliary signs have no spacetime interpretation.

| Marker, initial GH flux | R at 12 | R′ at 12 | Fixed-volume area slope / ρ⁴ in the small-ball limit | R′ at 16 |
|---|---:|---:|---:|---:|
| Upper, 0 | 1900.95 | 497.11 | −208.23 | −260.63 |
| Upper, 6 | 2659.57 | 1300.46 | −544.73 | −278.29 |
| Lower, 0 | −204.47 | 4278.06 | −1791.99 | −26.21 |
| Lower, 3 | 1487.47 | 5150.16 | −2157.30 | −94.97 |

Primes differentiate in s at 1/3 and h=0. The signs at 12 also hold at four additional launch positions and at the centre with h=1/24 or 1/12. For h=1/12 the upper arm reaches the lottery endpoint. Read its derivative from below. These are calculated probabilities, with [sufficient precision bounds](source_bounds.md) for the central limiting metric. The later sign reversal and [ordinary position comparison](spot_metric.md) are important controls. All preparation settings, electric backgrounds, detector options and stops were explored on the same law.

## 2b · Why the sign alone cannot identify gravity

A boundary could balance the GH logical entropy only if its **physical** slope on the same region equals \(−\ln 2/\eta\) at independently fixed area coefficient η. The table gives a coefficient for arbitrarily small balls of a metric on launches. There is no identified GH ball or fixed physical radius for this comparison. The entropy of a fixed pair also cannot be assigned unchanged to every smaller ball. A common metric would have to reproduce the directional responses in calibrated units. The [fractional changes](matched_gains.md) conflict even allowing isotropic unit drift, separate fixed frames and different smooth source graduations. The [exchange sign](source_sign.md) and [every fixed report](all_labels.md) of either binary source also fail the common shape test. The obstruction concerns these readers and preparations. It leaves the physical [volume-matched theorem route](short_proof.md) open.
