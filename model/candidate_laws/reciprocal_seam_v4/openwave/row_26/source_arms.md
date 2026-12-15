# Same arrivals, different source labels

**A label assigned after reception can reverse the inferred response if its meaning changes with the source setting.** The direct [six-report comparison](six_reports.md) avoids this ambiguity by using the calibrated terminal family alone. Two fixed instruments give a separate control.

[Calculation](source_arms.py) · [Results](source_arms.json) · [Explicit joint probabilities](test_source_arms.py) · [Lean derivative](SourceReveal.lean)

## 2a · Keep the physical trials unchanged

Use [the nine terminal reports at cut 12](source_metric.md). Let \(t=s-1/3\), let P be the reference arrival distribution, and let Q be its derivative. The unlabelled distribution is \(P+tQ\). G,H recorded whether their preparation used different colour names, W=1, with probability \(w=2/3+4t\). For h=1/24, compare several disclosures given after the arrivals. With protocol a the two reported groups have

\[
 \lambda_\pm=\tfrac12(1\pm at/h), \qquad
 s_\pm=1/3+(1-a)t\pm h .
\]

They give exactly the same mixture for all sufficiently small t. To obtain these groups from the actual W, set \(w_+=4s_+-2/3\). Give the plus label with probability \(\lambda_+w_+/w\) on different-name reports and \(\lambda_+(1-w_+)/(1-w)\) on same-name reports. Toss this coin independently of the arrival given W. Both probabilities are admissible near t=0. At zero they are 5/8 and 1/4 whatever a. No release changes and all of the joint tables agree at this reference.

For \(u_i=Q_i/P_i\) at zero, direct subtraction of the two spatial Fisher readings gives the added metric divided by \(h^2\),

\[
 g_a(t)=\sum_i P_i\,du_i\,du_i^T
 \frac{1-(at/h)^2}{(1+tu_i)[(1+(1-a)tu_i)^2-h^2u_i^2]} .
\]

Differentiate first at zero. The derivative of each scalar factor is \(u_i(2a-3+h^2u_i^2)/(1-h^2u_i^2)^2\). In the small-h limit this multiplies the balanced derivative by \(1-2a/3\), including for the scalar curvature slope by linearity of the first variation at a common regular metric. The [checked derivative and extension](SourceReveal.lean) concern the scalar factor. The admissible t interval can shrink with h. This order of limits matters.

| Marker, initial GH | Shift both equally, a=0 | Reweight only, a=1 | Shift back while reweighting, a=2 |
|---|---:|---:|---:|
| Upper, 0 | +496.75 | +164.71 | −167.33 |
| Upper, 6 | +1299.89 | +432.40 | −435.10 |
| Lower, 0 | +4280.15 | +1425.32 | −1429.52 |
| Lower, 3 | +5150.61 | +1715.29 | −1720.04 |

The entries are curvature slopes at h=1/24. These protocols change the reporting kernel with t. They cannot reverse the derivative of the **specified** label-free metric \(F''(s)/2\). A practical check is to record the conditional plus frequencies separately on W=0 and W=1 and test their stability across the drive.

## Two fixed instruments

Keep the actual reporting probabilities fixed instead. Disclose W directly, or give a noisy label with probabilities 1/4 and 5/8. If these two rates are b and c, respectively, the posterior plus probability at i is

\[
 f_i=b+(c-b)w+\frac{(c-b)w(1-w)}4\,\frac{Q_i}{P_i+tQ_i}.
\]

Use the conditional Bernoulli metric \(\sum_i (P_i+tQ_i)df_i\,df_i^T/[f_i(1-f_i)]\). Divide by the reference variance of the conditional source means, 1/72 for W or 1/576 for the noisy disclosure. For the lower tag at zero GH flux the slopes are −497.33 and +1469.67. The [fixed label calculation](fixed_label.md) checks the signs independently. Dividing by each new variance instead changes the slopes and makes both positive. The [exchange sign at launch](source_sign.md) can be recorded directly by G and H and also distinguishes those conventions.

**2b · Scope.** Changing the information that a reader receives can change the geometry of its estimates. These signs alone establish no expansion or contraction of physical space. To compare probes even when length units drift, use the [ratio of directional changes](matched_gains.md).
