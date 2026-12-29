# Can two wave phases distinguish intervals without a gain calibration?

**Janus Scatter · echo experiment · 2a and 2b.** A follow-up to the [blind survey](RETURN_PLAN.md), specified during the paired runs before reading their calibration or validation panels. The first experiment already inspected broadband responses on other openings. This experiment uses the unaltered sham service on all 2,048 new openings per size. The final law remains open.

Use the inferred reciprocal chart after checking it against the delivered contacts. Compute the incoming opening signs $x$ and each fresh B panel $b_t$ from the sham receipts. Keep the five panels in a hidden permutation, with no dates, gates, sharp payloads or ordering features in the reader. A reader must work separately on each panel. Its five possible answers are zero through four transfers. Do not rank the panel amplitudes or use the fact that the labels are distinct.

## Frequencies

On each ordered slot triple let $R$ be reflection about the mean, $S$ the recovered exchange of ends and $U=SR$. For each eigenvalue $\lambda$ of adjacency in the list below, take the orthogonal projection $P$ onto the span of its home modes replicated on slots and the same vectors exchanged by $S$.

| Homes | Eigenvalues | Expected ranks on slots |
| ---: | --- | --- |
| 20 | 1, 0 | 10, 8 |
| 80 | 1, −1 | 12, 12 |

Predict a rotation with cosine $\lambda/3$ per transfer. Compare with the [two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean). State exactly what measure and unit these modes can identify and what an independent duration would still require.

## Detector and alternatives

For proposed label $s$ against $u\ne s$, in each mode form $c=\max(0,\cos((s-u)\arccos(\lambda/3)))$. Sum $(U^s-cU^u)P$ over the two modes to give $H$. Set $r=\|H\|_F^2$, $Y=b^\top Hx/r$. A null response with the rival phases and separate nonnegative gains on the two modes has mean at most zero. Require independent releases and variance at most $v=1.8/r$ as in the echo bound. The claim covers a fixed wrong count under the same kernel. It need not cover arbitrary noise or mixtures.

Take $z=\max(-1,0.3Y)$ and multiply $(1+z+z^2/2)/(1+0.3^2v/2)$ over releases. Declare $s$ only if it beats **each** alternative by a factor exceeding 4,000. Keep ambiguities. Under a true label, at most 40 false choices across all ten readings need to beat the true label. Test against a common permutation of the inputs independent of the answers as a disconnected control, implemented by exchanging the two equal halves of the opening list. Apply the same decision rule and report any apparent recovery. Do not assign the independent-release error bound to that control.

Use sample means and log factors with unrounded coefficients. Check predictions with a second implementation on non-panel data. Preserve any discrepancy, including at the most attenuated reading.
