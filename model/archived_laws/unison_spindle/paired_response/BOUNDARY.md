# Can an observer measure a response across a whole boundary?

**Yes in the two modified instruments.** A small change of the closing meter affects how much load a region receives on the following round. Only the paired controller also responds to the opening mean. Neither effect was detectable under the original Unison Spindle and Loom rules. The readout is in meter units and the final law remains open.

[Plan](PLAN.md#follow-up--boundary-response-to-weak-changes-in-the-meters) · [Reader](boundary.py) · [Tests](test_paired.py) · [Spindle receipts](spindle.jsonl) · [Loom receipts](../../unison_loom/paired_transport/loom.jsonl) · [Replay](README.md#replay)

## 1 · Substrate

Use twelve new level 2 preparations with seeds $281002+1000k$ for $0\le k<12$. Cross the two hands with three allocation rules. This gives 72 complete settlements. The manifest SHA-256 is `7b7ccf99df57da7b5769d3537011f75b45be782429a72642db62f54eccedd98e`. The original rule ignores both meters when allocating the spare load. The [sign instrument](../electric_response/README.md) uses the sign of the preceding close. The [paired instrument](README.md) uses that close and the preceding transported opening. Keep the unforced, noisy preparations in all three cases.

Let $D$ put a positive sign at the lower end of each seam and a negative sign at the other. The reported gain $f_t$ at the lower address gives the change $\delta_t=Df_t$ at all homes. The total change from preparation up to the opening of write $t$ is $q_t$, so $q_{t+1}=q_t+\delta_t$. The index labels matching entries. It does not measure duration.

## 2a · A weak intervention from three readings

A region is a home, or that home and its three neighbours. Each row of $H$ indicates one region. $K=HD$ keeps its boundary with inward signs. The next net transfer is $I=H\delta_{t+1}=Kf_{t+1}$. The reader checks the equality both ways. It includes all subsequent choices within that write, even if they undo an earlier transfer.

The [central balance](../../unison_loom/BALANCE.md) cancels loop terms at a home. It gives three observable residuals from the opening mean $O$ and closing meter $C$,

$$
r_O=KO_t-Hq_t,\quad
r_C=KC_t-Hq_{t+1},\quad
r_F=KO_{t+1}-Hq_{t+1}.
$$

Each equals $K\epsilon$ for its own vector of independent Gaussian errors of variance three. This uses the zero initial central field, opposite reports and cancellation of the loop terms. Feedback changes the two opening readings oppositely. Their mean noise stays independent of the difference noise. In particular $r_O$ also equals the residual from the transported opening $X$ at the close, since $K B=0$.

**What does a correlation measure?** For one region with row $k$ imagine shifting one meter's vector of reports by $a k^T$ before the controller uses it. For the opening, change both readings equally. Keep the comparator difference and all other independent inputs fixed in law. Average over fresh errors. Differentiating the Gaussian density at zero gives
$$
\left.\frac{d}{da}\mathbb E_a[I_i]\right|_{a=0}
=\mathbb E_0[I_i\, k\epsilon/3].
$$
The current is bounded, so the Gaussian derivative is integrable even for a discontinuous controller. This holds separately at each eligible pair of writes conditional on the past before the noise in question. Eligibility requires consent still to be pending after $t$. That depends on the allocations at $t$, independent of the fresh opening mean and closing errors. For the following opening, allocation uses the difference alone so its derivative vanishes.

Thus $S=-\sum_t I^T r/3$ estimates the sum of opposing responses to separate regional changes. The test uses no unobserved trajectory or duplicate with matching noise. It measures the effect of a change in **reports** over one subsequent round. A sustained external electric field is a different intervention.

**Uncertainty.** Test the null that the next net transfers ignore that fresh noise vector given the earlier history and the other independent inputs. Under this null each score increment is centred normal given its weights, with variance $\|K^T I\|^2/3$. Condition on the inputs that fix $I$ before revealing this noise. This order works successively for each meter's test. The next opening mean can wait until after that allocation. Use the complete vector to account for overlapping regions. With $V$ the sum of these variances, integrating $\exp(\lambda S-\lambda^2V/2)$ over standard normal $\lambda$ gives log evidence
$$
L=\tfrac12\left(S^2/(1+V)-\log(1+V)\right).
$$
The nonnegative martingale bound gives nominal risk at most 0.001 per independence test at $L>\log(1000)$, including stopping at consent. The test can reject independence. It supplies no confidence interval for the size of a nonlinear effect. A small score leaves alternatives tied.

| Allocation | Region | Region readings | Opening $L$ | Close $L$ | Following opening $L$ |
|---|---|---:|---:|---:|---:|
| Original | Home | 699,200 | −4.35 | −5.08 | −4.72 |
| Original | Four homes | 699,200 | −5.84 | −5.31 | −5.07 |
| Sign | Home | 451,520 | −4.69 | 240.04 | −5.07 |
| Sign | Four homes | 451,520 | −5.99 | 253.54 | −5.98 |
| Pair | Home | 214,080 | 27.83 | 41.02 | −4.93 |
| Pair | Four homes | 214,080 | 33.11 | 45.76 | −5.71 |

All six detections have positive $S$. For the paired instrument the opening and closing scores per boundary edge per eligible write are 0.00175 and 0.00207 for single homes, 0.00245 and 0.00281 for groups of four. These descriptive ratios depend on which marks survived and on the random duration of the record. The readings include overlapping regions. The counts are not independent trial counts.

## 2b · What the receivers can distinguish

Receivers 0 and 319 agree on the active histories. Matched Spindle and Loom hands have identical load and meter records. Count the response once. In the paired trials the receivers can also forecast the **next opening contrast** after a move. Its variance is three and its mean is $-\tanh(C/3+X/v)$. The alternative drops just the previous gain $f$ from $X$. Score the fresh Gaussian contrast before looking at the next allocation. Include even totals and meetings with other marks.

| Previous move | Forecasts | Log likelihood ratio for keeping the gain |
|---|---:|---:|
| Vacancy | 5,239 | 37.43 |
| Double | 9,278 | 75.40 |

Under the specific rival the product likelihood ratio has expectation at most one at stopping. The same threshold gives a union bound of 0.020 over these two and the 18 regional tests under the supplied noise model. The [earlier undisturbed return comparison](README.md) remains unresolved using the winner alone. This new measurement uses more occasions and a reading with more than two outcomes.

### What would connect this to the OPH area?

The [proposed equation](../../../../extra/fine_structure_constant_derivation.tex#L605-L629) is $P=\varphi+\sqrt{\pi}/A_{\rm calc}(P)$. The test above establishes a way to read a local response across a closed cut. There is a specific obstruction to using the earlier circulation pulse as the calibration. Any perturbation $j$ of the field at fixed reported charge must obey $Dj=0$. Hence $k j=0$ for every region. If a linear transfer response $M$ is probed only by such pulses and read only through cuts, $KMj$ and $K(M+c\,\mathrm{Id})j$ are identical for every $c$. Even perfect data of that form cannot fix the local scalar part. Individual seam readings or a measured change in source can break this ambiguity.

The noise comparison probes a change along $k^T$ in the reports. For a nonempty cut $k k^T>0$, so this is outside the allowed field changes at fixed charge. To turn the result into an electric calibration requires an independently measured source, its charge unit, and a comparison of the induced current with the imposed influence at increasing distances and durations. Both area readings must refer to the same cell. The records here fix no value of $P$, physical clock rate or rest mass.
