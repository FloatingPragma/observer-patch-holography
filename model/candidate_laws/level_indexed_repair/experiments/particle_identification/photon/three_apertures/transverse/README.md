# Six mouths test a two-polarization explanation

With mouths 2030 and 2019 open, observer 160 received **4 signals in 12 launches**. The other four mouths, opened together, gave 8. Closing all six gave 0. The 4/12 reading was held out of a calibration that predicts **0 or 8** for one fixed set of amplitudes in two complex polarizations of the same detected spatial and temporal mode. The native guide resolves the discrepancy on the counted 1940→2035 flight. [Protocol](PLAN.md) · [Bilateral receipts](books.json.gz)

### What 160 received

Use the six physical shutters 1943, 1992, 2011, 2030, 2019 and 1930 in this order. Every funded trial begins with 1940 paying 2035. The guide selects one of six sectors in either circulation sense before release. Register 2038 has a resident, so both senses reach each shutter. The signal runs freely until one closed shutter catches it or 417 delivers it to 160. The independently funded 167 then pays 160. A miss gives the local book `03` and a hit gives `0403`. Each shutter choice uses the same twelve equally weighted sector-and-sense preparations. Their labels are withheld from the detector.

| Open shutters | Distinct settings | Arrivals per 12 launches, in every setting |
| --- | ---: | ---: |
| None | 1 | 0 |
| Any single mouth | 6 | 2 |
| Any pair, including the held 2030 + 2019 | 15 | 4 |
| Alternating three | 1 | 6 |
| The four complementary to the held pair | 1 | 8 |
| All six | 1 | 12 |

Each of the 300 funded flights follows its independently recorded all-open trajectory up to the first closed shutter or the common final link. Each of the 25 matching no-launch controls gives only the closing payment. These fractions exhaust this finite enrollment. Experimental sampling, shutter leakage, losses, dark counts and changing acceptance require their own error estimates. The guide settings physically reconfigure the routes. They supply no calibrated rotation of optical phase.

### A held interference prediction

Suppose opening a set $S$ of shutters yields $P_S=\|\sum_{i\in S}v_i\|^2$, with fixed $v_i\in\mathbb C^2$ and a fixed detector. This permits arbitrary elliptical polarization, phases and common loss. The singles fix every squared length to $q=1/6$. Each calibrated pair at $2q$ has zero real inner product. Describe the vectors by their four real quadratures. Mouths 0, 1 and 2 then span three orthogonal directions. Each of mouths 3 and 4 is perpendicular to all three. They must be parallel or antiparallel on the remaining real line, hence their held pair must give $4q$ or zero. The measured $2q$ is one third away from both. Even if every normalized real overlap in this calibration has magnitude at most 0.1, the held overlap must have magnitude at least 0.925. The first three vectors have normalized Gram eigenvalues at least $1-2\epsilon$, so each remaining unit vector has squared projection onto their span at most $3\epsilon^2/(1-2\epsilon)$. The orthogonal complement is still only one real dimension.

The six singles and fifteen pairs give the full real Gram matrix $G_{ii}=P_i$, $G_{ij}=(P_{ij}-P_i-P_j)/2$. It is $I_6/6$. All the larger openings independently give the sum of the appropriate entries. A fixed two-polarization tuple contributing incoherently to this Gram gives a positive matrix $H$ of real rank at most four; the other contributions must give $G-H\ge0$. The largest possible trace of $H$ is bounded by the sum of the four largest eigenvalues of $G$, here **2/3 of the summed single-mouth intensity**. The bound is sharp for these pooled Gram assumptions alone. A four-mouth component with four orthogonal real quadratures and a two-mouth component on the remaining mouths reproduce every pooled rate when weighted 2/3 and 1/3. If one also requires a fit separately for every recorded sector, each sector lights only its own mouth in the single-shutter tests. Positivity then permits a fixed pattern with nonzero contribution in any sector to occupy only a single mouth, even with sector-dependent overall intensity. Its share is at most 1/6. Multiplying a surviving mouth amplitude by a phase on its own leaves that sector’s probabilities unchanged.

### A normalized photon and a common passive detector

A separate comparison permits an arbitrary **mixed** normalized one-photon input $\rho$. Its density operator at the mouths must be common to every shutter choice after averaging over the same preparations. Let $P_i$ now denote mutually orthogonal input projectors for the six shutters, of any ranks. Opening only mouth $i$ implements $P_i$. Assume a common passive linear transfer $T$ from the open input into **all** counted output states. The detector effect $K=T^\dagger T$ is a positive contraction with rank at most the dimension $d$ of that accepted output. Set

$$
s_i=\mathrm{Tr}(K P_i\rho P_i),\qquad
w_i=\mathrm{Tr}(P_i\rho),\qquad t_i=\mathrm{Tr}(P_i K P_i).
$$

On mouth $i$, positivity gives $s_i\le w_i t_i$. Orthogonality gives $\sum_i w_i\le1$ and $\sum_i t_i\le\mathrm{Tr}(K)\le d$. Cauchy–Schwarz now gives

$$
\left(\sum_i\sqrt{s_i}\right)^2\le d.
$$

Here $s_i=1/6$ for all six, so **$d\ge6$**. With $d\le2$ at least one singleton would be at most $1/18$; all six exceed this by $1/9$. The conclusion still holds against $d\le2$ if all six lower confidence bounds exceed $1/18$. Use probabilities per enrolled launch, including losses. Renormalizing among hits can invalidate the test. The proof requires the operational projector action, common calibrated response, common incident ensemble and one-photon normalization. Its conclusion applies to the complete accepted space, including distinguishable times, environmental records or channel labels in a dilation. A single visible click or one common last link can collect several such modes.

For example, one photon in a coherent equal superposition across six orthogonal path modes, all with the **same polarization**, gives every pooled count if the common detector accepts the six paths inclusively and preserves their distinguishability somewhere. A mixture of the six paths also does so. The native per-sector records directly show which routed signal reached the selected mouth. To measure transverse polarization on this flight requires a calibrated preparation and readout acting on the same propagated field, with a phase-sensitive comparison and a bound on other accepted modes. This test excludes the fixed two-component account under the stated assumptions and identifies how much distinguishing information an inclusive detector could still accept.

### Replay and provenance

Run `python3 -IBS read.py` to check the 325 trials and exact bounds. Run `python3 -IB acquire.py` for native replay on collars 15 and 16. The [original angular books](../../angular_aperture/README.md) supply the closed, open, alternating and three diametrically opposed pair settings. This supplement includes the other 19 settings. Twelve originally unblocked comparison shots with mouths 2 and 4 open were reused from the earlier three-aperture work. Native replay reacquires those twelve directly from the published angular guide as well. The supplementary tests and reader need only this folder and the published angular experiment.
