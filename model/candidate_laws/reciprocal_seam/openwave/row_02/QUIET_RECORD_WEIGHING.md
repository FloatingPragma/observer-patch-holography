# Inferring energy from quiet seam records

**A calibrated veto based only on local seam clicks recovered the separately recorded energy gaps of tagged one-, two- and four-load preparations.** The four-load estimate was 172.80 chamber units at a mean of 16 tests. A controlled phase comparison gave 171.56. Keeping exactly 16 tests instead raised the apparent energy to 186.13, which the phase comparison excludes. This schedule control distinguishes a measured consequence of the instrument from an arbitrary assignment of Gibbs weights. [Recorded outcomes](quiet-record-weighing.json) · [Executable](quiet_record_weighing.py)

## Source, preparation and measurement

Two Level 13 births connect source–partner offsets 1002002–1014049 and 1014048–1014051. Their compact central tag and the remote upper witness were jointly heralded on 3,284 out of 1,048,576 two-birth trials. The four-cell chamber has 123 seams. The earlier collider preparation transported, projected and tagged material at those ports. The source deposit records independent odd-exchange and sharp-contrast click counts per addressed seam on prepared replicas. The sparse omitted terms have identically zero response for those preparations. The sharp loads take values zero or one here, so their squared difference is itself a binary contrast. [Archived clicks and heralds](compact-lepton-tag.json) · [Finite support and chamber construction](compact_lepton_tag.py)

We assign the candidate preparations equal trial probabilities within each collar, keeping their tags and an untouched reference arm. Every test uses a fresh identically prepared copy. It selects one seam uniformly, then books the odd comparison with probability 1/9 or the sharp comparison with probability 8/9. The sampling probability comes directly from the original counts for that seam. The instrument retains the tag if all its tests are quiet. Its admission process reads neither the source energy totals nor the clock phases. A separate calibration source has one certain click among the 1,107 possible slots. The phase comparison is opened only after the veto trials end. The supplied 8:1 meter calibration is the weight of the particular joined collider instrument.

Let $E_{\rm click}=\sum_e(p_{{\rm odd},e}+8p_{{\rm contrast},e})$. On a tagged copy the single-test click probability is $p=E_{\rm click}/1107$. Conditional on $K=k$ fresh copies, the probability of retaining the tag is $(1-p)^k$. A Poisson number of copies with mean $\lambda$ gives

$$q(E)=\sum_{k\ge0}e^{-\lambda}\frac{\lambda^k}{k!}(1-p)^k=e^{-\lambda p}.$$

For equal label priors, the posterior odds of two retained labels are their quiet probabilities' ratio. Thus $-\log(q_i/q_0)=\beta(E_i-E_0)$ with $\beta=\lambda/1107$. Experimentally we estimated $\beta$ independently as $-\log(q_{\rm unit})$ for the one-click reference with a quiet baseline. Over 8,388,608 reference trials for each schedule, at $\lambda=8$ the measured value was 0.00719879 and at $\lambda=16$ it was 0.01440552. The corresponding predictions are 0.00722674 and 0.01445348. The independently calibrated factor lets the observer express tag-conditional record surprisal in chamber energy units. There is an exact relative-entropy statement here. Let $P_i$ be the distribution of all test records on tag $i$ and let $A$ be the event that every result is quiet. On that event the conditioned record density is multiplied by $1/P_i(A)$. Consequently $D(P_i(\cdot\mid A)\Vert P_i)=-\log P_i(A)$. Subtracting the same divergence for the untargeted reference and dividing by the calibrated $\beta$ gives the measured gap. This divergence compares commissioned record ensembles with and without the quiet condition.

| Prepared tag | Poisson mean 8 | Poisson mean 16 | Held-out phase, exposure 1/64 |
| --- | ---: | ---: | ---: |
| Vacant collar, left compact | 43.19 | 43.19 | 42.61 |
| Vacant collar, right compact | 43.48 | 43.12 | 42.60 |
| Vacant collar, both charged compacts | 86.72 | 86.13 | 85.39 |
| Vacant collar, both neutral witnesses | 86.22 | 86.72 | 85.59 |
| Vacant collar, both compacts and both witnesses | 172.68 | 172.80 | 171.56 |
| Filled upper collar, left compact | 2.99 | 3.03 | 2.96 |
| Filled upper collar, right compact | 2.97 | 3.05 | 3.14 |
| Filled upper collar, both charged compacts | 6.10 | 6.00 | 6.39 |

All entries subtract the untargeted reference **in the same collar**. At both Poisson schedules all eight nontrivial estimates overlapped the phase-comparison intervals at both exposures. These are independent detector draws in a common commissioned simulator. The earlier phase source uses a controlled exposure generated from the same chamber Hamiltonian. A successful comparison checks consistency of independently readable instruments within that law and convention.

At mean 16, 10,873 of 131,051 four-load preparations survived. The simultaneous interval for the inferred 172.80 is [168.68, 177.02] conditional on the supplied empirical seam rates. Including the original seam-count uncertainty expands this to [168.22, 177.48]. The JSON propagates that uncertainty separately through the independent odd and sharp samples. Each archived sharp count enters all eight sharp slots coherently. The corresponding coefficient in the squared error bound is 64. The phase interval is [170.27, 172.86]. Conditional binomial intervals and source bounds share a Bonferroni budget of 0.05 over fewer than 200 bounds.

With a fixed $K=k$ and the independently calibrated one-unit reference, the result instead measures $\log(1-E/1107)/\log(1-1/1107)$. Curvature in this logarithm is visible for the four-load tag. At fixed 16 copies, 8,911 of 130,948 survived, and the measured [181.62, 190.75] interval excludes the held-out phase gap. Doubling the average Poisson exposure preserves the gap after recalibration. Changing the collar changes it substantially at the same charge.

## What the comparison establishes

This is an operational way to obtain cross-sector relative weights from seam measurements. We selected the local meter and the randomized schedule and conditioned on a veto in an ensemble of independent replicas. The consequent surprisal has a finite derivation. A physical temperature would require the screen or a physical reference bath to produce the corresponding stationary odds independently of this booking rule. The scalar entropy of the retained ensemble depends on its preparation prior. No new physical vacuum, rest-frame calibration, equilibrium process or mass in MeV is measured here. The identical energetic readouts for charged and neutral pairs also show why this particular meter cannot identify a lepton species by itself.

From the RER root run

```sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_02/quiet_record_weighing.py
```

The output includes every issued and retained tag count, the number of local replica tests, the independent one-unit reference, held-out phases reconstructed from X/Y clicks and their simultaneous intervals. Use `--out` to write a separate replay file.
