# Does the entropy drop fix the sign of a meter reading?

## Experimental comparison

Use the four deposited native Level 1 histories and the work meter of seam 1–3. Fix the identity of the meter, the reference, the law and each word's preparation. Reweight the recorded words to give agreement probabilities 1/4, 1/2 and 3/4. Observer 13 has to distinguish both orientation bits. In each portfolio each separate bit must remain fair. Compare joint Shannon entropy, mean driven work and each tested undriven reading against the middle portfolio. Two equally large entropy drops together with two different work readings reject a single-valued conversion from this entropy to this work. A nonzero middle second difference of a fixed one-copy linear meter would falsify its stated mixture model. The earlier portfolios and work measurements were already known. This is an exact diagnostic, reusing them with the opposite-agreement portfolio on the same apparatus.

For a first-variation control, fix the reference at 3/4, move the agreement probability by ±1/64 and compare the entropy change with the change in the mean negative log reference probability. Retain the finite relative-entropy remainder. A fixed reference is required for a derivative. These comparisons concern the four classical preparation records and the declared meters.

## What the observers found

| Agreement | Joint entropy (nats) | Work supplied by the inverse stroke (gaps) | Undriven site assignment (gaps) | Undriven bond assignment (gaps) |
| --- | ---: | ---: | ---: | ---: |
| 1/4 | 1.255482 | 1/32 | 1/2 | 0 |
| 1/2 | 1.386294 | 1/16 | 1/2 | 0 |
| 3/4 | 1.255482 | 3/32 | 1/2 | 0 |

The same entropy occurs at both ends of the table. The work meter's two readings differ by 1/16 gap. The entropy alone therefore cannot predict even this calibrated intervention on these preparations. The apparatus is driven, and both undriven assignments have zero contrast. [Word readings and finite-step controls](results.json) · [Replay from native records](mixtures.py) · [Apparatus, ordinary calibration and independently confirmed endpoints](../CONNECTED_WORK_AND_NEUTRALITY.md)

### A check on the gravity proof's input

Let $q$ be the fraction of agreeing orientations. The four word probabilities are $(q,1-q,1-q,q)/2$. Any fixed meter applied to one preparation at a time has four conditional means $a,b,c,d$, including a stochastic or quantum detector on that copy. Its expected reading is $M(q)=[q(a+d)+(1-q)(b+c)]/2$. Its contrasts from a midpoint to two equidistant sides sum to zero. Here both finite Shannon entropy contrasts equal $-D$, with $D=\frac14\log(27/16)>0$ nats. For a proposed common conversion factor $k$, fitting these two meter contrasts to $-kD$ with absolute contrast-error bounds $e_-,e_+$ requires $e_-+e_+\ge2|k|D$. This follows by taking absolute values after adding the residuals. The scope is one fixed one-copy meter on these classical mixtures. Tomography on many copies can itself measure the nonlinear entropy. [Lean midpoint identity and error bound](EntropyResponse.lean)

The gravity derivation uses a regional **first variation** at a fixed physical reference. At the equal-word reference, the negative logarithm of the reference probability is constant on all four outcomes. Its expected shift vanishes even though either finite change lowers entropy. At the 3/4 reference the entropy derivative is $-\log 3$. Changes in the fixed-reference score for steps of $\pm1/64$ equal that derivative times the step exactly. The finite entropy changes differ from those predictions by the positive relative entropy $D(p\Vert p_*)$, as the replay checks. Matching this first variation still requires observations selecting the regional reference and an independent stress calibration. The mirror test rejects a finite entropy-to-meter conversion and leaves the physical first-variation proposal open. [Einstein small-ball hypotheses](../../../../../../cosmology/oph_dark_matter_paper.tex#L102)

From the research repository root, run the commands below. Python uses NumPy and SymPy from the model environment.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_19.entropy_response.mixtures --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_19/entropy_response/EntropyResponse.lean)
~~~
