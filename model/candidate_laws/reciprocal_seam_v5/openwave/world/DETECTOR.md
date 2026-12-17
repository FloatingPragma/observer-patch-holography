# Can one receiver read the source across the whole opening?

**2a · Yes for the specified tag experiment.** On repeated fresh releases
the detector at 796 separates the two values of the target field in
all **432** registered primary field patterns. For mixed preparations
two other signed records let it estimate the fraction with a transfer.
Four records suffice for the matched entropy comparison. A fixed
conversion from the detector frequency to entropy fails.

[Experiment and clock](STRESS.md) · [Four-read proof](ELIGIBILITY.md) ·
[Path calculation](PATHS.md) · [Replay](detector.py) ·
[Calibration data](detector.json) · [Checks](test_detector.py)

## What the detector receives

Use the fifteen [shared origins](README.md) of Level 202 job
`20261216-v5-r13952-02`, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Short addresses add 1,597,150,000. Label the primary outcomes
$E_{11}=0,-3$ by $J=0,1$. The preparer supplies the signed primary
fields to a fresh tree omitting links 6 and 15. Put tag 5 at observer 0
(1118) among singles 4. Keep every attempt. Give 796 only the question
“do you hold 5?” at its second contact with 790. No earlier mark.

The preparer necessarily has the target reading to set up this
replica. The decoder does not receive it. We use it separately to
score predictions. The experiment tests which information survives
the transfer to a different instrument. It supplies no uninterrupted
continuation of the archive.

## A repeated pattern or an unknown mixture?

For a fixed pattern the lowest frequency with $J=0$ is .3121427003
and the highest with $J=1$ is .1400630257. Use .2261 as threshold.
An absolute error below .086 in each estimated frequency preserves the
classification. This numerical check includes all 236 unpaired patterns.
A single yes or no cannot do it.

For a mixture, write $Y$ for the binary answer and $T=E_{10}$.
When $E_4=3$, let $a_T,b_T$ be the two [second-visit rates](PATHS.md)
in order of $J=0,1$. Calibrate on the first complete pair in increasing
field order for each $T$. The remaining 96 matched pairs use those
same two calibrations. This is a retrospective comparison. The sign
of the contrast holds in all 98. The first visit, and the second after
recording the intervening position, miss the change in all 98.

$$
 S=\mathbf{1}_{E_4=3}\,\frac{a_T-Y}{a_T-b_T}.
$$

On the 224 patterns with $E_4=0$, $J=0$ and the score is zero.
On the other 208, including 12 unpaired patterns, the conditional mean
of $S$ is $J$ to the tested precision. This checks every column of a
linear map. Averaging therefore gives $\Pr(J=1)$ for **any mixture**
of these preparations, provided the two comparison records travel with
their own trial. Do not clip individual scores to the unit interval.
At the registered weights the result is $3/32$. With fixed exact
calibrations an absolute frequency error $\epsilon$ in each contributing
stratum costs less than $5.74\epsilon$ at fixed mixing weights.

## Which part of entropy can be transferred?

Hold the total mass of each matched context fixed, varying only the
allocation between its two words. Count the zeros $z$ on contacts
7, 9 and 10. For $E_4=3$ and $z>0$, the relative weights are
$(z+1):z$. Set $L=\log(1+1/z)$ there and zero elsewhere. At the
primary reference the entropy derivative in **every such direction**
is $dH=d\mathbb{E}[LS]$. Indeed transferring probability $dx$ to
$J=1$ contributes $L\,dx$ by differentiation and by the score identity.
Changing context masses introduces other terms.

At $T=0$ the same two detector rates occur with three different entropy
slopes. Therefore even exact rates alone cannot determine this entropy
response. At fixed $T,z$ the **negative** entropy derivative per unit
increase in the conditional yes rate is $L/(a_T-b_T)$.

| $T$ | $z$ | Contexts | Negative slope in nats |
|---:|---:|---:|---:|
| 0 | 1 | 21 | 3.974751 |
| 0 | 2 | 35 | 2.325080 |
| 0 | 3 | 14 | 1.649671 |
| 4 | 1 | 20 | 3.971167 |
| 4 | 2 | 8 | 2.322984 |

**2b · Conditional geometric prediction.** If these words supply the
physical entropy, the volume is independently fixed along the path,
and $dH+\eta\,dA=0$, the area must satisfy
$\eta\,dA=-d\mathbb{E}[LS]$. For example, the first three rows
require different magnitudes for equal frequency changes within the
respective contexts. This supplies a test of an independent ruler.
Inferring area by defining it from this score would assume the missing
premise. The [exit survey](EXIT.md) and [metric comparison](METRIC.md)
test two possible shortcuts.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.detector"
python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p.test_detector" "$p.test_detector_interval" "$p.test_eligibility"
~~~
