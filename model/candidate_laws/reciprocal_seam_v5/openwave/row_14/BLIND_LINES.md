# Before and after one visit, without line labels

**2a · OW-13/14/15.** At 1557806464 two local charge records suffice
to forecast the held charge profile, three-colour comparison and
four-layer price for **any mixture of the four specified lines**.
The mixture may include arbitrary coherences within each arm.
The receiver needs no N/P label, phase reference, line populations
or starting sweep number. The four-line support is essential. One
extra unread charge record can defeat every test of it using these
two observations alone.

[Replay](blind_lines.py) · [Simulated counts](blind_lines.json) ·
[Independent contact and price checks](test_blind_lines.py)

## One detector and one active visit

**2b · Registration.** Use the [ten World homes](../baryons/GUIDE.md),
v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Keep the [signed sector](../row_13/embedding.py), zero exterior,
cumulative fields in thirds, parked faces and shortcut. Seat 9
holds 4 on N or 5 on P, with link 8 parked but priced. The active
seats are 0 through 8. Supply the [two repeating lines per arm](LINE_CLOCKS.md)
and matched copies with the same unknown preparation at relative
zero. The archive fixes the registration. These banks are simulated
follow-ups.

Count A (6,2), B (7,1,5), C (4,0), D (3) by left seats,
including waits. One sweep means these four scheduled layers.
At seat 5 ask for charge before A and just after B. Seat 5 waits
at A. Read only $+1,-3,0$ in thirds, preserving coherence within
each answer. Retain all nine ordered bins and every attempt.
An initial charge projection at 5 commutes with A. Just before B
let $a,b$ be charges at 5,6 and $f$ the cumulative cut left of 5.
Given the recorded $a$, the second answer is $b$ with weight
$$
 h=\left(\frac{g\sin w}{w}\right)^2,\quad
 w^2=g^2+\left(\frac{(f+a)^2-(f+b)^2}{216}\right)^2,\qquad g=\pi/4 ,
$$
and $a$ with weight $1-h$, adding both when equal. The first record
separates reverse orders with unequal charges. All other active
turns at B preserve these charges and $f$. The tests sum this
formula over unobserved alternatives and recover the nine effects
of full projection and propagation. Nobody supplies $f$ or the
neighbour's answer to the decoder.

## What the nine bins buy

Let $V$ contain N₀,N₁,P₀,P₁ in order. For each two-answer effect
$E$, compress $V^*EV$ and keep its four diagonal entries followed by
twice the real and twice the imaginary parts of each within-arm upper
entry, grouped by quadrature. This acts on the corresponding four
populations and four real coherence coordinates. All measured effects
preserve the companion, so phases between N and P remain invisible.
Call the nine rows $X$. The least singular value exceeds **.0186**.
The [numerical check](test_blind_lines.py) also verifies a left
inverse. A perturbation below .0001 per entry has Frobenius norm
below .00085, so rank is stable. Precision of the forecast separately
requires the stated calibration.

On **unmarked** matched copies stop at 20. Record the P fraction
from the companion, the [three-tag rate](SELECTOR.md#independent-predictions-on-passing-preparations),
the centre charge and the sum at seats 0 and 8. The seven receivers
assign these last two seats contact radius 4. Read the
[four-layer price](SWEEP.md) from 20 through 23 on separate copies.
Use the nine squared cuts divided by 108 and $\pi/2$ per odd
dressed exchange. This is one specified sweep price in radians.
On coherent combinations it can vary with the starting count.

Write $Y$ for those five calibrated rows. Apply the fixed score
$Y X^+$ to the nine frequencies before comparing with any held
observations. The line phases in the numerical basis cancel from
this score. The following two stationary mixtures have **identical
passive charge distributions at this detector forever**. The third
bank has equal arm weights and opposite imaginary quadratures.
Only the test generator uses the launch codes.

| Bank | P forecast / held | Three tags | Centre | Rim | Price |
|---|---:|---:|---:|---:|---:|
| First | .0276 / .0276 | .1656 / .1658 | .0768 / .0768 | .3155 / .3155 | 3.5245 / 3.5203 |
| Second | .3603 / .3604 | .1692 / .1690 | .0603 / .0605 | .4069 / .4076 | 3.0854 / 3.0864 |
| Coherent | .5005 / .4999 | .1363 / .1361 | .0845 / .0846 | .3997 / .3997 | 3.3836 / 3.3839 |

For a repeating line, count the amount of any charge category on
one side of each cut. Only one contact can change that sum and it
returns after the sweep. Every single-site marginal is therefore
constant even between layers. The three passive charge probabilities
on four lines have a null direction with zero total. Normalize its
positive and negative halves separately for the first two banks.
The first uses .97249 N₁ plus P₁, the second .63954 N₀ plus P₀.
The ordered bins differ by more than .047 at one outcome and the
unmarked price differs by .4387. This proves the need for more than
passive single-charge questions at this site and shows that its
first active contact suffices. The site was chosen in analysis.

## Leakage and sampling

Suppose the input has trace distance at most $d$ to a common supported
preparation. Weight $e$ outside the subspace costs at most $d=\sqrt e$
by purifying and projecting, or $d=e$ for a block mixture. Include
calibration error as extra total variation on the input bins and
on the normalized held answers. With score range $r$ and held range
$h$, the combined discrepancy allowance is
$$
 (r+h)d + \sqrt{(r^2+h^2)\log(30/10^{-6})/(2N)}+10^{-7}.
$$
Use $N=2^{24}$ independent copies per setting and weighted Hoeffding
over all 15 comparisons. Held answers are Bernoulli readings after
linearly scaling their ranges to $[0,1]$. For the price draw one
of 36 cut terms or eight odd tests with probabilities proportional
to their maxima divided by 25, scoring zero on the unused probability.
Thin a chosen cut with probability $E^2/36$. The maxima sum to
$12+4\pi<25$. The receipt uses the equivalent binomial draws.
The $10^{-7}$ allows score rounding. The calibration is numerical
and assumes the [line residual and separation checks](UNIFORM.md#finite-bound-and-replay).
For $d=.001$ the allowances are below .011, .005, .005, .013 and
.058 in table order. This is a requirement on preparation and
calibration, independent of the sample count.

**Invisible failure.** Copy charge at seat 5 once immediately before
the first question, then ignore that copy. Every ordered training
probability is exactly preserved by idempotence of the charge
projections. Each pure calibration line loses over a quarter of its
weight from the four-line subspace. On fresh copies receiving that
extra mark but skipping the training questions, the price rises by
more than .56 on every line. The scanner cannot certify its own
input premise. The experiment tests internal costs and correlations.
It leaves preparation selection, independent breakup and rest-energy
calibration open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
.venv/bin/python -B -Werror -m "$p.blind_lines"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_blind_lines"
~~~
