# A static field comparison at observer 0

**2a · OW-23.** Observer 0 sees gains **.969857** and **1.024273** for
two spatial patterns after averaging away the oscillations. A third
pattern changes only the remote link at launch. Its response is
**−.031093**, where every linear map through the first two readings
predicts **−.027208**. One independently calibrated, constant electric
price predicts all three. No phase standard is required.

[World replay](dc_modes.py) · [Signed rates](dc_modes.json) ·
[Independent checks](test_dc_modes.py) · [Release rule](../../SPEC.md#release-and-detection)

## What changes at the source

**2b · Ruler and appointments.** Use the first three homes of the
[surveyed line](cut_modes.md#four-homes-and-three-cut-readings),
A, B and C (observer 0). Add 1597150000 to 1115, 1113 and 1118.
Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The seven receivers identify these origins. The independent echo
survey gives one extra sender visit per link in either direction.
The consecutive-difference matrix $D$ on this path gives $DD^T$
with eigenvectors $l=(1,1), h=(-1,1)$ and eigenvalues 1, 3. Both
patterns have the same squared bias norm. These are contact scales.

Use fresh isolated follow-ups. Release labels 151 in ABC order, with
charge $(1,-3,1)$ in thirds. The primary preserves all three singles.
Change the initial rightward fields to $(2+x,-2+y)$ by parking net
charges $(1+x,-1-x+y,1-y)$ on the three branches. Use the fixed order
of parked homes in the receipt. B's branch starts with a 5. Then
fill A, B and C branches with $1+x,2-x+y,1-y$ copies of label 1 and
fill remaining places with 4. This keeps the inventory fixed. On each
branch the outward link equals minus the charge beyond it on that
tree. Hold unused links at zero. Only AB then BC act. The registration
comes from the archive. Stock placement, isolation, exterior, work,
repetition and matched stops are supplied.

Each complete list adds one visit at each end and two at B. At the
stop read whether each end has the 5, keeping every trial. From
charge balance the signed BC field at C is $-2+y+4[5\text{ at C}]$.
For input $s=(x,y)$ read the half-difference of this field between
$s$ and $-s$ using the two hit rates

$$Z(s)=y+2[p_C(s)-p_C(-s)].$$

The early check stops after one list. The late check stops after two
lists plus the sum of eight independent uniform draws from 0 through
15, with no intermediate measurement.

| Input $s$ | Early C, either sign | Late C, $s$ | Late C, $-s$ | $Z$ | Active price only |
|---|---:|---:|---:|---:|---:|
| $(1,1)$ | .250000 | .266688 | .281760 | .969857 | .980196 |
| $(-1,1)$ | .250000 | .275468 | .263332 | 1.024273 | 1.014282 |
| $(1,0)$ held | .250119 | .262791 | .278337 | −.031093 | −.017662 |
| $(0,1)$ held | .249881 | .269615 | .272746 | .993737 | .996708 |

For $(\pm1,0)$ C's initial stock, field and both parked neighbours
are identical. A linear response, even with arbitrary fixed temporal
memory and a common stop rule, requires $Z(1,0)=[Z(l)-Z(h)]/2$.
There is a stronger, six-rate test

$$ Z(1,1)-Z(1,0)-Z(0,1)=.007213. $$

It cancels any sum $a(x)+b(y-x)+c(y)$ of separate responses to the
three parked branches, even nonlinear ones. It also cancels constant
detector offsets. A fixed nonzero detector gain scales this residual.
On the nine choices $x,y\in\{-1,0,1\}$ this is the unique cancelling
linear combination up to scale. The two singleton diagonals $y-x=\pm2$
must have zero coefficient. Zero sums on the other diagonals, rows
and columns force the centre to zero and the six remaining coefficients
to alternate. Each hit rate has coefficient $\pm2$ in this test.
The worst rate error of a separate-arm model is therefore at least
$.007213/12>.000601$. This is sharp for arbitrary additive tables.
Changing each of the six rates by equal magnitude against its sign
reaches the unique constraint, staying within $[0,1]$. A joint change
of preparation or detector can survive.

## A prediction without late calibration

Use only the two [first-contact rates](strict_price.json) at A to
[calibrate](README.md#a-phase-reference-from-the-primary-comparison)
$g,\chi$ on the positive short branch. Transfer the same exposure per
contact. In order of the 5 at A, B or C the two fields are the rows of
$F$ shifted by $s$, where

$$ F=\begin{pmatrix}-2&-2\\2&-2\\2&2\end{pmatrix}.$$

The [release action](README.md#action-fixed-by-the-registered-contacts)
gives one list $U_s=e^{-iH_1}e^{-iH_0}$, up to a scalar, where
$H_j=gD_j^TD_j+2\chi\,\operatorname{diag}(Fs)$ and $D_j$ is row $j$
of $D$. This follows by expanding both field squares on every visit.
The last column above keeps only the active field square. It preserves
every one-list sharp transition. Indeed each input and output order
has at most one path through AB then BC. Each hop probability depends
only on the square of the detuning $4\chi s_j$. Copying the complete
placement after every list therefore makes **every** placement history
equally likely under $s$ and $-s$, giving $Z(s)=y$.

The static prediction is the infinite mean of the unmarked probabilities
$|(U_s^n)_{CB}|^2$. For simple phases with unit eigenvectors $v_i$
it equals $\sum_i |v_i(C)v_i(B)|^2$. The interval test independently
projects the initial B projector onto the commuting matrices spanned
by $I,U_s,U_s^\dagger$. Reversing the path gives
$U_{(-y,-x)}=J U_s^T J$, with $J$ interchanging A and C. Static
transition probabilities are reciprocal by the displayed sum. Thus
the two-link static contrast is along its input for both modes.
Even the entire list spectrum is identical at $l$ and $-l$.

At zero bias the three eigenvalues are $1,(\pm\sqrt7-3i)/4$.
Switching on any test pattern moves the unitary by at most $16\chi$
in norm by integrating the perturbation on both visits. Along that
interpolation the three spectral discs remain disjoint, so the chord
gap exceeds $\sqrt{2-\sqrt7/2}-32\chi>.52$. A uniform draw multiplies
each nonconstant beat by at most $2/(16\cdot.52)$. Eight draws leave
less than .000012 error per rate even with any extra fixed delay.
The absolute beat weights sum to at most one by Cauchy–Schwarz.

At $10^{-7}$ error per calibration probability the scalar-centred
generator error is at most $|\delta g|+8|\delta\chi|<4.5\,10^{-7}$
per visit. Through B's 244 visits (122 at C), allowing also .0001 absolute
error per terminal probability and the averaging error, the budget per
$Z$ is below .0009. These are resolution requirements on simulated
rates. No sample precision is presumed.

**What the two gains mean.** At fixed order the electric price in the
action has slope $2\chi E_{BC}$ in $y$. Interpreting the recorded field
through this law gives apparent coefficients $(\chi/g)Z$ of .011434 and
.012075 in exchange units. This is a prepared medium's response after
the charge has moved. Assigning a separate linear gain to each mode
fails the held test. Averaging suppresses beats while retaining the
dependence on the interfering paths. The data allow nonlinear response
under a constant action and supply neither physical momentum, a separate
work meter nor an onset set by the lightest charged excitation.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -m "$p.dc_modes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_dc_modes"
~~~
