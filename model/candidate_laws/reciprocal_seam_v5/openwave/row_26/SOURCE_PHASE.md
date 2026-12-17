# Same measured source energy, different receiver clocks

**OW-26 and OW-23 · 2a.** Randomizing the sign of a quarter-turn
independently at each launch reproduces the sharp [arrival
experiment](ARRIVAL_PLAN.md) on all post-departure records. Keeping
that random sign for two launches changes the long-run counter.
Using opposite signs instead changes it the other way. All three
experiments have the same energy statistics at the sender, the same
first-arrival frequency and the same two-visit transfer at the receiver.

[Calculation](source_phase.py) · [Checks](test_source_phase.py) ·
[Contact ranges](../../research/holography/common/settled/walk/README.md)
· [Counter](../../research/holography/common/settled/skytime/README.md)

Use the same two isolated [World lines](../../research/holography/common/settled/walk/survey.py),
v5 Level 202 job `20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Contact zero is 1557806147–1557806144 or 1600534550–1600534729.
The script prints both names at each receiving contact. The archive
provides the registration. These are simulated follow-ups, with
supplied phase choices, sharp monitoring, frozen exterior and repeated
preparation. Ranges count contact intervals, not units of proper length.

## The current that the energy reading misses

Immediately before contact zero acts, prepare on its two seats
$ψ_s=(|40⟩+is|04⟩)/√2$, $s=±1$. All other seats and links start
blank. This is a coherent release preparation, bypassing the primary
load measurement. For the [native turn](../../SPEC.md#release-and-detection)
$H=g(I-X)$, $g=π/4$. Either launch gives both eigenvalues $0,2g$
with equal probability. More generally **any real symmetric energy
observable** has the same spectral distribution on the two inputs,
because they are conjugates and all its spectral projectors are real.
Use separate copies for these comparisons. An actual exchange-sign
measurement on the flight copy removes the incident current.

With $R$ the projector on the right seat, the initial current
$i[H,R]=gY$ has mean $sg$ in the gate parameter. More directly,
**the right-seat frequency after one turn is $(1+s)/2$**.
For the positive sign every attempt goes out. For the negative sign
none do. After recording this answer, continue the ordinary monitored
walk until first return to contact zero or first arrival at contact
$r$. The conditional success rate on departure is $1/r$. Thus the
chance of arrival per attempt with sign $s$ is $(1+s)/(2r)$.

## A receiver can test the sign history without seeing the signs

Group consecutive **whole attempts** in blocks of two. Blocks are
independent. Use probabilities $(1+cst)/4$ for signs $s,t$ within
each block. Take $c=1,0,-1$ for repeated, independent or opposite
signs. Every single-launch marginal is the same. So is every sequence
of separate real energy measurements on fresh launches, even choosing
each observable from earlier energy reports. This does not cover a
joint two-copy detector such as $Y⊗Y$, time-ordered probes on the
same pulse or a record of the phase controller.

Hold the receiver's second 4 off the live path until resolution.
Use 44 on a hit and 04 on every miss including a failed departure.
Ask whether the far seat stays occupied across one isolated visit.
The two conditional probabilities are 1 and 1/2. Let $a$ be its
unconditional stay rate and $b$ the fraction staying on **both**
attempts of a block. The detector can measure these without recording
the source setting. They are

$$
 a=1/2+1/(4r),\qquad b=a²+c/(16r²).
$$

Each attempt supplies one before/after pair and two fresh fair
transfer bits to the same running counter. The counter has no block
reset. On separate copies, two isolated visits without an intermediate
question empty the far seat exactly on a miss, with probability
$1-1/(2r)$ for every $c$. Even the smallest block from a fresh counter
distinguishes the cases. The chance of a tick on attempt two is
$1-a/2-b/8$, giving .546875, .5546875 and .5625 at range one.

## Predict the long-run clock from the two local frequencies

Write $S_k$ for the probability that the last $k$ before/after pairs
all agreed, averaged over the two possible positions within a block.
Independence of blocks gives $S_0=1$ and

$$
 S_{2j+1}=a b^j,\qquad S_{2j}=(b^j+a²b^{j-1})/2\quad(j≥1).
$$

Since the last disagreement the running difference is a sum of
independent differences of fair bits. Earlier equality ticks need no
correction because they reset an already zero sum. At age $k$ the
probability of zero is $C_k=\binom{2k}k/4^k$. Hence ticks per attempt
converge to $ν=\sum_{k≥0}(S_k-S_{k+1})C_k$. The record forgets the
initial tally at the first disagreement. The probability of retaining
it across $j$ complete blocks is at most $b^j$, so truncating this
dependence gives the ordinary block law of large numbers in the limit.

With $u=√b$, $t=a/u$, sum even and odd terms using
$\sum_{k≥1}(C_{k-1}-C_k)z^k=1-√{1-z}$ to obtain

$$
 ν=\frac{1-t²}{2}+
 \frac{(1+t)^2\sqrt{1-u}+(1-t)^2\sqrt{1+u}}4.
$$

At fixed $a$, increasing $b$ strictly decreases the rate since
$ν=1-\sum_{k≥1}(C_{k-1}-C_k)S_k$. For independent signs $b=a²$
and $ν=√{1-a}$. The table shows the squared rate relative to blank,
$2ν²$, and the independent two-visit check.

| Range | Repeated | Independent | Opposite | Far seat empty |
|---:|---:|---:|---:|---:|
| 1 | .471098 | .500000 | .526800 | .500000 |
| 2 | .743946 | .750000 | .755967 | .750000 |
| 4 | .873583 | .875000 | .876413 | .875000 |
| 6 | .916048 | .916667 | .917284 | .916667 |
| 8, ten-home line | .937156 | .937500 | .937844 | .937500 |

The tests enumerate the actual counter's two-attempt outcomes, then
independently propagate the full tally distribution for 80 blocks.
The chance of dependence on earlier history at the last block is
bounded by $(5/8)^{79}<10^{-15}$.

**2b · Implication.** The inverse-range arrival law survives all three
ways of averaging phases. The identification of the squared count rate
with the two-visit transfer does not. Within this family $a,b$ predict
which comparison will fail. A source identified with the measured
single-pulse exchange spectrum alone misses a controllable temporal
correlation. An independent proper-time interpretation or a force law
would have to address that distinction on the same preparations.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -m "$p.source_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_source_phase"
~~~
