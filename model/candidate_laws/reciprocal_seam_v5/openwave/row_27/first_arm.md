# One early route bit predicts a later reversal

**OW-04 and OW-27 · 2a.** On [World fork 204](bearing_candidates.md),
one question on the departing signal distinguishes two entry arms.
The same attempt supplies its first return time. On the third source
visit, twice as many returns should carry the H tag as the A tag. On
the fourth, **A leads by 17 to 5**. Copying every position reverses
the fourth prediction while preserving the first two rates.

[Native replay](first_arm.py) · [Simulated bank](first_arm.json)
· [Exact certificate and controls](test_first_arm.py)

## One fixed input

Use the same seven homes, isolated tree, blank fields, held exterior
and registered layers as [the fully marked experiment](occupied_mirrors.md).
Add 1600534000 to each name. Level 202 shot zero of v5 job
`20261216-v5-r13952-02` supplies the names and priorities. The receipt
pins the manifest and extract. Releases, reset, timing and questions
are supplied follow-ups.

Start immediately before the source 729–731 with one neutral 4 in
amplitudes $(2,i)/\sqrt5$ on those seats. Keep every refusal. Departure
at C = 731 has probability .9. On fresh trials ask **once** whether
H = 728 is occupied immediately after the first C–H turn. Make no other
interior copy. At each subsequent source appointment ask before turning,
stop on first presence, and count every miss. If the first check misses,
the source seats are both vacant, so that scheduled source turn is idle.

* A yes identifies entry at H. A no and a first miss identify entry
  at A = 730 because the next C turn is C–A. A return at visit one
  takes neither arm. Keep this bin separate.
* The bit labels the **first** arm, even if the signal later switches.
  The source compares the bit and its own count after the trial. No
  feedback from the interior is needed. This assumes a nondestructive
  local occupancy record without extra delay.

| First return | H probability given departure | A probability given departure | Observed H, A |
|---|---:|---:|---:|
| 2 | 1/16 | 1/16 | 14846, 14671 |
| 3 | 2/64 | 1/64 | 7352, 3655 |
| 4 | 5/256 | 17/256 | 4642, 15577 |

These are joint probabilities with the bit. In 262144 trials, 26173
refused, 58680 returned at one, and seven were still away at 64.
With all positions copied, the joint probabilities at four become
15/256 and 9/256, counting visits to both arms under the first one.

## Why the clock changes

For a departure, write one period on C,H,J,A,B, where J = 776 and
B = 777. The registered order is C–H, then H–J and C–A together,
then A–B. Each [turn](../../SPEC.md#release-and-detection) has stay
$(1-i)/2$ and transfer $(1+i)/2$. The other seats stay empty until
stopping. Write the product in blocks separating C,

$$
 U=\begin{pmatrix} -i/2 & c \\ h+a & V \end{pmatrix},
$$

where $h$ and $a$ are the HJ and AB parts of the first column below C.
The bit separates exactly these after a miss. At visit $n\ge2$ the
two amplitudes are $cV^{n-2}h$ and $cV^{n-2}a$. Square separately if
recorded and square their sum if silent. At two both amplitudes are 1/4.

For all later times the [exact check](test_first_arm.py) gives a
positive Hermitian matrix

$$
 W=\begin{pmatrix}
9&3+i&-2-2i&-1-i\\
3-i&13&-1&-3-2i\\
-2+2i&-1&3&1\\
-1+i&-3+2i&1&5
\end{pmatrix},\quad W-V^*WV=I.
$$

The leading minors are 9, 107, 224, 848. Telescoping shows
$\sum_{k\ge0}\|V^kz\|^2=z^*Wz$ for a first miss $z$.
Indeed the partial sums are bounded, so the surviving vector tends to
zero. These are the probabilities of needing further appointments.
On columns $[h,a]$ the ordinary Gram matrix is diagonal with entries
$1/2,1/4$ and the $W$ Gram matrix is $\left(\begin{smallmatrix}5&-1\\-1&1\end{smallmatrix}\right)$.
Hence H and A mean first returns are $1+5/(1/2)=11$ and $1+1/(1/4)=5$.
The measured capped means were 10.987 and 5.007.

Let $p_2$ be the return fraction at two among departures. Asking gives
mean $1+5+1=7$ and $p_2=1/8$. Omitting gives $1+5-2+1=5$ and
$p_2=1/4$. So an independent lottery between these two settings gives
**mean $9-16p_2$**. The all-position control violates this transfer,
giving mean 5 despite $p_2=1/8$.

| Setting | Refusals | Away at 64 | From measured $p_2$ | Capped mean |
|---|---:|---:|---:|---:|
| Ask | 26173 | 7 | 6.999 | 7.009 |
| Omit | 26315 | 7 | 4.985 | 4.980 |
| Fair lottery | 26368 | 11 | 6.038 | 6.025 |

Each bank draws 262144 independent simulated trials. The early and
later bins reuse the same trials. A timeout scores 64. Capping reduces
each mean by less than .003, bounding the remaining sum by
$30\|V^{63}z\|^2$ using $\mathrm{tr}(W)=30$, dividing by tag weight
for a selected mean. Apply Hoeffding to each reading at its own sample
size. Requiring at least 230000 observations per fraction and 58000 per
mean, the probability of passing those size checks and exceeding .007
on any of ten fractions or .9 on any of five capped means is below
$10^{-7}$. The measurement switch remains unpriced.

**2b · Scope.** The joint records distinguish the entry side and a
duration in source appointments. Silent interiors preserve more
interference. The counts depend on how the signal is questioned.
Neither a calibrated arrival bearing nor a proper light travel time
follows. See the [misaligned receiver seats](occupied_mirrors.md)
and the [missing same-source comparison](../row_26/alternative.md).
The monitored experiment adds no free-persistence inference.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -m "$p.first_arm"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_first_arm"
~~~
