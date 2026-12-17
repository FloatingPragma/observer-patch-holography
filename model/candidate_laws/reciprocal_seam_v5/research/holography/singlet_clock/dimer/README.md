# Can a unit charge carry a bound companion?

**2a · Yes on a repeated line.** Ask which home reports
negative charge and which reports zero load. A negative
single and a vacancy among neutral singles admit packets
that travel while keeping the two replies within three
contacts with probability above 84% at every return.
This is a theorem for the unlimited two-site repetition.
The actual lines have ends. Their preparations, clocks and
detector operations matter.

There are two oppositely moving responses at one frequency
when the electric price is removed. An alternating price
separates the frequencies. The resulting slow beat depends
on both the electric background and the number of records
per contact service. Binding therefore supplies a candidate
for transport and the split has a known source. Neither
identifies a species or fixes a rest energy.

On the [finite guides](FINITE.md) two neutral clocks date
the flights. Both marks reach a distant region together more
often than under independent motion at the later stops.
The predicted pure beat fails on those finite preparations.

The [source and side-contact tests](TREES.md) show how
much the result depends on the guide. On Level 4 with
the deposited reference links, even a free choice of the
input within the first 40 seats leaves the joint arrival
rate below 6.25% through 300 local counts.

The [local work comparison](work/README.md) infers the
sign and amount of the charge and the number of returns
from exchange signs and binary reports. It tests the
inferred motion against separate field and home readings.

On [two junctions](exchange/README.md) the holders distinguish
the release from a reversal of the exchange sign of two pairs.
This comparison needs a detector that keeps the partners together.

[Question](PLAN.md) · [Proof and error bounds](PROOF.md)
· [Finite guides](guides.py) · [Change of order](order.py)
· [Tests](test_dimer.py)

## What is supplied

Use the [eighteen homes and manifest](../passage/README.md#who-compares-which-records)
on Level 202 and the [96-home line](../../common/settled/velocity/README.md)
from 3584 to 1024 on Level 4. In order from the first end
call their seats 0 through 17 or 0 through 95. Retain the
sealed priorities on consecutive contacts and hold all
other contacts. Local counts from release include waits.
One complete list takes $m=4$ or $5$ counts respectively.
Each retained contact sees one service in a list.
This measures matched records. Conversion to proper time
needs an independent clock.

Supply the release after primary, on independent replicas.
Use one negative single (5), one vacancy (0) and neutral
singles (4) elsewhere. Total charge is −3 in thirds. There
is no private record of the placement in a superposition.
A vacancy present during primary can leave such a record.
The experiment makes no claim to prepare these inputs by
primary or to find them in the archived population.

On link $i$ directed from $i$ to $i+1$ supply
$f_i=(-3+C(-1)^i)/2$ when the negative is at zero. Use
$C=1,-1,3$. When it is at $x$, add three on each $i<x$.
This keeps the exterior account fixed. The vacancy exchanges
with a neutral at no change of charge. Relative to $x=0$
the price of link $i$ is

$$
D_i(x)=\frac{(f_i+3)^2-f_i^2}{108}\,1_{x>i}
=\frac{C(-1)^i}{36}\,1_{x>i}.
$$

Thus $D(x)=\sum_i D_i(x)=2h(x\bmod 2)$ with $h=C/72$.
The test at $h=0$ removes the price while retaining whole
exchanges. This is a changed law. The interpolation in $h$
is a mathematical comparison. The integer field conditions
above do not realize an arbitrary continuous $h$.

The [Collider adapter](../collider.mjs) calls the
[free release](https://github.com/muellerberndt/large-defect-collider/blob/bdc6d678ede93b2f9f143dc8f764bf515510fa3f/docs/LSS/v5-release.js)
for the [304 local columns](columns.json), rounded to
$10^{-14}$. The post-primary table includes all ordered
pairs at fluxes −9 to 9 including the positive control (1).
On separate active links multiply
the two one-mark exchanges and pay all spectator prices.
On a shared link there is just one exchange. Both marks
move or both stay. Every word fixes all fields on this
path. The independent [sector](../../../../base/release.py)
exponential agrees to $2\,10^{-13}$ per entry on every
matching of the shorter line at all three settings. The
[interior](walk.py) uses the analytic gates with interval
arithmetic in the proof.

## What the change of order does

Remove the common phase at $x=0$ for each record.
For link $i$ let $S_i$ swap the two names, updating the
link, and set $g=\pi/4$. Put

$$
B_i=e^{-i(m-1)D_i}\exp[-i(D_i+g(I-S_i))],\qquad
F_p=\exp[-i\sum_i p_iD_i].
$$

Here $p_i$ counts the records before $i$ acts, from zero.
Write $W_p$ for the chronological product of the $B_i$,
earliest on the right. The full return is $F_p^{-1}W_p F_p$.
Indeed $D_i$ commutes with every exchange except its own.
Moving the initial $p_i$ prices of that cut next to its
exchange leaves $m-1-p_i$ after it. This accounts for every
link even at the ends. For the split comparison take
$p_i=0$ on even links and $p_i=m/2$ on odd links. This
gives one visit to each set and $(m-2)/2$ price counts
after each set. Fractional counts here describe only the
change of representation.

Disjoint letters commute. Move a letter earlier than its
neighbours to the front, then cycle it to the end. This
conjugates $W$ by that letter and reverses the order on
each adjacent pair containing it. To reach the split order,
choose rotation counts $n_i$ with minimum zero satisfying

$$
n_i-n_{i+1}=1_{p_i<p_{i+1}}-1_{i\ {\rm even}} .
$$

They exist on a path by taking successive differences.
While some count remains, a required letter with an earlier
neighbour has a neighbour needing at least as many turns,
by the same equation for the remaining counts. Following
earlier neighbours ends at an available letter. Cycling it
and decrementing its count preserves the equation. At zero
all adjacent orders agree, and sorting by commuting disjoint
letters finishes the comparison.

If $L$ is the product of those rotations, the map to the
split return is $J=F_{\rm split}^{-1} L F_p$.
An input $v$ in the split calculation requires $J^*v$
on the sealed guide. Its detector $P$ requires $J^*P J$.
A bare charge question on the guide can give a different
answer. This identity preserves finite endpoints and
spectra. It does not impose periodic boundaries on either
guide or identify their spectra with the unlimited one.

## Reproduce

From the repository root, set the Collider path to the
checkout at the commit linked above. Use the pinned Python
requirements and Node.

```sh
export OPH_LDC_ROOT=/path/to/large-defect-collider
m=model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.dimer
python -m "$m.guides"
python -m "$m.crossing"
python -m "$m.enclose"
python -m pytest -q --noconftest -o markers=collider -o consider_namespace_packages=true --pyargs "$m"
```
