# OW-30 · Can an integer field tune a small massive limit?

**2a · A charged cancellation.** In the [same World guide](README.md#which-records-set-the-ruler)
the receiver at 1597150796 can go exactly dark while a charge can still
hop with probability one half. A sharp rate at 1597150790 and the dark
port rate recover the interior gap without taking the field value as input.
The gap jumps from zero to a positive minimum on the high-transfer branch.

[Release](gap_floor.py) · [Rates](gap_floor.json) · [Checks](test_gap_floor.py) ·
[Lattice action](guide_action.md)

## What the two homes read

Retain the twelve [admitted origins](../world/frames.py), layers and
supplied matched stops of v5 Level 202, shot 0, `20261216-v5-r13952-02`
(manifest digest in the rates). Use one distinct single among equal
singles. Write $B$ for background charge in thirds, $q$ for background
minus tag charge. Replace 3 by $q$ in the alternating fields and use
$3B+q+4f$ on link 0. This balances the parked chords. For a tag initially
at 0 the exterior readings at 5 and 9 are each $B+q+2f$, and the one
at 0 is minus their sum. Other exterior readings are held. Every placement
retains the same all-single primary reports. Keep the electric links coherent.

On fresh copies take the following starts just after the first A by
supplying its inverse at preparation. There is no subsequent intervention.

* Sharp at 790 (seat 6). Its probability there at count 4 is $R=(1-p)^2$.
* Even seats $2j$ with **real** amplitudes $(-1)^j/\sqrt6$, odd seats
  empty of the tag. Ask 796 (seat 7) for the tag's charge at 4 or 7.
  This profile requires no field-dependent phase ramp after A.

Put $d=q(2f+q)/216$, $w=\sqrt{g^2+d^2}$,
$a=\cos w+i d\,\mathrm{sinc}(w)$ and $p=g^2\mathrm{sinc}^2(w)$.
In the [carrier frame](README.md#how-the-single-site-decoder-works)
the even input alternates between 1 and $e^{-id}$ in units of $1/\sqrt6$.
The first odd amplitude in cell 3 is
$i\sqrt p e^{-id}(a-\bar a)$ in those units. Cell 2 or 4 gives
$i\sqrt p(a-e^{-2id}\bar a)$. Thus
$$
 P_4=\tfrac23 p^2(d/g)^2,\qquad
 r=\sqrt{3P_4/2}/p,\quad p=1-\sqrt R,\quad
 g=\arcsin\sqrt{p(1+r^2)}/\sqrt{1+r^2}.
$$
Use the short branch and $|d|=gr$. Put $h=\Re(a^2 e^{id})$.
From the lattice recurrence the held answer is
$P_7=16p[h\Im a+p\Im(a e^{id})]^2/6$.
It agrees within $10^{-12}$ in all five trials. The detector loses the
sign of $d$, verified by changing $f=-1$ to $-3$ for $q=4$.

| Tag among background | $f$ | $P_4$ | $P_7$ | Gap per return |
|---|---:|---:|---:|---:|
| 4 among 1 | 0 | .000005791 | .000044924 | .01160987 |
| 5 among 4 | −1 | .000052113 | .000403892 | .03482875 |
| 5 among 4 | 0 | .000468513 | .003600818 | .10446301 |
| 5 among 1 | −2 | 0 | 0 | 0 |
| 5 among 1 | −1 | .000370277 | .002851455 | .09286089 |

At $q=4,f=-2$ moving across an interior link changes −2 to +2. The
two squared prices agree. Copying the starting cell destroys the
cancellation and gives $p(1-p)/3=1/12$ at 4. The adjusted end link
is −1 and is outside these readings' cones after preparation. The zero
is an interior statement, with no inference of a zero mode of the full
finite guide.

## The floor and the scaling test

The [rule](../../SPEC.md#primary) admits integer fields. If $p\ge.49$
then $|d|<1/4$ since sinc decreases up to $\pi$, $p(1/4)<.49$, and
subsequent lobes have $p\le1/16$. For nonnegative $d$ in that range,
$$
 \delta=2\arcsin F(d),\qquad
 F(d)=\cos w\sin(d/2)+d\,\mathrm{sinc}(w)\cos(d/2).
$$
Indeed $1-h-p=2F(d)^2$. Differentiation gives
$F'\ge\tfrac12\cos w\cos(d/2)-3d^2/4>0$ since
$(d\,\mathrm{sinc}(w))'=(g^2/w^2)\mathrm{sinc}(w)+(d^2/w^2)\cos w>0$.
A nonzero detuning has $|d|\ge1/216$, or $3/216$ for 5 among 4.
Thus the first two rows attain the respective sharp positive gap floors.
On this branch a nonzero $P_4$ exceeds $5.5\times10^{-6}$.
Absolute rate errors up to $10^{-6}$ distinguish the two cases using
a threshold of $2.75\times10^{-6}$ once $p\ge.49$ is established.
These are resolution requirements on simulated follow-ups.

**2b · Consequence.** Even granting longer copies of this uniform interior,
let the independent cell length $l$ and return duration $t$ tend to zero
with finite nonzero reference speed $l/(\sqrt2\,t)$. For the short
zero-gradient branch to approach a massive dispersion,
$\delta/t\to m>0$ and $p(l/t)^2\to c^2>0$ are necessary by the exact
sine dispersion. Equal limiting speed would require $p\to1/2$, contradicting
the gap floor. Even a different finite positive speed keeps $p$ bounded
away from zero. Then $p\le g^2/(g^2+d^2)$ bounds $d$, leaving finitely many
integer detunings and no strictly positive gap tending to zero.

This excludes that refinement of the same uniform two-site comparison.
It leaves larger repeating patterns, other carriers or other clock
identifications open. The actual finite World registration supplies no
sequence of proper rulers. Run `python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_30.gap_floor`
and `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_30`.
