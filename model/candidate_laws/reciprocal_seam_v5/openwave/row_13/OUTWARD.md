# A repeated colour across the boundary

**OW-13 · 2a.** Release the contact to the tenth home. Even with the
other four positive seats held fixed **in the question only**, the
last repeated colour can be reported across the old boundary. At
the second visit the two terminal tag rates rule out an unread
positive-or-weak record at that home anywhere between visits.

[Replay](outward.py) · [Per-attempt rates in billionths](outward.json) ·
[Sharp-word checks](test_outward.py)

## Which comparison?

**2b.** Use the [ten addresses in seat order](../baryons/GUIDE.md)
in the [seven-receiver World](../world/README.md), v5 Level 202 job
`20261216-v5-r13952-02`, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive fixes registration. These are simulated follow-ups on
the [N and P lines](CUT_OPENING.md), with **all nine** path contacts
released as in [the companion test](../baryons/REJOIN.md). Start with
companion $c=4$ on N or $5$ on P at 1557806862. Use two singles of
each name 1–5, coherent cumulative flux, blank exterior, faces and
shortcut held. Each sharp term produces the same primary load tape.
Supply preparation, isolation, activation and matched appointments.
Count (6,2), (7,1,5), (4,8,0), (3) by left seat from release,
including local waits. Holders 1557806850 and 1557806862 meet on
counts 3 and 7.

Read the ten ordinary letters at one terminal stop per fresh copy.
Seats 0,1 report the same positive name, 4,5 another, and 7 the third
distinct positive name. Seats 2,3,6 report weak singles. Record:

* **Inside** $I$ if 8 repeats 7 and 9 holds $c$.
* **Outside** $O$ if 9 repeats 7 and 8 holds $c$.

All other attempts are misses. Use receipt columns `tagged_inside`
and `tagged_outside` for $I,O$. The other columns omit the colour
matches. Inside at 2 is one of the two
[maximal openings](CUT_OPENING.md). Outside at 3 places the last
two matching names at 1557806851 and 1557806862 with a weak single
between them. There is no empty slot or permanent identity label.

| Arm | $I_2$ | $O_3$ | $I_7$ | $O_7$ | $O_7$ with one extra copy |
|---|---:|---:|---:|---:|---:|
| N | .01653729 | .00826858 | .00221770 | .01018557 | .00620162 |
| P | .02641433 | .01320086 | .00157752 | .01823638 | .00990537 |

## What the two visits establish

On both tagged orders, swaps at 0 and 4 act on equal names. Swap
8 interchanges the two orders. These involutions preserve their union
in both directions, excluding every other precursor on that layer.
The [registered turn](../../SPEC.md#release-and-detection) has
off-diagonal magnitude $g=\pi/4$. Rightward $E_8=-q_9$ in thirds
changes from 0 or 3 to $-1$, so the change of squared field
$\Delta=E_{8,\mathrm{out}}^2-E_{8,\mathrm{in}}^2$ is $1$ or $-8$.
With all common phases removed, the hop probability in either direction is

$$
h=(g\sin r/r)^2,\qquad r=\sqrt{g^2+(\Delta/216)^2}.
$$

At 2 only inside is possible among hits, hence $O_3=h I_2$ even
with arbitrary colour correlations. Parking link 8 gives zero. A sharp
mixture with the same count-2 words also predicts this first transfer.

Now allow any mixture with no coherence between positive and weak
on 9 at any one of counts 3–6, even if that count varies between
components. Until 7 no intervening gate changes this bit. Thus

$$
O_7=h I_6+(1-h)O_6\le\max(h,1-h)(I_7+O_7).
$$

The sum is conserved through that visit. This test needs **only the
count-7 reports** and independent contact calibration. The excess is
above .00398 N and .00832 P. Even allowing $.499\le h\le.501$ and
.001 absolute error per terminal rate leaves excess above .0029.
These are required precisions. The control copies only the positive
bit at 9 immediately after 3 and forgets the answer. It preserves the
count-6 rates yet restores the incoherent formula.

The [first visit can calibrate the second](../row_04/WAIT_CLOCK.md#one-guide-checks-another).
Using only the four terminal tagged rates at counts 3 and 7 bounds the
normalized coherence before 7 from below by .360 on N and .663 on P
at .001 precision per rate. The separate twelve-home calibration
strengthens these bounds to .479 and .737 under its stated assumptions.

This detects interference between the two charge orders. The detector
cannot tell whether separated names will escape or remain bound.
An independent breakup threshold, work for changing contacts and a
sustained comparison with separated carriers remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
python -B -m "$p.outward"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_outward"
~~~
