# How much of one minimum reaches the other?

**OW-14 · 2a.** Open just the companion contact once on the
[parity-selected lines](SELECTOR.md). The last holder can change
the nine's charge. Even among those changes, **less than .32%**
reaches the other minimum in either direction. A coherent comparison
on separate copies measures the overlap needed for that inference.

[Calculation](bridge.py) · [Receipt](bridge.json) · [Checks](test_bridge.py)

Use the [registered ten](../baryons/GUIDE.md) in the seven-receiver
World, shot zero of v5 job 20261216-v5-r13952-02. The receipt repeats
the manifest digest. These are simulated follow-ups. Use the same
[exact line inputs](README.md) as the stationary profile trial, with
cumulative fields in thirds, zero exterior, faces and shortcut held.
The [selector checks](test_selector.py) reproduce their five shell
means, the three-tag rates and the sweep prices. The loose acceptance
threshold alone does not give these exact inputs.

## The local comparison

The holders count A (6,2), B (7,1,5), C (4,8,0), D (3) including
waits. At C, 1557806850 and 1557806862 use contact 8 once. Elsewhere
keep the nine-home calendar. Stop independent copies at B to ask
$E_7=3$, then at C on other copies to ask for a switch of $E_8$
between 0 and 3. Include every launch. The [two-cut
comparison](../baryons/REJOIN.md) identifies the local crossing.

| Launch | Pair at B | Switch at C | Other minimum given switch | Held price after switch |
|---|---:|---:|---:|---:|
| N to P | .069642 | .034800 | .003053 | 6.66745 |
| P to N | .083061 | .041505 | .002559 | 5.35998 |

Only 54 can switch to 45 on N and conversely on P. At C the other
visits preserve these orders and act identically on the first eight
homes for both arms, with the last-link factor removed. Thus even
without a phase reference the switched component overlaps the target
with squared magnitude at most its pair rate, below .084. A local
rotation on the last pair alone cannot improve this ceiling while
preserving inventory and leaving the rest of the apparatus untouched.

## The part accessible to interference

Write $x,y$ for the unnormalized vectors of the first eight homes and
their links on the 54 and 45 branches just before C. Their squared
norms are the pair rates $a,b$. The common hop probability $h$ is
the N switch rate divided by $a$. This predicts the P switch rate
$hb$. The direct local calibration gives the same $h=.499698$.

Supply equal coherent launches $(N+zP)/\sqrt2$ including the links,
with no distinguishing record. Let $p(z)$ be the frequency of $E_8=3$
at C. As in the [terminal phase comparison](../../../reciprocal_seam_v4/openwave/row_15/nine_meter.md),
measure
$$
J=\tfrac12 |p(1)-p(-1)+i[p(i)-p(-i)]|=.00729015 .
$$
Only 54 and 45 can interfere here. The transmitted and retained
amplitudes have moduli $\sqrt h$ and $\sqrt{1-h}$, so
$J^2=h(1-h)|\langle x,y\rangle|^2$.
The probability per launch of reaching the opposite minimum is
therefore $J^2/(1-h)=.00010623$ in **both** directions. Divide by
the observed switch rate for the conditional weight. This measures
how well the rest of each preparation matches, independent of any
choice of phase origin. Parking 8 or recording the launch label
kills the fringe. Without coherent inputs such a null would not
bound the overlap. Synthetic orthogonal and parallel inputs in the
tests have identical switch rates.

## A held energetic consequence

For error $\epsilon=.0001$ on each raw frequency increase $J$ by
$\sqrt2\epsilon$, increase the N switch rate and decrease $a$ when
bounding $h$ above. Divide the resulting upper direct probability
by each switch rate reduced by $\epsilon$. The caps are .003196 and
.002678. This assumes the two calibrated lines and the specified
coherence, with errors referred to those ideal trials.

On separate single-line launches retain the switch flag, finish D and
park 8 again without removing its electric price. In the resulting
arm let $d_0,d_1$ be its lowest two stationary prices. For conditional
target weight at most $r$, the [conserved price](SWEEP.md#what-survives)
is at least $d_1-r(d_1-d_0)$. Allowing .0011 per calibrated line
as in [ORDER](ORDER.md) gives floors **3.982 N to P** and **3.508 P
to N**. The final column above predicts the actual conditional means
in radians per sweep. Test with the [finite random delay](UNIFORM.md),
squared cuts and supplied odd analyser on fresh flagged copies. The
delay allowance is .0031 per conditional mean before sampling errors.

The excitation above the destination minimum cancels any constant
within that arm. A common net-charge price also vanishes on the full
neutral ten, including during the coherent trial. These are sector
excitation costs, distinct from [switching a contact](../row_13/OUTWARD_WORK.md).
An isolated nine's absolute price against its companion still needs
an [independent reference](../baryons/REACTION.md).

Rates use hundred-millionths. Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
python -B -W error -m "$p.bridge"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge"
~~~
