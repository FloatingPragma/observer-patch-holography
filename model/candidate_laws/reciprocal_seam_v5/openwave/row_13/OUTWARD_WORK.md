# What does opening the last contact cost?

**OW-13 · 2a.** On the [outward ten](OUTWARD.md), contact 8 can
transfer a tagged positive to the tenth home while the contact's net
generator contribution is **negative**. The exchange and electric
readers give the same balance on separate copies. A permanent receipt
that resolved the first electric change perfectly would spoil the
second interference test.

[Replay](outward_work.py) · [Rates and contributions in billionths](outward_work.json) ·
[Checks](test_outward_work.py)

## Two readings of the same visit

**2b.** Use the [seven receivers' ten addresses](../baryons/GUIDE.md)
in v5 Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Supply the same N and P line preparations, common load tape, coherent
links, isolation and terminal analysers as in the outward test. These
are simulated follow-ups. The holders count (6,2), (7,1,5), (4,8,0),
(3) by left seat including waits. Keep the electric link in the parked
control but omit exchange 8. At counts 2,3,6,7 use fresh copies for
each of two questions at 1557806850 and 1557806862.

* Record the squared cut $U=E_8^2=q_9^2$ in thirds squared. The last
  home alone can report this as 0, 1 or 9.
* Ask for the odd sign $A=(1-S_8)/2$ of the flux-dressed swap,
  without first reading the two charges. This joint analyser is supplied.

Transfer $g,\chi,\lambda$ per matched write from the separate
[waiting-clock calibration](../row_04/WAIT_CLOCK.md) at 1597150790
and 1597150796. Use the short branch and the positive relative sign
tested there. Nominally these are $\pi/4,1/108,1$. This assumes the
same coefficients across appointments. It needs no common time origin.

**1 → 2a.** The [active term](../../SPEC.md#release-and-detection)
$H=2gA+\chi U$ commutes with the other terms of its layer. Write
$J=H-\lambda\chi U$ for its change from idle. Opening adds $J$
and closing removes it. Use the means just before (−) and after (+)
the active turn. Conservation on this visit gives two tests,

$$
2g(A_- - A_+)=\chi(U_+ - U_-),\qquad
W=J_- - J_+=\lambda\chi(U_+ - U_-).
$$

Units are generator radians per write. This is a difference of means,
without any joint measurement of noncommuting signs and charges.
In particular $A_-$ alone prices turning on, not the net visit.
Separate activation and removal terms use the specified zero of $J$.

No idle step changes the cut. Thus through **any** number of completed
visits the net $W_8$ telescopes. Write $p$ for the terminal probability
of positive at 9. On N the initial square is 0, on P it is 9, giving

$$
W_8^{N}\ge\lambda\chi p_N,\qquad
W_8^{P}\le-8\lambda\chi p_P.
$$

This uses only Gauss balance, the initial companion and the allowed
inventory. It permits entanglement and arbitrary returns. One terminal
mean on 9 suffices for the net on this link. Summing the identity over
all links gives the change of the full idle electric term, with all
contacts off at both ends of the account. This includes changes of
other visits caused by making link 8 available.

## Controls at the two openings

For the [inside and outside events](OUTWARD.md) use their **union**
as an additional flag. The sign setting checks the last pair's
unordered stock names jointly with its odd sign. Never ask which
order on that copy. The flag commutes with the visit, so the tagged
contribution per launch is $\lambda\chi\Delta(O_+-O_-)$ where $O$
is the outside hit rate and $\Delta=1,-8$ on N,P. The tag need
not persist between visits. Only the unrestricted balance telescopes.

| Arm and stop | Positive at 9 | Last visit $W$ | Tagged part | Net link 8 | Net all links |
|---|---:|---:|---:|---:|---:|
| N 3 | .39020 | .006513 | .000077 | .006513 | .006513 |
| N 7 | .65805 | .002727 | .000056 | .009240 | .012827 |
| N 7 flip | .22650 | .001227 | −.000018 | .007740 | .011326 |
| P 3 | .45642 | −.037268 | −.000978 | −.037268 | −.037268 |
| P 7 | .85347 | −.031684 | −.000862 | −.068952 | −.072085 |
| P 7 flip | .26072 | .010168 | .000372 | −.027100 | −.030233 |

The parked values vanish at both dates on these lines. As a supplied
phase control, negate the positive component on 9 just after count 6.
It commutes with that layer's generator and preserves every sharp rate
there. It reverses both tagged signs at 7. The flip apparatus is
unpriced. Alternatively, copy the name at seat 7 after closing the
sixth layer. This dephases that name, yet leaves both readers unchanged
through 7 since no contact in the next layer uses that seat.

At the nominal coefficients the last-visit signs survive .005 error
per squared mean or .0001 per odd rate. For tagged contributions use
.0005 per outside rate or .000004 per tagged odd rate. These are
required resolutions. The [clock bounds](../row_04/test_wait_clock.py)
at $10^{-7}$ calibration precision keep both gains and the waiting
multiplier positive. In particular, errors .0000021 on $g$ and
.0000036 on $\chi$ together with the squared-mean errors above
give less than .000081 error predicting $A_- - A_+$ from the electric
difference (magnitude at most 9 before scaling). Including the two
odd readouts gives a .000281 comparison tolerance. The smallest
active contrast in the table exceeds .00078.

## Can the supplier keep an exact bill?

At 3 a perfect record of the electric change fixes whether 9 is
positive. If retained and never erased or used again, it destroys the
[coherence needed at 7](../row_04/WAIT_CLOCK.md#one-guide-checks-another).
More generally suppose this record only attaches a normalized pure
pointer indexed by the change. On the tagged orders at 6 the pointers
are those for the positive and original companion at 3. Their overlap
multiplies the cross term, whose normalized size before recording is
at most one by Cauchy. The transferred bounds therefore require overlap
above .479 N and .737 P. Even an optimal equal-prior binary reading
succeeds below .94 and .84 respectively, using the two pure-state
bound $(1+\sqrt{1-|\langle a,b\rangle|^2})/2$.

An independent supplier would have to show its opposite change on
the same calibrated account, including activation losses and any
extra controls. A common additional apparatus expenditure is invisible
to the matter records. The simulation establishes neither a battery
reading nor a breakup threshold. It leaves sustained escape, [the
companion reference](../baryons/REACTION.md) and absolute masses open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave
.venv/bin/python -B -m "$p.row_13.outward_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.row_13.test_outward_work" "$p.row_13.test_outward" "$p.row_04.test_wait_clock"
~~~
