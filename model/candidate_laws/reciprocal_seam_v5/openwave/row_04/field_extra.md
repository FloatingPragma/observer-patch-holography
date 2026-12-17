# Three independent displacements on a four-home path

**2b · Public locations.** Use observer 0's complete two-step neighbourhood
in the [archived registration](../world/lens_archive.md). Add 1597150000
to the short names. A local question suffices to specify each detector.
Read the first arrival count, receiving slot (3 for self) and opening load.
The four triples below are unique in that neighbourhood. No other origin can
arrive within two steps. The names allow checking the data, but neither an
address bit nor a private placement bit chooses a site.

| Home | Question | Ordinary coordinates | Doubled coordinates |
|---|---|---|---|
| 785 | 2,0,2 | (0,2,2) | (0,2,2) |
| 1106 | 1,0,1 | (−2,0,0) | (−2,−1,0) |
| 1118 (observer 0) | 0,3,2 | (0,0,0) | (0,0,0) |
| 1119 | 1,1,1 | (0,−2,0) | (0,−3,0) |

At observer 0 the wide charts agree with these entries. Other receivers
translate them. The absolute determinant of three successive differences
is **8 or 12** in all 28 views. Equivalently, displacements from 1106 to
the other three positions are independent. In the ordinary view 1104
overlaps 785 but arrives later. Hence the extra public comparison matters.
This uses the named local appointments, with no assertion that an
unaddressed detector summing all signals at one coordinate suffices.

Each receiver can also use its **own first count and projected triple**
in its chosen view. The [World inverse](../world/frames.py) then fixes
the lifted point and hence the first count at observer 0. Any competing
origin must therefore lie in the same two-step ball. The [check](test_field_extra.py)
distinguishes all nine homes there by this pair in every one of the
28 views. These counts identify openings. The later trial uses local
visits to those registered homes.

**1 · Which release is available?** The archived terminal loads are
**2,1,2,1**. That shot fails. The following is a conditional prediction
on fresh repetitions of its sharp initial inputs, unchanged enrolment,
and the [v5 primary](../../SPEC.md#primary). Require two incoming singles
at 1106–1118, four terminal singles on the path and terminal doubles at
all five exits 787,796,1107,1113,1117. The [calculation](field_extra.py)
closes the nine local lists under every earlier encounter, 41 offers
on 38 homes. It propagates the sum of the two incoming loads, rounding
half up or half down with equal weights, and drops a load only at its
last use. This is the exact load marginal of the registered write for
every input pair. The probability including all refusals is **205/262144**.
No subsequent position measurement selects the sample.

An independent [41-offer check](test_field_extra.py) propagates the sharp
labels and the three internal link readings. For diagonal primary
outcomes the branch weights add. With the retained reports, an exchange
is reversible and each strict output has a unique input. This calculation
does not copy the labels during release. Dropping only the incoming
guard admits three more path words, $(1,4,5,2)$, $(1,4,4,2)$ and
$(5,4,4,2)$, all with the same three zero internal readings.

* 1106 enters 1106–1118 single only by retaining its lower at the earlier
  contact with the double 785. For 1118 to enter single it must have
  exchanged its double with 1113, which still had its neutral upper after
  meeting single 1115.
* 785 next meets double 796, then must exchange its double with single
  787. That single retained its initial positive charge at its only
  previous offer with 784. The latter started double and had met only
  single 22096.
* 1107 and 1119 enter their path contacts as original singles. The final
  check at 1119 excludes a move to it from double 1117. Thus the four
  charges are **(+1,−3,0,+1)** in thirds, and the three internal link
  readings are unchanged at zero. All external exits are blocked.
  Starting charges use the sharp preparations and electric calibration,
  information additional to the opening journals.

**2a · A terminal forecast.** Supply activation of this whole component
and a fixed exterior. Keep the primary reports. Repeat 785–1106,
1106–1118, 1118–1119 in order, with no intermediate detector. Their
priority ranks 8,15,19 determine order only. A complete list earns
respectively 1,2,2,1 further local visits. On fresh stopped copies ask
for the unique negative charge. Equivalently add the signed changes of
incident internal fields to each starting charge. At 785 alone the hit
means an outward change of −4. No colour resolution is needed.

For a first encounter on an unused link with charge difference $j$ the
hop probability is $p_j=(g\sin w/w)^2$, $g=\pi/4$,
$w^2=g^2+(j^2/216)^2$. Other links supply a common phase within that
two-order block. From the single sharp launch there is no recombination
on this first list. With $a=p_4,b=p_3$ the respective negative-charge
rates are

$$
(a,(1-a)(1-b),(1-a)b(1-a),(1-a)ba)
\simeq (.499046,.250628,.125402,.124924).
$$

Copying only the first answer at 785 and discarding it preserves these
rates. At its **second** visit that control gives .375045 instead of
.595109. The [native calculation](test_field_extra.py) checks all nine
sharp positive-colour assignments. Per-rate errors below .11 separate
the two second-visit predictions. Repeating the comparison also needs
enough accepted starts. No such sample is claimed. The result concerns
a distribution over one bent path, not three freely selectable axes,
a velocity, a proper distance or autonomous activation.

## Reproduction

Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [twelve additional records](field_extra.json) use
[the same indexed reader](../world/lens_archive.py) with radius zero
at the twelve listed homes. They complete the predecessors outside the
[central extract](../world/lens_archive.json). From the repository root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_extra"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_extra"
~~~

## Reading the playback

The [three frames](field_bend.json) are conditional terminal probabilities
at activation and after one and two lists. Each frame is tested on fresh
accepted trials. The endpoint observers count one incident contact per list
and the two inner observers count two, directly from the three listed pairs.
The seven `counts` per home locate its original report and do not time this
continuation. The copied arm stores one unread yes/no answer at 785
immediately after its **first** contact. The projector commutes with the
remaining two turns of that list because they leave that endpoint fixed.
There are no later copies.

The main series repeats the sharp initial preparations at 787,1106,1113,1119,
which supply labels (1,5,4,2) to the accepted path. Distinct positive colours
are a preparation calibration. The load and electric reports alone cannot
certify this distinction. Keeping both positives the same preserves every
first-list rate and both second-visit results at 785. It changes the free
second-list probability at 1106 from .201030 to .216641. The file supplies
that separate control without choosing a mixture. The [interval replay](test_field_bend.py)
checks both series to within $6\times10^{-14}$ for all nine sharp positive
assignments, independently adding amplitudes at equal words, fields and
copy answers. This bounds arithmetic error only.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_bend"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_bend"
~~~
