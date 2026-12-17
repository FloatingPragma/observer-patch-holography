# One boundary owner predicts an interior birth rate

**2a · A held charge reading.** Using just three incoming loads at
two successive visits, 1106 can predict a strict split at the disjoint
contact 1114–1117 with probability **3/8 or 1/4**. The prediction
survives selection by the joint observations of all four boundary
owners. Two controls distinguish a change in frequency from a change
in the exchange phase.

[Direct replay](interior.py) · [Counts and probabilities](interior.json) ·
[Tests](test_interior.py) · [Release convention](../../SPEC.md#release-and-detection)

## A comparison on the complete 15-home panel

Use the [15 homes](ELIGIBILITY.md) admitted by the [receivers](frames.py),
Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot zero, manifest
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to short names. Repeat the opening from the first
catalogued loads and charges with positive colour 1 and all links zero.
The archive itself reports a tie at 15. The following probabilities
refer to fresh simulated copies.

The [overlap](LENS.md) within three contacts of both 1115 and 1118 has
ten homes. Its relative crossings 5, 6, 9 involve 785, 796, 1106 and 1107.
Let $R$ comprise the paired incoming loads and signed field changes
on their incident contacts 5,6,7,8,9,11,13,14 plus these four homes'
terminal labels. Keep private collars private. The trial does not
require a simultaneous slice or any reading on the birth link.

At its second primary visit, 1106 reads both incoming loads on contact 8
with 1118. Let $x,y$ indicate a single at 1106 and 1118 respectively.
At its third, contact 9, 1106 reads its own incoming single bit $z$.
The next service of 1118 is contact 10 with 1119, a single. Since
contact 8 redistributes singles and doubles,

$$
 I_{10}=x+y-z,\qquad B-y=3-I_{10},
$$

where $I_{10}$ indicates two singles entering 10 and $B$ counts
incoming singles at **both** ends of all three crossings. For the
second equality, contact 5 has one single. It leaves $x$ on the side
that next visits 8 and $1-x$ at contact 6. Contact 9 contributes
$1+z$. The correction $y$ vanishes on the usual $E_4=+3$ selection.
Without it the unguarded raw count need not work. At visit two alone
the public record with loads 12 at 8 and zero signed changes at 5 and
8 still allows both $I_{10}$ values, each of weight 2048/16384.

Let $D$ denote incoming 02 on contact 15. This is the only possible
strict split. It needs 1114 to remain empty at 2 (probability 1/2)
and 1117 to retain its double at 12. The latter is certain if 1119
received the double at 10, otherwise a fair decision. At 10 a double
goes to 1119 with probability $(1-I_{10})/2$. These fresh decisions
at 2, 10 and 12 cannot affect $R$: the 2 branch continues only
to 15, and the 10 branch only to 12 and 15. Thus

$$
 \Pr(D\mid R)=\frac{3-I_{10}}8=\frac{B-y}{8}.
$$

The exact test checks all **126** distinct reports, and separately
all **48** under $E_4=+3$. The mean birth rates are $5/16$ and $11/32$,
respectively. Any reweighting by $R$ alone preserves the conditional
prediction. On the guard, changes selected by $I_{10}$ alone also
meet the [signed pulse](rim.md) hypotheses. There the birth rate is
$1/4+3F/(4p)$ in terms of the one-visit pulse and conditional hop.

## The full primary list changes the birth probability

Home 1114 also meets 1161 after panel contact 2 and before 15.
Shot zero records two singles at this extra appointment. On fresh
copies it can remove or supply a vacancy. The [exact replay](test_interior_archive.py)
closes the birth, the guard and the three crossings under earlier local
visits, obtaining 26 contacts. It checks every opening load in the
seven receiver views using the [four-ball extract](lens_archive.md)
and [two additional homes](interior_archive.json), 1143 and 1149 in
the same indexed format. Their receipt SHA-256 is
`c2a24a17e0f435fd40e644e2f9acf366783c1ebf8073d68d76abdd32d4af2243`.
Only initial loads and enrollment with local order enter the prediction.
Equal loads stay, odd totals split fairly and strict splits leave two
singles. Thus the replay can sum over internal labels and private bits.

For every three-load report at 1106 and either guard result, 1161
enters with load 0, 1 or 2 in proportions **65, 182, 9** out of 256.
Its prior contacts are disjoint from the panel. Home 1114 enters
vacant or single with equal chances. Accordingly its vacancy chances
after this meeting are 3/4, 1/4 and 0, averaging **377/1024**.
The double at 1117 still has independent conditional probability
$(3-I_{10})/4$. Hence the full-list birth probability is
$377(3-I_{10})/4096$, averaging **1885/8192** overall and **4147/16384**
on the guard. These are retrospective comparisons of fresh records.
The stronger conditioning on $R$ and the rates below refer to the
isolated 15-home panel.

## A held phase test and two ways the relation can fail

On a fresh copy score zero for a nonbirth. On a birth retain both
orders and isolate only 1114–1117 with fixed exterior. Ask if 1114
has label 5 after the pair's first continuing comparison. Compare
against copying the output link of the primary before release, with
the copy unread. The simulator groups amplitudes by exterior word,
all earlier links and the full retained tape. Each of 386 strict
groups contains equal and opposite amplitudes on $(45,0),(54,-3)$.
Each admits the same two-order test. No unresolved double is released.

Use the [separate calibration](../action/README.md) with
$d=9χ/2$, $w^2=g^2+d^2$, $p=g^2\sin^2(w)/w^2$. In this order the
initial contact generator is $(g+d)I-gX-dZ$. The first hit is
$1/2+dp/g=0.5265098063$ on the minus combination and $1/2$ on the
copied mixture. Their mean generator difference is $g$. Therefore
with $b=\Pr(D)$ the all-start hit contrast is $b dp/g$, and the
inferred initial contact contribution changes by $b g$. At the unguarded
15-home panel reference these are **0.0082843145** and **0.2454369261 radians per
matched contact**. All public boundary reports, $I_{10}$, birth
frequency and the initial sharp order frequencies can remain equal
while this contrast changes. The absolute generator offset is invisible.

**A different hidden selection.** Hold $I_{10}=0$ and separately
take $E_{10}=0$ or $+4$. Both occur equally often within every such
$R$. Now $b$ is $1/4$ or $1/2$, respectively. Alternatively selecting
the $+1$ outcome at 2 removes every birth while retaining the entire
distribution of $R$ and $I_{10}$. Neither control needs a choice
based on a future reading of 15.

**2b · Limit.** The boundary predicts a rate under specified sampling.
It fixes neither a per-attempt birth nor a transferred action under
arbitrary interior instruments. The numbers do not establish a proper
area, an absolute rest price or a common physical duration.

From RER run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.world.interior`
and `python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/world/test_interior*.py`.
