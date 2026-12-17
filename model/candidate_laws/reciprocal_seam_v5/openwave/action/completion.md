# Three disjoint reports predict a fourth exchange

**2a · Primary records and a terminal test.** On the [15-home opening](../world/ELIGIBILITY.md),
read the paired loads at contacts 7, 9 and 10. Under the common condition
$E_4=+3$, all three report unequal loads exactly when 790 and 796 can
exchange their two singles on contact 11. The three reporting pairs share
no home with the tested pair. This inference holds for any reweighting
of the supported sharp histories. Their joint entropy has a different
slope from the sum of the three marginal entropies.

[Direct replay](completion.py) · [Rates](completion.json) · [Checks](test_completion.py)

## A separate pair of detectors

Use v5 Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot zero,
manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to short names. The [shared records](../world/frames.py)
identify each home. These are simulated follow-ups with supplied
isolation and prepared stocks. The [primary](../../SPEC.md#primary)
visits each chosen contact once in registered order, with zero initial
fields. Each owner uses its own visits. Read all sharp outcomes and retain
unsuccessful trials.

Isolate four contacts of the opening using its original stock labels.
At 5, 785 and 1106 hold a double 6 and a single 5. At 8, 1106 meets
1118, originally another double. The final two reports come from
1106–1107 at 9 and 1118–1119 at 10. The waiting readers 1107 and 1119
start with singles 4 and 1 respectively.

Contact 5 delivers the single to 1106 with probability one half. In
that case contact 8 assigns it fairly to 1106 or 1118. Otherwise 8
sees two doubles. Thus the final two tests see a single on the first
side only, second only, or neither, with probabilities $1/4,1/4,1/2$.
Each test records 2 for two singles, otherwise 0 or 1 according as the
electric reading stays zero or changes. A double beside either reader
gives a fresh fair transfer bit. The joint reports are uniform over
the eight pairs other than $(2,2)$. Each trit has masses $(3,3,2)/8$.

The proof uses only this order and the four stock roles. On the central
panel there are five embeddings of the ordered fork “source–A, A–B, then
A–reader and B–reader in either order” with five distinct homes. On each
the replay supplies labels $(6,5,6,4,1)$ in role order. Only the 5,8,9,10
trial uses that assignment directly from the opening. These are separate
preparations and need no selection of earlier draws.

On fresh matched copies give the tested pair one isolated [free visit](../../SPEC.md#release-and-detection)
with its sharp terminal stocks and retained link. Count a terminal charge
change. A double precludes this visit and scores zero. In bin 2 the link
is zero, and independently [calibrated coefficients](README.md) predict
$p(D)=g^2\operatorname{sinc}^2\sqrt{g^2+(Dχ/2)^2}$, with $D$ the
change in squared field. The observed hits per start are $p(9)/4 =
0.1249245191$ and $p(16)/4=0.1247615663$ respectively. Thus the first
entropy derivative is $\ln(3/2)$ times the change in bin-2 probability,
or $4\ln(3/2)/π$ times the change in mean exchange action $gP(2)$ at
$g=π/4$. **Control.** Change only the 5 at 1106 to 1. The same eight
answers persist. The second reader now sees identical labels in bin 2
and records no exchange. The first rate changes to $p(1)/4$.

## The full opening

With $E_4=+3$, 790 holds 4 and 1118 holds 6 before contact 5. Exactly
one of the two sides of 5 receives label 5. Contacts 6 and 8 on those
sides distribute it among four homes. Each has probability $1/4$.
The four trits in order 7,9,10,11 therefore have one 2 and three fair
bits. There are 32 words of equal weight. All four tests concern the
**incoming** loads. In particular the missing 2 in the first three
determines the fourth. On 11 no later offer disturbs the two singles
45, so the predicted hit rate per guarded start is
$p(9)P(\text{no 2 in the first three})=0.1249245191$ at reference.
With only $E_3=0$ the same first three reports give 2,048 candidate
starts out of 8,192, of which just 1,024 permit this exchange.

For a chosen subset of $r$ trits let $a$ be the probability that it
includes the 2. At reference each atom with no 2 has weight
$(4-r)/(4·2^r)$ and each with a 2 has weight $1/(4·2^{r-1})$. Therefore
for every supported normalized perturbation and $r=1,2,3$,

$$
 dH_r=\ln((4-r)/2)\,da.
$$

The same entropy difference at finite displacement subtracts the KL
divergence from the perturbed register to its reference. The pair and
the full four-trit register are stationary. The slope for 7,9,10 is
$+\ln 2$ times the probability drift of the **omitted** 2 at contact
11, or $\ln 2/p(9)$ times its terminal hit drift. This result uses
joint matched reports. No spatial entropy or area assignment enters.

**Why retaining all later offers matters.** On 9 and 10 a subsequent
double can displace the waiting reader's single. Half the bin-2 words
survive in each case, giving terminal rates $p(9)/8$ and $p(16)/8$ for
the original exchange. On 9 a prior transfer into the waiting reader
can also be followed by a positive single arriving from 1105 at 13
and remaining at 14. This gives an additional $3p(7)/32=0.0468578754$
hits from terminal 41 at $E_9=3$. Its signed link jump is $+1$ versus
$+3$ for 54 at zero. Use the signed jump or the original trit to
separate them. These survival fractions require the original later
draws given each trit word. The disjoint prediction at 11 needs no
such assumption.

## A cut must count every exit

Follow one incoming single through a tree of splits against doubles.
At each internal contact the number of singles is conserved. Sum this
identity down the tree and cancel internal incidences. The first
outgoing readings across all branches contain exactly one single,
even when the branch visits occur at different local counts.
Consequently, if one reading is reserved as the test $I$ and the
others are the inside ends of the region's cut, their unweighted
count $B$ satisfies $B+I=1$ on each history. Here $I$ can be the
two-single test when the waiting reader always has load one.
More generally, with fixed contributions set aside, the sum counts
how often the realized single path meets the selected readings.
Constancy is equivalent to equal multiplicity on all attainable paths.

In the [full opening](../world/APERTURE.md) the split at 5 followed
by 6 gives the next readings of 785, 1106 and 796 at 7, 8 and 11.
The last two are precisely the inside ends of the region
$\{785,787,796,1104,1105,1106,1107\}$. Thus $B+I_7=1$ even before
the field selection.

**One missing exit.** In the isolated four-contact forks the source
has no later visit. For any connected region containing A and its
reader, compare the single ending at A with its staying at the source.
The first contact contributes a fixed count if cut. The A–B contact
can only add to the A case and B's reader sees no single on B in
either case. Thus the extra $I_A$ cannot cancel. For a region containing
B and its reader, compare B with the source. A cut at A–B reads B
before arrival. If A is inside, its own exit sees no single in either
case. Again the counts cannot cancel $I_B$.

Add just contact 6 to 5,8,9,10, with 796 initially a double.
For $\{785,1106,1118,1119\}$ the cut now reads 785 at 6 and 1106
at 9. Along with 1118 at 10 these exhaust the exits, so
$B+I_{10}=1$. The [test](test_completion.py) verifies every branch,
including after changing 1106 from 5 to 1. In both preparations
$P(I_{10}=1)=1/4$. With matching labels the exchange signal is zero.
The identity concerns incoming loads. It fixes neither an exchange
action nor a proper area.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.action.completion`
and
`python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/action/test_completion.py`.
