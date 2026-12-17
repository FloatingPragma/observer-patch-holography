# A second pair selected before the charge test

**1 · Substrate.** The complete enrolled component visible to the seven
receivers cannot itself be a release tree. Journals travel along enrolled
links, so every shared origin connects to observer 0. Its
[central catalogue](../../cloud/receipts/level202-r13952/catalogue/central.json)
already contains the cycle 1118–1113–1115–1114–1117–1119–1118
(add 1,597,150,000). Instead test the **entire connected component**
through a specified contact after excluding residual doubles. This is
the largest local choice retaining every enrolled link between the
remaining stocks. Starting that release is still a supplied operation.

**2a · Observer test.** A public input and a signed current identify such
a component on the opposite side of the survey. One holder's charge
distinguishes free exchanges from an early unread measurement in
**every three consecutive stops**, including arbitrarily late ones.

[Eleven records](strict_component.json) · [Calculation](strict_component.py)
· [Controls](test_strict_component.py) · [v5 rule](../../SPEC.md#release-and-detection)

## 2b · Select from local orders

Use the [shared openings](../world/README.md) of Level 202 job
`20261216-v5-r13952-02`, seed 2026120202, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
For the rest of this note add **1,565,594,000** to each name. All seven
receivers recover the eleven reports in each of the four charts.
The ordering below comes from separate service records. It cannot be
read from initial loads and delivery times alone.

Begin with B's own zero count (273). Follow B's first contact to 284,
then that home's second to 287. Twice follow a first contact, reaching
286 then 281. Twice follow a second contact, reaching 283 then 282.
Require 281 and 283 each to have only two services, meeting one another
last at 281 and first at 283. This specifies a candidate before any
terminal colour, field or return is read. The rule was chosen
retrospectively. The two other neighbours, 286 and 282, must finish double.

## Which records certify the component?

Close the four endpoint histories backwards under earlier offers. Include
287's next public report after 286. This needs nine services at nine
homes. The two remaining homes locate the route. Numbers in parentheses
are service ranks, never elapsed times.

* 281 and 286 open double and vacant and split on their common first
  service (4). The two singles have labels 4 and 5 in either order.
  At 286 a single meets single 274 (5), then double 287 (6).
  **287 enters its next contact single** (12) exactly when 286 finished
  double.
* 282 starts single and stays single through its contact with 285 (11).
  Earlier offers 277–298 (7) and 277–285 (10) were single against single.
  The archived starting charge at 282 is +1 in thirds.
* At 281 the new single meets double 283 (22). **283 reports +4** on
  its last link to 282 (24) exactly when 283 kept the double at 22
  and took the positive single at 24. This leaves the strict product at
  281, zero internal field and a double at 282.

The recorded shot passes. The sharp labels on 286,281,283,282 are
6,5,2,6. It grants neither a sibling measurement nor a later visit.
On fresh copies with the same initial labels, three independent fair
placements must agree, so the success probability is **1/8**. Reading
+4 alone accepts a further 1/8 with the wrong outside neighbour at
286. Conversely even the full public incoming-load history cannot tell
whether the last placement worked. The two 1/8 branches agreeing on
the first two choices have identical public histories, since 24 ends
both lists. One extra bit suffices here, the test of the recorded +4.
For an initial 4 or 5 at 282, both doubles can still form, but this
particular detector never passes.

## A three-stop bound for one holder

After the two checks, keep the exterior fixed and repeat the only
internal link on fresh copies. Count continuing 281–283 visits.
At each chosen terminal stop 283 asks for its charge. Score failures
of the initial checks as zero. Both holders remain single, so readings
0 and −3 identify the respective strict products. Initially 283 holds
the positive single. No seed, colour analyser or intermediate position
readout is used to predict its later answers.

The two orders carry fields 0 and $j$, with $j=1$ or $4$. The active
generator has off-diagonal $-g=-\pi/4$ and diagonal difference
$j^2/108$. Thus with $w^2=g^2+(j^2/216)^2$ and $a=g^2/w^2$ the
conditional probability of seeing the product at 283 is
$P_n=a\sin^2(nw)$. The archived orientation gives $P_2=0.9911351$
on a follow-up. The other gives 0.9999653. The two branches have
different total pair charges, so even if the strict orientation stays
coherent, these charge probabilities combine without a cross term.

For any $n\ge1$ consider stops $n,n+1,n+2$. Consecutive changes are
$a\sin w$ times two sines spaced by $2w$. The sum of their squared
sines is at least $1-|\cos 2w|$. Here $\pi/4<w<\pi/2$, so the larger
absolute change is at least $a\sin(2w)/2>0.4955$. Whatever the common
orientation weights, one of the two charge channels has conditional
weight at least half. The maximum change across both channels and both
steps therefore exceeds **0.4955/16** per attempted launch.

Copy and forget the order at visit one instead. This preserves the
first-position rates. Later probabilities become
$P_1+(1-2P_1)P_{n-1}$, bounding every such change by **0.0019/8**
per attempt. Absolute errors at most 0.007 on each of the six
frequencies still separate the cases at 0.015. These are computed
bounds under repeated matched preparation and terminal access, not
sampled return data. They assume the stated work supply, no additional
path records and the same calibrated gate at every visit. No independent
binding, proper lifetime or autonomous trigger follows.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.strict_component"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_strict_component"
~~~

The optional `extract()` reads eleven indexed rows from the mounted
material files and [seven-way join](../../research/holography/receivers/stream.py).
It checks the manifest and can be compared directly with the JSON.
This bounded comparison does not rehash the full arrays.
