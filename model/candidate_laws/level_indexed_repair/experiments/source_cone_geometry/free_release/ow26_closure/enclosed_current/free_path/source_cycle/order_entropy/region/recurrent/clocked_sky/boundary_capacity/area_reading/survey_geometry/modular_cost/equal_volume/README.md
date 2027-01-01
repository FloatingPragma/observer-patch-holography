# The same work volume gives different reply counts and entropy costs

**2a and 2b · OPH-15 and OW-26 · Level 2 apertures.** Observer 0
pays 33 exactly 987 times in each trial. In one tree 33 answers
**376** times, in the other **432**. Six work distances predict
both counts and how often 0 and 7 will record each pair of last
doors. The squared work volume, number of homes and number of legal
lists agree. The two sets of distances differ even after relabelling.

[Fixed-volume entropy bound](GAIN.md) · [Plan and replication](PLAN.md) · [Signed records](books.json.gz)
· [Independent reader](read.py) · [Native replay](acquire.py)

## Two surveys and a separate test

Use the induced contacts among ten active homes. Keep three spokes
from 0 to 7, 33 and 65. All omitted doors go to collector 640.

* **A** adds chains 33–38–35 and 65–128–135–132, with leaf 97 at 128.
* **B** adds leaf 96 at 33 and chain 33–38–35–56–63–60.

Each home starts with one unit. Put the plus label and 10,800 extra
units at 7. Let all payments clear. Compared with [MIXED](../MIXED.md)
the feeder outside 7 is removed. We change the active branches,
keeping the service law and funding fixed. On separate copies each
of 0, 7, 33 and 65 spends $q=5613$. On an untouched copy give 7 one
unit at a time with clearance between grants. Three extra admissions
after the first 5,613 ensure a subsequent receipt at 0 even for its
last scored issue. All readings use local journals. The laboratory
supplies the openings, copies and admission schedule.

Write $N_{ij}$ for issues at $i$ when $j$ buys. For edges in order
0–7, 0–33, 0–65, 7–33, 7–65, 33–65, the squared work lengths
$(N_{ii}+N_{jj}-N_{ij}-N_{ji})/(3q)$ multiplied by 5,613 are

| Tree | Six measured values | $5613\det C$ | $5613Q$ |
|---|---|---:|---:|
| A | 3187, 3273, 3291, 4016, 4070, 4328 | 761 | 4899 |
| B | 3187, 3393, 3187, 4360, 3742, 4360 | 761 | 4915 |

Here $C$ is the Gram matrix of the three spokes at 0 by the cosine
law. Its determinant gives squared parallelepiped volume. $Q$ is
the sum of the three principal two-by-two minors, the squared
parallelogram areas. The spectra differ since $Q$ differs.

## From six readings to two observers’ answers

**Finite implication.** With restored holdings and whole door turns,
each of the four survey columns satisfies $(3I-T)N_{\cdot j}=3q e_j$,
where $T$ is adjacency. Eliminate the branches as in the
[mixed-area proof](../MIXED.md#why-the-same-readings-determine-an-entropy-cost).
For distinct spokes $i,j,k$ the passive reply fraction is

$$p_i=C_{ii}-C_{ij}C_{ik}/C_{jk}.$$

Indeed $p_i=1/(3-\sum p_{\rm child})$ from turn balance, starting
at $1/3$ at a leaf. The same recursion counts the proportion of
legal branch lists whose root last paid its parent. In a tree a
legal list of last numbered doors excludes mutual payments. Pointing
from 0 into branch $i$ rules out precisely that fraction of its
completions. The entropy cost relative to 0 pointing to 7 is
$-\ln(1-p_i)$, provided the observed frequencies reproduce the
relative completion counts. This last premise needs a check.

**Measured premise.** On the serial copy, 0 counts the next payer
after each issue to 33 or 65. An answer comes from the child,
otherwise from 7. At each entrance, before the new grant, take
the last numbered issues of 7 and 0. Match the two books after
the run using grant positions and paired directed tickets. There
are eight allowed pairs. Two have 0 pointing to 7 and three each
have 0 pointing to 33 or 65. The two collector doors at 7 remain
distinct. The table gives frequencies per allowed pair.

| Tree | Answers per 987 at 33, 65 | Pair counts toward 7, 33, 65 | Costs toward 33, 65 in nats |
|---|---|---|---|
| A | 376, 385 | 987, 611, 602 | $\ln(987/611),\ \ln(987/602)$ |
| B | 432, 329 | 987, 555, 658 | $\ln(987/555),\ \ln(987/658)$ |

The reader enumerates all $3^{10}$ lists per tree. The 16,839
legal lists split into three cycles of 5,613 under a single grant
at 7 followed by clearance. Every cycle has exactly the stated pair
histogram. The signed continuations each traverse one entire cycle.
Thus even an unknown mixture of complete cycles gives these same
two costs. The full list distribution can still depend on the cycle.

The pair entropy over equally counted entrances **falls by
0.002322246826 nats** from A to B. In each of three matched pairs
of cells, counts 611 and 602 become 555 and 658. Their sum stays
fixed and the split becomes less even, proving the sign by strict
concavity. The pair entropy discards the entrance index. Conditioning
on a clock that identifies the entrance or sampling a partial cycle
defines a different question.

## Controls and scope

Seed 1477 with ordinary priority was exploratory. The plan fixed the
predictions before the reversed comparison and seed 1901 at both
priorities. All eight trials agreed in both traversal orders. All
32 full purchases close in whole turns. None of the 32 controls at
$q-1$ do. Counts and rational geometry are exact on this domain.
The decimal entropy difference is rounded. This finite change at
fixed work volume does not establish a proper area law, its
differential coefficient, or an acceleration.

Run `python3 -IBS read.py` here for the checks without simulator
dependencies. Run `python3 -IB acquire.py` in the simulator environment
to reacquire and compare every signed word. The reader pins the plan
and the decompressed archive by SHA-256.
