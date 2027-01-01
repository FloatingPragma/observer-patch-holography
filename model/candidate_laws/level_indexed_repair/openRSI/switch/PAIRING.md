# One bit from N exposes a hidden change of drive

**2a and 2b · Level 202, placements 5/1 and 6/−1.** Compare N's word through the first new receipt, including issues, with the next address that W, P and Z reconstruct. One bit from N already detects **both** ways the experimenter can change the pairing of donors while preserving the frequencies of each donor in each role and every address transition. Three receipts at N with the leaf address identify the actual pair every time. Either reading by itself is completely insensitive to both changes.

This is a comparison of records. W, P and Z keep only their joint addresses for the inference. Their full books contain more information. N keeps issues as well as receipts unless specified. The test measures which information a clock and detector preserve on this [driven preparation][drive]. It leaves a self-starting clock and its conversion to elapsed time open.

## What is held fixed

Use the [same commissioning and cuts][memory]. N (33358336) counts 14 new receipts per interval after its second lifetime credit. It registers the preceding address $x$ and outstanding issue class $b$ from the preceding seven-receipt prefix. W (32670721), P (33363969) and Z (33358343) match their own [signed current differences][leaves] to the registered address labels. They use their own words to find boundaries. Compare by interval number. No simultaneity is assumed.

Each command uses donor $d$ once and donor $e$ twice, with the other grants and corrections specified by the apparatus. Use arithmetic modulo three. The next address $y$ obeys
$$
 y-x=c_d-c_e,\qquad (c_N,c_W,c_P,c_Z)=((0,0),(1,1),(1,-1),(1,0)).
$$
The [replay](pairing.py) checks this on all 18 starts $(x,b)$ and all 16 pairs. For a distribution on pairs, the two donor marginals and the nine displacement probabilities are 17 linear readings of rank 14. Their common kernel is exactly
$$
 \Delta\pi_{de} = f(i_d+i_e)\quad(d,e\ne N),\qquad
 (i_W,i_P,i_Z)=(0,1,2),\qquad \sum_j f(j)=0 ,
$$
with zero change elsewhere. Each row, column and fixed difference in this three by three block visits each sum once. That gives two independent null vectors, exhausting the kernel by exact row reduction.

For example start with one ticket per pair. Keep the seven tickets involving N. In the remaining block keep just one chosen sum, with three tickets per surviving pair. Each of the three choices gives the same address process even for arbitrarily many independent commands, given the same first address. Any two choices have total variation distance 9/16 on commands. This equivalence concerns the address sequence alone. It does not include $b$ at successive boundaries. In the [earlier paired tour][drive] some address transitions changed.

## How much can a detector recover?

At a registered start choose a fresh pair. Give the 18 starts equal weight and set
$$
 \pi_{de}(\theta)=(1+\theta f(i_d+i_e))/16
$$
on the leaf block near zero, keeping the other seven probabilities fixed. This balancing is a **supplied experimental design**. All scores below are per window. For a specified nonzero $f$, let $U$ be its value on the chosen pair, zero outside that block. Full Fisher information is $I=3\sum f(j)^2/16$. If a report $B$ includes the registered start, the best precision for any fixed statistic $J(B)$ is
$$
 \sup_J\frac{(\partial_\theta\mathbb E J)^2}{\operatorname{Var}J}
 = \mathbb E[(\mathbb E[U\mid B])^2].
$$
Differentiate at zero. The derivative is the covariance with the conditional mean, which itself reaches the bound when nonconstant. In each group with the same report add the squared sum of scores divided by the group size, then divide the total by 288. The replay checks both diagonal terms and the cross term on $(1,-1,0)$ and $(1,1,-2)$. Thus each fraction holds for **every** direction.

| New receipts at N, with intervening issues | Fraction of $I$ at N | With the next leaf address |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 0 | 26/27 |
| 2 | 0 | 53/54 |
| 3 | 0 | 1 |
| 4 | 1/3 | 1 |
| 5 | 107/162 | 1 |
| 6 | 143/162 | 1 |
| 7 | 1 | 1 |

Through receipt three the word depends on $d$ alone. At three it identifies $d$, so the displacement determines $e$. At seven the word itself identifies both. Keeping only incoming symbols plus $y$ changes the first complete reading from three to **nine** receipts. Eight give 17/18. Even fourteen incoming symbols without $y$ lose information, for example 1/36 of the full information on the first direction. Reporting the next outstanding issue class together with $y$ gives just 1/3.

## Optimal single bit

Let N choose the indicated leaf by starting address, regardless of $b$.

| $x$ | 00 | 01 | 02 | 10 | 11 | 12 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|
| Leaf | W | Z | Z | P | P | W | P | W | Z |

N sends one if its word through the first new receipt matches that leaf's first-donor word. In every case this singles out the indicated donor, even though N cannot always tell all donors apart yet. The leaves add $y$ later. The information is **13/27 of $I$ in every direction**.

To see optimality, measure the trace of the two-parameter information matrix in coordinates where full information is identity. A bit may even depend on the displacement and the entire pair. At each fixed start, six displacements already identify one pair involving N. The other two nonzero displacements have three possibilities each with scores visiting all three sums. Any nontrivial split picks one against two. It contributes trace 1/3 per displacement, including the probability of the displacement. Zero displacement adds NN with zero score to the three diagonal possibilities. Its best split picks one leaf against the other three possibilities, giving trace 8/27. The replay enumerates every partition. A random rule cannot improve the ceiling since disclosing the random seed gives a mixture of these deterministic experiments. Thus the smaller eigenvalue is at most half the total trace, **13/27**. Our rule balances the three selected leaves and attains equality before N knows $y$.

## What the archive tests

Use `python3 -IBS pairing.py` here. On each placement the two decoders agree with one another and with the subsequently opened controller lists on **2,304 and 20,736** successive-command windows. Both tours supply every one of the 288 conditional records. The balanced and changed distributions above reweight those measured records. There is no new random drive or independent sample assumption. The two placements use the same commands.

For a detector with the leaf endpoint and any extra report, let $\eta$ cap the residual standard deviation fraction after regression on all functions of $(x,b,y)$. Its precision is at most $\eta^2$ times the information available jointly. The conditional score is perpendicular to every such function, so Cauchy–Schwarz gives the result. Mixing the normalized score and any centered unit endpoint statistic attains it for a nonzero score. This is the zero-response case of the [projection argument for PC-000416](../response/README.md). The inputs here change donor tickets. No identification with physical jump rates, activity or entropy production follows.

[drive]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/README.md
[memory]: MEMORY.md
[leaves]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md
