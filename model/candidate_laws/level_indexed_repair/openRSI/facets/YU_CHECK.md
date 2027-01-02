# Checking answer tables for all 1,332 nontrivial facets in the proposal

**[PC-091397](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863).** The answer tables from the [construction](construct.py) strictly violate all 1,332 nontrivial facets in the fourteen scenarios enumerated by [Huai-Ming Yu's proposal verifier](https://github.com/hmyuuu/OP/blob/e917fa6e602ac0109c30e7695341c4d01e5ee9bd/proposals/op-0091-tight-bipartite-causal-inequalities/verify_proposal.py). The smallest improvement in the verifier's primitive integer coordinates is **3/52,030,205**. The proposal already gave qubit violations in these scenarios. This replay checks the answer tables of the general construction. The [proof](README.md) establishes the result for arbitrary finite scenarios.

## Offline replay

From this directory run

```sh
python3 -IBS check_yu.py
```

This uses the local [integer enumerator](local_facets.py). Both modes first run the [matrix checks](check.py) on two complete examples and six selected blocks for each of two asymmetric examples. The enumeration then checks grouped answer tables. No download or extra package is needed.

**Optional comparison with Yu's enumeration.** Save the [raw verifier](https://raw.githubusercontent.com/hmyuuu/OP/e917fa6e602ac0109c30e7695341c4d01e5ee9bd/proposals/op-0091-tight-bipartite-causal-inequalities/verify_proposal.py) separately without changing its bytes. From this directory run

```sh
python3 -IBS check_yu.py /path/to/verify_proposal.py
```

The [adapter](check_yu.py) uses the Python standard library. In this optional mode it checks SHA-256 before loading the supplied source. The expected 15,826 bytes have digest `f85503bc6242a04f590db79ee457ac6f772955e3a14dfe4815d73b2643aa04c3`. The adapter reads the scenario list in the pinned file and executes its definitions. It calls the vertex, coordinate, facet and nontriviality routines. It skips the proposal's process search and grading entry point. The replay does not download anything or require a copy of the verifier in the repository.

## Local enumeration

The local reader generates both deterministic orders with arbitrary replies in every block. It homogenizes each vertex by prefixing one. Write D for the resulting vector length. The cone of valid inequalities consists of vectors pairing nonnegatively with all these rows. The constant positive inequality gives strict feasibility. Starting with D independent rows gives a pointed cone whose rays are the columns of their inverse up to positive scaling. Integer elimination constructs these columns.

Insert the remaining rows one by one. Keep all rays satisfying the new inequality. A new ray on the cutting hyperplane lies in the relative interior of a face of the old cone. If the face crosses the hyperplane its dimension drops by one there, so it must have dimension two. Conversely, cutting a two-dimensional face with boundary rays of opposite signs gives a new ray. The rows tight on both rays define their smallest common face. A two-dimensional face needs at least D minus two such rows and has no third ray. The code checks this by intersecting incidence masks, combines each qualifying pair at zero and divides out its integer gcd. The expected counts are checked separately from the ray generation.

## Checks on the inequalities

For answer counts A and B write $m=\prod_x A_x$ and $n=\prod_y B_y$. The complete deterministic vertex count is $m n^{|X|}+n m^{|Y|}-mn$. The final subtraction counts tables deterministic and local on both sides. Check this count, distinctness, order and coordinates of every returned vertex.

In each block the proposal omits the last pair of answers. Restore its coefficient as zero. Each primitive integer ray gives an inequality $h+\sum c_{xyab}p(a,b|x,y)\ge0$. Subtract each block minimum $l_{xy}$ from its coefficients. The equivalent loss bound is $S=-h-\sum l_{xy}$. Check this bound directly on all deterministic vertices. In affine dimension d the homogenized vertices have rank d+1 and the saturating ones rank d. The adapter exhibits the required rank lower bounds by elimination modulo 1009. A nonzero minor modulo that prime is nonzero over the rationals, and the ambient dimension and the supporting equation give the upper bounds.

All 1,556 rays passed. The 224 with $S\le0$ have no unrestricted violation. The local and pinned enumerations agree on the counts, nontrivial ray digest and minimum margins.

## Checks on the answers

For every nontrivial ray the adapter calls `make(loss)`, compares S with the vertex minimum and checks the construction parameters independently. It enumerates the fine answer pairs contributing to each reported cell, using the first zero cell in row-major order. This separately counts uniform noise, the chosen answer pair and the two one-way contributions. It checks every grouped probability in `table(x,y)`, its range and the normalization of every block in the original alphabets. It evaluates the primitive inequality directly on these blocks and compares the exact negative slack with `loss_value() − S`. No tolerance, relabelling reduction or selection on the recorded answers enters.

A digit denotes the answer count at one setting. Each minimum is over the nontrivial rays of that scenario.

| Alice | Bob | Nontrivial | Minimum improvement |
|---|---|---:|---:|
| 22 | 22 | 32 | 11/89058 |
| 21 | 21 | 4 | 11/89058 |
| 211 | 211 | 36 | 3/65165 |
| 2111 | 2111 | 144 | 3/33300965 |
| 31 | 31 | 36 | 47/436248 |
| 22 | 21 | 8 | 11/89058 |
| 22 | 211 | 24 | 3/56789 |
| 22 | 31 | 24 | 23/204338 |
| 22 | 221 | 160 | 3/56789 |
| 22 | 32 | 80 | 23/204338 |
| 31 | 221 | 96 | 3/56789 |
| 211 | 311 | 144 | 3/65165 |
| 31 | 311 | 144 | 3/56789 |
| 21111 | 21111 | 400 | 3/52030205 |

The per-scenario lexicographically sorted nontrivial rays in proposal scenario order have SHA-256 `75cd0f6850b7b6e3d7a2dcc4e2c52b7d9e08bc0b060ac4a8e3a4e7c61b86f20b`. Each digest input line is compact ASCII JSON `[A,B,ray]` followed by one LF. No vertex or facet lists are needed for replay.

The comparison across 1,332 answer tables checks reported probabilities and scores only. The separate matrix checks have the smaller scope above. The improvements refer to this construction and this scaling of each ray. They are not optimality bounds.
