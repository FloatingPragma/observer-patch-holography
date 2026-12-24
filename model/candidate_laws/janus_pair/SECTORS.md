# Which quantum description survives on later pages?

[Janus Pair](README.md) · [Why the opening matters](MIXTURE.md) · [Plan](PLAN.md) · [Receipts](sectors.json) · [Exact tests](test_sectors.py)

## 2a · The fresh interface

The answer depends on what the reader may ask. An observer keeps every old page. Here it predicts a fresh reply from a local preparation. Copies of old pages, preparation labels, seeds and information acquired about the same preparation elsewhere are outside this interface. They remain available for separate comparisons and for conditioning on known history.

**After the first page the two input directions are collinear.** This is an identity of the common-probe repair. The directions are $(zp,p)$ with relative sign $z=\pm1$. Before each subsequent question the home can recover $p$ from its own preceding right decision and $z$ from that page and its selected neighbour's reply. No simulator state is required.

For question $q$ the page reveals $z$, the right input sign $x$ and the request sign $y$. The left input sign is $zx$, the right decision $xy$, and the left decision $zxy$. The native probability of $(x,y)$ is $(1+xy\,p\cdot q)/4$. Thus the information about a random preparation in this experiment is exactly its weight in each sign sector and the mean of $p$ within each occupied sector. The three components are identifiable because the menu spans three dimensions. Equality of those data gives equality for every page. All further conditional updates use just those pages and neighbouring records. This last assertion assumes the same surrounding preparation, independent of the hidden choice within the local mixture.

The following representation is derived from these probabilities. It is absent from the repair. Take a two-dimensional complex block for each sign. In block $z$, assign the direction projector $P_p=(I+p\cdot\sigma)/2$ for the three Pauli matrices $\sigma$. The effect of one page is $P_{xyq}/2$ in its sign block and zero elsewhere. The trace gives exactly the measured probability. A mixture gives the direct sum of its weighted blocks. After the page, the right direction becomes $xyq$ and the relative sign follows the recorded exchange. This supplies a predictive update on the tested menu. It leaves the classical records intact.

### Why four dimensions are necessary and sufficient

Consider any finite-dimensional positive trace representation with normalized preparations, positive effects summing to the identity for each request and probabilities linear under mixing. At one fixed request $q$, the four preparations with $z=\pm1$ and $p=\pm q$ give four different certain outcomes $(z,xy)$. Their supports are orthogonal. A positive contraction with expectation one acts as identity on that support, and expectation zero puts the other supports in its kernel. Hence dimension at least four. The construction above attains four.

At dimension four those preparations are four rays spanning the space. The effect for a relative sign is certain or impossible on each ray for **every** request. It is therefore the same rank-two projection at every request. In each block the two preparations along a requested axis distinguish the decision with certainty, fixing a rank-one projector for each decision. Resolving its two sign labels splits it equally, since both occur equally often on its eigenstate.

The measured transition probabilities fix the dot products of the block's Bloch vectors to the port Gram matrix. A spanning set with that Gram matrix is fixed up to an orthogonal change of coordinates, separately in each block. The effects generate $M_2(\mathbb C)\oplus M_2(\mathbb C)$, since the directions span all three Pauli components. The sign projections are central. The protected sign is a classical alternative in this minimal representation. No available page reads a phase between the two alternatives.

### Why arbitrary openings need at least seven dimensions

Keep the same fresh interface but permit **all** input pairs $(p,a)$ at launch. For each of six unoriented requests take the mean of the relative sign as a function of $a$ with $p=0$ fixed. These six functions are linearly independent. To see it, choose one representative $u$ per pole axis. With $S_{au}=s(a,u)$ on the six representatives the table is

$$
C = W\,\operatorname{diag}(s(0,u))\,S^T.
$$

Here $W$ gives each pole axis its total probability at a given request, the two opposite poles combined. Its diagonal entries exceed its equal off-diagonal entries and its row sums are one. It is invertible. The [six-axis check](test_sectors.py) verifies $(S-I)^2=5I$, so $S$ too is invertible. The five differences from one of the six requests are independent.

Let $B_q$ be the signed effect for the relative sign. Every difference $B_q-B_{q_0}$ kills the four orthogonal preparation supports used above, since that sign is certain there whatever the request. Hermiticity then leaves at most $(d-4)^2$ real dimensions for the differences. Their expectations already span five dimensions on the opening data. Thus $d\ge7$. This lower bound does not establish attainability. The four-dimensional representation covers the collinear interface, including every later page. It cannot cover all first pages with the same menu.

## 2a · An operational alternative to test

At fixed $z$ the equal mixture of the two opposite directions on any axis has mean zero. Consider a classical account with one distribution for these operationally equal mixtures. Assume it respects mixing and that responses given the classical variable depend on the question and that variable alone. These are additional assumptions about the account.

For each of axes 0, 1 and 10 the corresponding oriented preparations give opposite certain decisions when asked on their own axis. Their half-mixture therefore splits the common distribution into deterministic signs $T_i$ almost surely. Under that distribution the mean $\mathbb E[T_i T_j]$ is the measured contrast between the two input orientations, half the difference in mean decisions on $j$. For any three signs,

$$
T_0T_1+T_0T_{10}-T_1T_{10}\le1.
$$

The page law instead predicts $3/\sqrt5$ from the three dot products. The equality of the mixtures here follows from the full page law on the restricted interface. If the reader sees the preparation labels or has repeated access to the same underlying choice, that equivalence need no longer hold. The comparison excludes a preparation-noncontextual account with those assumptions. The classical program itself can retain the preparation choice. This experiment has no spacelike separation premise and gives no Bell test.

[Measurement](sectors.py) on complete 20-home screens. For each relative sign and ordered pair of axes, use 32 seeds per orientation. A home and its contact compare their copies before scoring against the supplied preparation setting. Each local first reply counts once. The mixture refers to one fresh reply with the orientation withheld. It does not pool multiple copies of a common preparation to define an equivalence.

| Relative sign | Sum of three signed contrasts | Simultaneous 95% half-width |
| --- | ---: | ---: |
| Opposite | 1,642 / 1,280 = 1.283 | 0.144 |
| Equal | 1,628 / 1,280 = 1.272 | 0.144 |

The bound uses independent launch draws, 1,280 signed outcomes per contrast, Hoeffding's inequality and a union bound over the two sectors, giving $\sqrt{6\log(80)/1280}$. It applies to the scores, with the probability identities and equivalences established by the exact table. The later local forecast also gets all 38,400 relative signs and all 6,302 aligned right decisions. On oblique questions the more likely decision occurs 23,240 times in 32,098, against predicted probability $(1+1/\sqrt5)/2$.

**Follow-up.** In the equal sector the $(1,10)$ blocks gave 154 and 217 matches out of 640 by orientation, a conspicuous difference. The [separate check](sectors.json) interleaves orientations at individual homes on 256 new screens from seed 14188000. It gives 712/2,589 and 714/2,531, or 0.275 and 0.282 against 0.276 expected. Both retain the independently checked native projection. The original blocks remain in the score. The selected follow-up contributes no additional weight.
