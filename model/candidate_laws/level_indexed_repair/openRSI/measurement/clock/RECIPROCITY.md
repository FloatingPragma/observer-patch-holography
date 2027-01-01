# Can one measured cycle fix all five transition frequencies?

**2a and 2b · An exact calibration on copies.** One release at F suffices for all five sharp comparisons. Each uses a census of pairs of dates **within that release**. No relative frequencies of different releases and no assigned initial sign enter. The only ratio to calibrate after observing the cycle is how much of the stopped clock to count. Interchanging Z and L fixes that ratio. It then predicts the two transverse comparisons, the quarter turn and the extra controller questions.

The result concerns agreement frequencies. It requires a particular comparison, two copies of a detector instruction and a correspondence between two experiments. A classical record of the cycle and the comparison implements every count. There is no inference of a random emission, a common elapsed time or an autonomous quantum transition.

## The measured correspondence

Use the [source openings](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/README.md), [256 original histories](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/books.json.gz) and [32 further histories](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/slow.json.gz). The two triples of observers (F,P,D) are (663005,662994,663006) and (1727667,1728332,1727676). At F count one group per receipt from P. Both payees independently recover F's payments between their successive triples of issues. All 104 pairs of bits match on every release.

* Use the [existing code](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/DETECTOR.md#how-to-reproduce-the-source) without any sign assignment. Of P and D, call the payee following the other on F's cyclic doors U and the other V. In groups 13–16 each misses once. Set $\ell$ to three minus the gap from U's omission to V's modulo four. It is one or two. At $t=j,j-2,j-1$ compare U at $t$ to V at $t+\ell$. Encode the three agreements with weights 1,2,4 as $v(j)$.
* On F's own groups 37–103 look for a group $E$ with one more payment out than in. In 256 releases exactly one such group appears and every other balance is zero. It follows the late one-unit grant by one group in 208 histories and by two in 48. The 32 controls without that grant have no marker. The reader locates $E$ before checking the commanded date.
* Over $E-26$ through $E-3$ the code advances **at each successive group** by $1\to5\to6\to2\to1$, with all four starting positions represented. Over $E+3$ through $E+14$ the code is fixed at 7. The omitted groups keep a comparison from using $E$. These are retrospective windows. The six full rotations and twelve later comparisons fit inside 37–103, including the lag, on every marked history. Any one complete rotation and any two later fixed readings suffice. The dates can use overlapping payment records. No independent draws are assumed.

Now read [the quarter-turn buyers](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md) and [the controller buyers](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/README.md) at their third receipt. Observer 1028 on Level 4 and 32674306 on both Level 202 mounts agree. Use separate copies at the same split $v$ and same initial instruction $x$. For a setting $j$ compare the product of three incoming signs to that at straight setting 0. Record $c_j(v)=+1$ for agreement and $-1$ otherwise. Every one of the eight choices of $x$ yields the same comparison, including for the controller. For straight settings,

$$c_j(v)=(-1)^{\operatorname{popcount}(j\mathbin{\&}v)}.$$

For turned settings the receipts give exactly $c_j(Tv)$, with **the same** four-cycle $T$ as at F and $T7=7$. Besides the constant setting 0 only setting 3 gives an invariant comparison. It distinguishes moving ($-$) from fixed ($+$) records. F and the payees can compute every straight comparison from their own bits once F reports the marker. Identifying their bits with the writer's split is a laboratory correspondence. The two apparatuses did not exchange a physical signal.

## One rule for every preparation

Let $i$ be any of $Z,L,R,M,N$ (settings 0,1,2,4,7). On each date ask whether $i$ and setting 3 agree. For each unordered pair of dates giving **different** answers, count both endpoints once. At each counted endpoint ask if the product at straight $i$ agrees with the product at the test setting $j$. Denote this fraction by $p(i,j)$. Test $j$ never enters the endpoint selection. This is different from measuring two incompatible questions on a single write.

For any date fractions $f_v$ define $b_i(v)=c_i(v)c_3(v)$. If both answers occur, a date can pair with every date of the other answer. Thus the endpoint fractions are necessarily

$$\mu_i(v)=\frac{f_v}{2\Pr_f[b_i=b_i(v)]},\qquad
p(i,j)=\sum_{v:c_i(v)=c_j(v)}\mu_i(v).$$

The same fractions uniquely minimize relative entropy to $f$ subject to an even split of $b_i$. The relative entropy decomposes into that of the two answer masses plus their weighted conditional relative entropies within the two classes. The first term is fixed and each remaining term can vanish. This gives a finite [A3](../../../../../../docs/BASIS.md#a3--maximum-randomness) interpretation **if** that reference and constraint are supplied. Here the comparison itself enforces both. A3 alone selects neither the clock window nor a microscopic source distribution.

### Fixing the ratio without a Born probability

On one full moving cycle and $m>0$ fixed dates, $p(Z,L)=1/4$ whereas $p(L,Z)=1/(2+m)$. The same holds for several cycles if $m$ is the number of fixed dates per cycle. **Reciprocity alone fixes $m=2$** within this family. It is a calibration condition, not a consequence of the grant. With one or three fixed dates the reverse count on these very books becomes $1/3$ or $1/5$. Without pairing, even the six dates at $m=2$ give only $1/3$ for the Z,L agreement.

With two fixed dates, each question has two dates on one side and four on the other. There are eight pairs and sixteen counted endpoints. In split order $1,2,5,6,7$ the resulting weights are

| First question | $8\mu_i$ | Agreements in 16 with controller 010 |
|---|---|---:|
| Z | 1,1,1,1,4 | 14 |
| L | 2,1,2,1,2 | 8 |
| R | 1,2,1,2,2 | 2 |
| M | 1,1,2,2,2 | 8 |
| N | 2,2,1,1,2 | 2 |

For straight sharp questions the result is one on the diagonal, $1/4$ for distinct members of either trine $(Z,L,R)$ or $(Z,M,N)$, and $5/8$ between the two transverse pairs. Equivalently it is $(1+n_i\cdot n_j)/2$ with

$$n_Z=(1,0,0),\quad n_{L,R}=(-1/2,\pm\sqrt3/2,0),\quad n_{M,N}=(-1/2,0,\pm\sqrt3/2).$$

Turning the test cycles the first direction $L\to M\to R\to N\to L$ and fixes Z. These statements follow by summing the displayed weights where the signs agree. More generally write $u_i=(n_z,\sqrt3 n_x,\sqrt3 n_y)$ and let $A$ have rows $(1,-1,1),(1,1,1),(1,-1,-1),(1,1,-1),(4,0,0)$. Direct multiplication gives $8\mu_i(v)c_i(v)=(Au_i)_v$. Thus any comparison column $g$ independent of the initial instruction predicts $1/2+g^\top Au_i/16$, including all eight controller columns. Controller 010 disagrees with setting 0 just on split 5. The replay checks the table and all 24 columns on all three mounts. For a question sensitive to the individual initial signs the [orientation test](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/ORIENTATIONS.md) remains separate.

### A test without assuming a uniform rotation

For any strictly positive date fractions on the five splits, the full sharp table above holds **if and only if** the four comparisons with Z are reciprocal and the Z preparation gives equal agreement rates at straight settings 5 and 6.

Indeed $p(Z,L)=(f_2+f_6)/(2(1-f_7))$ and $p(L,Z)=(f_2+f_6)/(2(f_2+f_6+f_7))$. Their equality gives $f_1+f_5=f_7$. By the other three reciprocities,

$$f_1+f_5=f_2+f_6=f_5+f_6=f_1+f_2=f_7=1/3.$$

Hence $f=(a,b,b,a,1/3)$ with $a+b=1/3$. Settings 5 and 6 on Z tie exactly when $a=b$. Equivalently $p(L,M)=1/4+9b/4$ must be $5/8$. This proves both directions and gives a prediction for a different question on the same records,

$$p(L,M)=13/4-3p(Z,\text{controller 010}).$$

The reweighted censuses $(3,1,1,3,4)/12$ and $(1,3,3,1,4)/12$ pass **every** sharp reciprocity, yet give $7/16$ and $13/16$ on L,M. These controls reuse existing dates with changed multiplicities. For a timing control, move the entire 24-date earlier window one group later and keep the twelve fixed dates. In 48 releases a 7 replaces a 6 and the Z,L rates separate to $11/46$ and $11/48$. The remaining 208 retain $1/4$ in both directions.

Run `python3 -IBS reciprocity.py` in this directory. The [replay](reciprocity.py) verifies the archived digests and uses the original F, payee and junction books. All reported fractions are exact for those censuses. The unresolved physical step is to obtain the corresponding conditioning and exposure ratio from an observer's actual preparation or detector protocol without choosing them in the analysis.
