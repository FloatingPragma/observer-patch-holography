# The price of two answers returning in reverse order

**2a · A finite unitary memory test for [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** When 10 is funded in the [104 comparison](ENCLOSED.md), read the balance after each contact and the signed peer. Contacts 1 through 183 give different answers. Then 10 sees answer 180 again, then answer 179. In the last seven contacts the receipt clock advances only three times.

| Contact at 10 | Credit since clearance | Post-balance | Peer |
|---:|---:|---:|---|
| 179 | 38 | 1 | issue to 42 |
| 180 | 39 | 2 | receive from 23 |
| 181 | 39 | 1 | issue to 3 |
| 182 | 40 | 2 | receive from 3 |
| 183 | 40 | 1 | issue to 23 |
| 184 | 41 | 2 | receive from 23 |
| 185 | 41 | 1 | issue to 42 |

All 144 funded histories have this ending. They comprise [two distinct collections of signed records](PARITY_WORK.md), each repeated 72 times. Test one history at a time with [one passive measurement](MANY.md#what-the-experiment-must-mean) on copies, no index, one autonomous generator and strictly increasing sample dates. Include every resource that generates the answers. Let $T=t_{185}-t_{179}$ in the chosen clock units, E the mean energy above the lower bound of that same generator. Allow arbitrary spacings.

| Available dimension | Cost $ET/(\pi\hbar)$ for the last seven contacts given the whole word | Fourier example, last two dates |
|---:|---:|---|
| Below 183 | impossible | |
| 183 | **minimum 364** | 362, 544 |
| 184 | **minimum 183** | 183, 362 |
| 185 | at most **1104/185**, below 6 | 183, 184 |

The [replay](last.py) checks every word and witness. For dimension d use equal amplitudes on energies $2\pi\hbar k/d$ for $0\le k<d$, with time unit one. Use dates 0 through 182 then the listed dates. At integer dates one Fourier basis measurement reads the residue modulo d. Map each residue to the answer required at that date. The mean is $(d-1)\pi\hbar/d$. These examples reproduce the local answers, with no dynamics of the surrounding transfers assumed.

## Two gap comparisons suffice without weighing anything

Let $g_j=t_j-t_{j-1}$. Test just
$$
 g_{180}=g_{184},\qquad g_{179}=g_{185}.
$$
These would follow if the duration ending at a contact depends only on the signed door. One comparison ends on receipts from 23, the other on issues to 42. Entries 178 and 179 are payments within a single visit. Entry 184 is an arrival and 185 is a payment on the next service at 10. The compared gaps therefore have different roles in the service. They also allow irregular spacing elsewhere.

For either repeated label at $i,j$, the elapsed interval from i to j equals that from $i-1$ to $j-1$. The answers at the preceding pair differ. Certain different answers have orthogonal supports. Common unitary evolution for equal durations therefore gives orthogonal supports even for these two occurrences of the **same** answer. All 185 supports are mutually orthogonal. The last line of the table realizes the resulting minimum dimension.

**Errors.** Suppose every answer succeeds with probability at least $1-\epsilon$. Put $\Delta=\lvert g_{180}-g_{184}\rvert+\lvert g_{179}-g_{185}\rvert$. Then
$$
 d\ \ge\ 185(1-\epsilon)-4\sqrt{\epsilon}-E\Delta/\hbar .
$$
For equal gaps in each pair this forces 185 even at $\epsilon=1/250$.

To see this, decompose the input into pure components and evolve each independently. For each component the sum of its two projectors on a repeated answer has eigenvalues $1\pm|\langle x,y\rangle|$ on their span, dropping a zero if necessary. Its total success contribution is at most the trace of that answer's effect plus the absolute overlap. Singletons cost at most the trace alone. The effects have total trace at most d. For each preceding pair split the overlap using the first answer's effect and its complement. Cauchy–Schwarz bounds it by the sum of the square roots of the two component errors. Averaging costs at most $2\sqrt\epsilon$ per pair. Changing an interval by h changes the overlap magnitude by at most $E_{\rm component}|h|/\hbar$, by the spectral formula and $|e^{ix}-1|\le|x|$ after removing the common energy offset. Average and sum.

## Why the two minima hold without any clock regularity

For exact answers with $d\le184$, 183 orthogonal supports force a pure orbit, since unitary evolution preserves rank. One or both of the repeated labels must recur on the same ray, otherwise the 181 singleton labels and two pairs of independent vectors need at least 185 dimensions.

Let P be a ray return interval. On the occupied levels subtract the lowest occupied energy and write the remaining energies as $2\pi\hbar k/P$ with distinct nonnegative integers k. Each energy contributes just one direction to the orbit, even in a degenerate eigenspace. With weights $p_k$, projecting onto the 183 orthonormal samples gives $183p_k\le1$ by Bessel's inequality. Thus $EP/(\pi\hbar)\ge 2\sum kp_k\ge182$ by filling the lowest levels first.

If **both** pairs recur as rays, their positive intervals are multiples of the least positive ray period (divide P by the gcd of the occupied indices). The interval 179 to 185 strictly contains the other, hence spans at least two periods. This proves 364, including every possibility at dimension 183.

If **exactly one** pair recurs as a ray, the cyclic dimension is 184. We show that its return interval P costs at least 183. Assume $\sum kp_k\le183/2$. Then all four indices 0, 1, 2, 3 are occupied. Missing any such index r forces the mean to at least $(\sum_{j=0}^{183}j-r)/183>183/2$.

Write the 183 orthonormal sample rows as $(\sqrt{p_k}\,a_j^k)_k$ with $a_j=e^{-2\pi i t_j/P}$, choosing phases after the energy shift. Complete to a unitary with one more row h. Let B be the earlier member of the other pair, with gap u. Its later row must be $\alpha\psi_B+\beta h$ by orthogonality to all the other labels. Here $\beta\ne0$, $|\alpha|<1$. Set $z=e^{-2\pi i u/P}\ne1$. Then
$$
 h_k/\sqrt{p_k}=a_B^k c_k/\beta,\qquad c_k=z^k-\alpha\ne0.
$$
For any positive lag l, orthogonality of columns $k+l,k$ after removing their weights makes $c_{k+l}\overline{c_k}$ independent of k wherever the two columns exist. Indeed the contribution of the 183 rows is $\sum_j a_j^l$. Lags one and two on the first four columns give
$$
 \frac{c_2}{c_1}=\frac{\overline{c_0}}{\overline{c_1}}=\frac{c_3}{c_2}.
$$
Consequently $0=c_1c_3-c_2^2=-\alpha z(z-1)^2$. Thus $\alpha=0$. Column norms force every occupied weight to be $1/184$, with mean index at least $183/2$. This proves $ET/(\pi\hbar)\ge EP/(\pi\hbar)\ge183$. Equality needs P to be the whole interval, with the lowest 184 consecutive levels and no extra offset.

**What is measured.** The seven answers and their order are records. The durations, autonomous readout and total excitation are open. The enclosures at 19 and 40 end **before** the final two contacts. They cannot supply T. If 10 could certify a product below $183\pi\hbar$ on this last interval, the exact task would require at least 185 dimensions even if both gap tests failed. This gives a finite test of the memory available to an observer. It derives neither a cosmological horizon nor its entropy or unitary dynamics.
