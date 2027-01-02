# An exact three-copy threshold for a paired Bell test

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Verifier](paired_score.py) · [Four local transports](paired_score.json.gz)**

Alice and Bob use three copies of [Titov's two-index experiment](../feedback/THREE_TEST.md#one-copy-and-the-two-copy-lower-bound). For the physical menu below the full Bell table is local **if and only if** $p\le P$, where
$$
 3P-2P^2+2P^3=79/64,\qquad
 0.4937344941<P<0.4937344942.
$$
The upper bound for unrestricted three-copy tests therefore drops from [0.4945918942](../feedback/SECOND_TEST.md) to $P$. The [general lower bound](SWITCHES.md) still leaves an interval. The proof of exactness is for this particular choice of Bob's questions. It uses supplied experimental probabilities. A microscopic realization is a separate question.

We pair the [second score](../feedback/SECOND_TEST.md) with a copy of it that exchanges indices. A deterministic assignment that gains by making the same answer disagree across contexts loses more in the other half, where that index is checked on successes. We can omit the two calibration settings and use 512 Bob settings in total. Four exact probability tables give the matching local model.

## Physical menu

Use the [query and award table](../feedback/SECOND_TEST.md#the-modified-test) of the second score. Keep that table fixed. We specify all setting choices and the new aggregation here. There is no preparation or communication between the laboratories. The external settings are independent.

**Alice has eight settings.** Choose an index triple and a bit triple. Write $J=(1,0,0)$ and add a single bit to every component modulo two. The index triple is either $J$ or $J\oplus1$. For each, use all four bit strings $000,011,101,110$. Alice reports the three physical signs.

**Bob has 512 settings.** Choose a bit $r$ and a twelve-sign array $g_{hid}$ indexed by copy, physical index and bit. Define $J'=J\oplus r$. Use all sign arrays satisfying
$$
 \prod_{h,i,d}g_{hid}=(-1)^r,\qquad
 g_{h,1-J'_h,0}=+1\quad\text{for every copy }h .
$$
There are $2^8$ choices per $r$. Bob submits the physical words $y_{hi}=g_{hi0}g_{hi1}$ on all three copies. He obtains all flags before asking for signs. Follow the second score's query table, replacing every index $j$ there by physical index $k=j\oplus r$. Decode each successful reply by multiplying it by $g_{hk0}$ **before** using it in any later decision. Use dummy calls on failures. Bob reports the complete decoded record $z=(a,b,c)$ with zeros for failures. This determines all physical questions given his setting.

For each pair of settings multiply every Alice sign by $g_{hid}$ at the index and bit she used. At a fixed Bob setting take the mean of the awards on Alice's four rows with indices $J'$. From it subtract eight times the sum over **all eight rows and all copies** of the probabilities of a forbidden match. This is a success where Alice used Bob's physical query index but her corrected answer disagrees with the decoded sign. Average the result over Bob's 512 settings. This defines a linear score on ordinary Bell probabilities. Every trial contributes, without any conditioning on success.

On the physical experiment a corrected match is exactly the decoded sign. Every other corrected answer is independently fair given Bob's path. The penalty is zero. By the [same conditional awards](../feedback/SECOND_TEST.md#why-it-works) the sums over records with zero through three successes are $0,6,16,24$. Weighting each signed record with $s$ successes by $(p/2)^s(1-p)^{3-s}$ gives $3p-2p^2+2p^3$, strictly increasing on $[0,1]$.

## Ordinary local maximum

[A proof by hand](PAIRED_HAND.md) gives the same bound. The finite count below also gives a maximum for each class of inconsistent answers.

Fix any deterministic responses to Alice's eight settings. Since the award never exceeds eight, a single forbidden answer costs at least the entire possible award. Bob can always choose all failures for zero. Thus in maximizing we only need records consistent on every match.

Call the four rows used for awards the paid family and the other four the opposite family. At each of the twelve triples $(h,i,d)$ Alice has two occurrences of the same question. Absorb one reference sign per triple into $g$ by pointwise multiplication. The remaining information about Alice is whether the two occurrences disagree. A family is inconsistent if it contains any such disagreement.

The transformed sign arrays have parity $e=\pm1$. The two orientations still have opposite parities since the product of the twelve absorbed signs is the same in both. The three previously fixed bit-zero signs become arbitrary fixed reference values. For either orientation, after relabelling by $r$ we may use the original query and award functions with paid indices $J$.

In each paid family there are $4^3$ choices of disagreement bits. In the opposite family only the set of inconsistent copies matters. On such a copy the opposite index can never be consistent on a successful query. Otherwise the two signs at that index must agree after correction, fixing the unique allowed reply if they do. For every assignment, parity and choice of the three reference values, the [verifier](paired_score.py) sums the maximum consistent award over the 256 arrays. The resulting maxima in units of $1/512$ are

| Paid family | Opposite family | $e=+1$ | $e=-1$ |
|---|---|---:|---:|
| Consistent | Consistent | 640 | 624 |
| Inconsistent | Consistent | 667 | 667 |
| Consistent | Inconsistent | 560 | 560 |
| Inconsistent | Inconsistent | 590 | 590 |

The families exchange roles and the parities oppose one another. Thus the two numerators sum to at most $640+624=1264$, since $667+560<1264$ and $2\cdot590<1264$. Alice always answering positive attains both consistent entries with Bob maximizing per setting. The local maximum is $1264/1024=79/64$.

**Control.** Use positive parity for both orientations, with all other instructions unchanged. The same all-positive Alice strategy and optimal replies give $640/512=5/4$, the entire physical score at $p=1/2$. The verifier checks both values on these specific responses.

## Local model at the boundary

The lower direction reproduces every joint probability. It even allows Alice any single question per copy with adaptive choices. For this direction one can lift the restrictions on Bob's twelve signs entirely, and independently relabel indices on his copies, provided the same decoded policy is used.

Share a uniformly independent Alice sign for each of her twelve possible local questions. She returns the indicated signs. For each Bob setting, first correct this table by his $g$ and relabel its two indices into the query table's coordinates. The corrected table is still uniform. Compress each index to the average of its two corrected signs at bits zero and one. Thus Bob sees six ternary entries $T_{hj}\in\{-1,0,1\}$ on the shared table. In units of $1/4096$ a given table $T$ has mass $2^{\#\text{zeros of }T}$. Conditional on $T$, a zero entry represents two opposite signs in a fair orientation, independently for every zero.

A transport splits each table's mass among the 27 possible decoded records. Bob samples his record from this conditional distribution given $T$. A successful query at index $j$ is eligible only if $T_{hj}=z_h$. This ensures both corrected matches. For each record, require zero expectation of every nonempty product of entries that selects at most one index per copy, using only failed or mismatched indices. The unresolved fair orientations give the same products in expectation for Alice's actual corrected signs. Expanding sign indicators therefore proves joint independent fairness on all failed and mismatched readings. This proves the entire conditional law on each Bob path. For adaptive Alice use the questions fixed along each of her paths.

Write $X,Y,W$ for the mass of **each signed record** with one, two or three successes respectively in units of $1/4096$. The empty record has mass $4096-6X-12Y-8W$. At $P$ the target is
$$
 X=2048P(1-P)^2,\quad Y=1024P^2(1-P),\quad W=512P^3 .
$$
The score identity at equality gives $6X+16Y+24W=5056$. The bracket on $P$ puts $(X,Y)$ inside the rectangle
$$
 [259,1037/4]\times[505/4,253/2].
$$
Here $X$ decreases and $Y$ increases throughout that bracket.

The reader verifies a transport at each corner, setting $W=(5056-6X-16Y)/24$. Every condition above is linear in the masses. Interpolating the four transports therefore gives exactly the desired distribution at $P$, with a common uniform Alice prior on every Bob setting. This is an ordinary local simulation of complete laboratory records. It need not commit a hidden flag before later queries are known.

For $p<P$, independently activate each copy before the settings with probability $p/P$. Force failures on inactive copies, using unused Alice tables there. When all copies are active use the boundary transport. Otherwise the prescribed inactive outcomes leave at most two active copies. The [two-copy rule](../feedback/THREE_TEST.md#one-copy-and-the-two-copy-lower-bound) works at $P<1/2$ with the same Alice prior. Averaging over activation gives the product experiment at $p$. At zero all copies fail.

## Replay

Run `python3 -IBS paired_score.py` with [second_test.py](../feedback/second_test.py) and [paired_score.json.gz](paired_score.json.gz). The reader uses only the standard library. The [optional search](find_paired.py) runs as `python3 -B find_paired.py NEW.json.gz` with NumPy and SciPy. It uses the solver to select a support and solves on it in rational arithmetic. Different supports can certify the same points.

The four rows of the compressed JSON array are ordered by increasing $X$, then $Y$. Each row gives a positive integer denominator then 2,646 nonnegative numerators, in the units above. Visit each nonempty record in lexicographic order over $(-1,0,1)$. For that record visit the eligible ternary tables in lexicographic order with coordinates in copy order, index zero then one per copy. Put every table's residual on all failures. The verifier checks capacities, all signed record masses, and all the stated sign products including those on all failures.
