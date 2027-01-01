# A clock comparison with no choice of weights

**2a and 2b · Bounded Level 202, seed 1486.** Keep the [four commands](README.md) and include the original midpoint windows. If the pair of periods ever changes with positive probability, the two successive 64-turn transitions have different distributions **under any weighting of these histories**. Even forgetting which windows were midpoints cannot produce a changing, stationary, time-reversible period pair with a self-adjoint transfer for its indicator correlations.

[Observer records](pairs.json.gz) · [Checker](midpoint.py) · [Grant timing bounds](EXTENSION.md)

## What a third reading tells 19 and 40

Each sponsor counts its own turns of three issues. Read the shortest return period in turns 25–44 and again every 64 turns up to 409–428. Each word repeats every four turns and contains two returns per four. Match windows by ordinal. Encode a pair as $1$ if only 19 has period two, $2$ if only 40 does, $3$ if both do and $0$ if neither does.

Let $u,v,w$ be three successive readings spanning one command, with $v$ at its midpoint. Here is $v$ given $u,w$. The checker measures this table on all 1,536 triples from 512 releases. It also checks the intermediate cycles on all 16 boundary configurations of the [finite extension](EXTENSION.md) under the allowed grant timings.

| Start $u$ / End $w$ | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 0 | 0 | 0 | 1 | 3 |
| 1 | 3 | 1 | 2 | 0 |
| 2 | 3 | 1 | 2 | 0 |
| 3 | 0 | 3 | 3 | 3 |

For example, a change from 0 to 1 passes through 0. The change from 1 to 0 passes through 3. The reversal of every changing triple is absent. Thus the probability of different endpoints is exactly the total variation distance between the triple law and its reversal.

**Even stationarity of adjacent pairs fails.** Regard each changing triple as an arrow from the pair $uv$ to $vw$. Let $H$ be the longest number of such arrows that can follow from the given pair. The rows of $H$, indexed by first and then second reading, are

$$
H=\begin{pmatrix}
3&2&0&2\\3&0&1&5\\3&1&0&5\\4&0&0&1
\end{pmatrix}.
$$

Check the sixteen entries of the midpoint table. In every case $H(u,v)-H(v,w)\ge [u\ne w]$. Since $H$ ranges from zero to five, averaging with arbitrary probabilities gives

$$
\Pr(u\ne w)\le 5\,\mathrm{TV}(\mathrm{law}(u,v),\mathrm{law}(v,w)).
$$

The factor five is sharp for a single command. Give equal weight to the five triples along $13\to30\to00\to01\to12\to22$. Only the initial and final pairs remain in the distribution difference. No independence of the laboratory commands was used.

## One shared yes or no

The two observers need only ask whether their periods differ. Write $X,Y$ for their signs (+1 for period four, −1 for period two), and $Z=(X-Y)^2/4$. Each three-window word spanning a command belongs to 000, 001, 011, 100 or 111. Even allowing either alignment, **101 never occurs**. Indeed, at either end of a command, $Z=0$ implies that the immediately preceding midpoint has $Z=0$, by columns 0 and 3 of the table.

Assume stationarity and reflection positivity across a sampled window. Use the future reading $f=1[Z_0=0]\,(a+b\,1[Z_1=1])$. Its product with its reflection has mean

$
a^2\Pr(Z_0=0)+2ab\Pr(01)+b^2\Pr(101).
$

The last term vanishes. Nonnegativity for all real $a,b$ then requires $\Pr(01)=0$. Stationarity gives $\Pr(10)=0$ too. This is a constraint on a joint reading of three windows. Correlations of a single sign alone need not supply it.

As a check, use the first two possible starting windows equally often and set $a=1,b=-4$. The [original command weights](README.md) give these exact results. The four openings have equal weight. The same word in the opposite direction gives the same switch frequency here.

| Counts per command | Middle zero | Change 01 | Reflected mean |
|---|---:|---:|---:|
| 1, 1, 1, 1 | 19/32 | 1/8 | −13/32 |
| 5, 2, 1, 0 | 37/64 | 3/32 | −11/64 |
| 21, 7, 3, 1 | 145/256 | 5/64 | −15/256 |

## What if the two observers forget the alignment?

Pool starts of either parity. All 256 seven-window histories give 81 distinct words of length four. Only 26 have a reversed partner. None of these 26 has changes on two consecutive transitions. A reversible law gives zero weight to any word missing its reverse. Reversal here leaves a period unchanged, as it does for a reversed cyclic return word.

Suppose also that the pair is stationary. Let $p$ be its probability of changing in one step. With no adjacent changes, the probability of changing over two steps is $2p$. Let $C(k)$ be the probability of equal readings $k$ steps apart. Equivalently this is the sum of the four indicator autocorrelations. Then $C(0)=1$, $C(1)=1-p$ and $C(2)=1-2p$.

For a common self-adjoint transfer sampled at equal intervals, each indicator has autocorrelation $\langle v_i,T^k v_i\rangle$. Hence $C(1)^2\le C(0) C(2)$ by Cauchy–Schwarz on the direct sum. The measured values would require $p^2\le0$. Thus only constant histories survive all three tests. A positive transfer is a special case.

**Control.** Alternating command endpoints 0 and 3 and counting all origins of the resulting cycle 0033 gives a stationary reversible comparison with changes. Its equality probabilities $1,1/2,0$ violate the transfer inequality. A periodic signal can pass reversal alone.

These results apply to the full period pair on this command menu. A single channel, a different experiment, an explicit drive phase, unequal physical intervals or a process that sometimes produces these finite words may behave differently. No elapsed-time conversion or energy follows. Run `python3 -IBS midpoint.py` here.
