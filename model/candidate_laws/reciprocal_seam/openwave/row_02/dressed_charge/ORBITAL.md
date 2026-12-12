# Can a charged doublet keep its energy and turn like a spinor?

Observer 9 and receivers 11, 14 and 262 can hold a mobile negative charge in **two independent stationary orientations**. Both orientations have the same energy. Their coherent turns can anticommute perfectly with the charge retained. Direct permutations of the three terminals give a different result. On that operation a full cycle repeated three times returns with phase $+1$.

The [simulation](orbital.py) resolves the extra energy above four neutral upper stocks. It finds **5/12** in one mounting and **1/4** in the other at unit gain. The difference equals the change in work measured on the supply link. Removing that contribution gives **1/2** on both. The stationary charge is an orbital excitation with a lower accessible line.

## Whose observations?

Use the [10–11 birth](MEDIUM_SOURCE.md) in Level 4, seed 2026120113 of `20261203-electric-seams-v1`. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observer 10 recorded a lower and 11 an upper. The following comparisons use both terms of that strict write on replicas. They require a coherent reader, a tree aperture and the [simultaneous release](RELEASE.md) during a dwell. The sharp archived outcome alone carries no interference signal.

Call 10 the donor, 9 the hub and $(11,14,262)=(A,B,C)$ the terminals. Retain the three spokes, the link 10–11 and three colour returns, 14–2, 262–263 and either 10–57 or 11–8. Close all other contacts of this tree for matter and field. One colour of each kind supplies three positive thirds. Start with a double at 10 and a vacancy at 11. Put uppers at the hub, B and C. On either collar the normalized output is

$$
(|A\rangle-|d\rangle)/\sqrt2.
$$

Each ket gives the location of the single lower. All other weak sites contain uppers. The reciprocal electric writes belong to the kets. Every oriented edge carries minus the charge of its distal subtree. Each comparison of the continuing clock at 9 and 11 uses the agreed exposure $h=1/3$ against the neutral hand. The loader itself contributes one electric phase step. The [checks](test_orbital.py) include this step and the final routing.

## What holds the charge?

Park the donor after the write. Enable all three spoke exchanges with the same gain $J$. Compare to $|d\rangle$, stationary with every internal site upper. With a lower on a terminal the three outward spoke readings are a permutation of $(2,-1,-1)$ in thirds. The blank has the same sum of squares. A lower at the hub gives $(-1,-1,-1)$, saving $1/12$. The donor link changes from magnitude 2 to 1 with the return at 57, or from 3 to zero with the return at 8. Denote the corresponding change in squared reading divided by 36 by $\delta$. Each colour edge keeps its reading.

On charged words the relative generator in order hub, A, B, C is

$$
\delta I+\begin{pmatrix}
 3J/2-1/12 &-J/2&-J/2&-J/2\\
 -J/2&J/2&0&0\\
 -J/2&0&J/2&0\\
 -J/2&0&0&J/2
\end{pmatrix}.
$$

Any terminal amplitudes summing to zero give identical hub words with cancelling coefficients, including the electric readings. The two-dimensional eigenspace therefore has frequency $\omega=\delta+J/2$ against the blank. The original charged input has weight $2/3$ in it. The other two eigenvalues come from the hub and uniform terminal word, with off-diagonal $-\sqrt3 J/2$. At 57 and unit gain these are $-0.10483133$ and $1.85483133$, with charged weights 0.24463 and 0.08871. A phase filter for this doublet selects an excited sector. The lower line lies below even the all-upper reference.

Move just the colour at 2 to 8, keeping the return at 57. Now the three diagonal changes from the field are $-1/12,1/4,1/12$. A stationary word with zero hub amplitude would have to live on one terminal and sum to zero. None survives. The four lines from A at unit gain are about 0.03609, 0.50000, 0.68896 and 2.02495.

## Time the line without selecting it

Keep the entire strict output. Let $d,a,b$ be the amplitudes at the donor, A and B. On fresh copies read the two quadratures of $2d^*a$ and $2d^*b$ at 10 and 11. A balanced local pair comparison has probabilities $|d\pm u a|^2/2$ with $u=1,-i$. Score all outside results zero. For B route its stock to A first. The matched routing below contributes a common relative phase to the two hands. Their difference $z=2d^*(b-a)$ has unit magnitude and $z_n/z_0=\exp(-inh\omega)$. This removes both other lines without estimating either frequency.

For each setting and delay, take 32,768 independent simulated trials per terminal and quadrature. There are $M=320$ means including zero delays. At simultaneous coverage at least 99%, Hoeffding bounds each signed mean error by $\epsilon=\sqrt{2\log(2M/0.01)/32768}$. The error disk for $z$ has radius $2\sqrt2\epsilon$, so comparison with zero delay costs at most $2\arcsin(2\sqrt2\epsilon)$ radians. This is less than $\pi/3$. The full spoke generator relative to the blank has norm below 4 at the tested gains by row sums. This fixes the first branch. Double the delay from one to $2^{18}$, choosing the turn nearest twice the preceding reading. The combined error at each choice is less than $\pi$.

| Return | Gain | Predicted gap | Recovered interval, rounded out |
| --- | ---: | ---: | ---: |
| 57 | 1 | 5/12 | 0.4166648 to 0.4166683 |
| 8 | 1 | 1/4 | 0.2499984 to 0.2500019 |
| 57 | 1/2 | 1/6 | 0.1666650 to 0.1666684 |
| 8 | 1/2 | 0 | −0.0000016 to 0.0000018 |

## Which turn gives the minus?

A letter denotes an exchange between that terminal and the hub. Book the word $ABACC$ and wait once to exchange A and B. Use cyclic relabellings for the other two transpositions. The reference word is $AABBCC$. In all four histories a lower initially on a terminal spends one electric step at the hub and five on terminals. A lower at 10 stays there for all six steps. These durations equalize the phases in the required comparisons. Links are always updated. Matching durations also requires retaining no intermediate route mark.

On the zero-sum subspace let $X$ be the terminal exchange $T_{AB}$. Prepare a coherent two-path selector for $T_{BC}$ and $T_{CA}$. Recombination gives

$$
Y=(T_{BC}-T_{CA})/2,\qquad F=(T_{BC}+T_{CA})/2.
$$

On this subspace the sum of all three transpositions vanishes. The two opposite cycles add to $-I$. Consequently $XY=-YX$, $Y^\dagger Y=3I/4$ and $F=-X/2$. Interfere the two orders, reading the selector only at the end. Acceptance and minus occur together with probability $3/4$, rejection and plus with $1/4$. The charge stays in the three terminals at each completed turn. The same charge is also inside the four-site enclosure throughout the turn. An input in the doublet can be prepared from the sharp A output by the minus filter $(I-T_{AB})/2$, which succeeds half the time on that output. Conditioning on the A output itself costs another factor of two. This is a separate preparation from the unfiltered clock reading.

The [replay](orbital.py) also uses the normalized projection of A onto the doublet. Omitting the two swaps of the untouched terminal and waiting instead in each controlled transposition then gives probability $0.00008841$ for acceptance and plus. Three consecutive projections from the AB difference onto the BC, CA and AB differences give return amplitude $-1/8$ and probability $1/64$. Each adjacent scalar product is $-1/2$ in cyclic orientation.

The [single charged level bound](IDENTITY.md) permits this order effect because the charged subspace now has dimension two. Direct terminal permutations have $(T_{AB}T_{BC})^3=I$. A neutral upper on vacancies gives the same order algebra. In particular the selector defines the second axis. There is no comparison tying these two operations to perpendicular half-turns of a measured spatial frame. The [spatial spin criterion](../../premises/spin_and_exchange/README.md) remains open.

The local energy after subtracting the measured supply-link change is $J/2$ above the all-upper word. Every active site keeps one load, even if an extra nearest-neighbour load contrast term is included. A scalar weak-stock rest contribution cancels site by site. The charge is measured relative to the occupied upper medium. Neither a free vacuum-referenced mass nor a lepton family follows from this calibration. [Reproduction](README.md#reproduction)
