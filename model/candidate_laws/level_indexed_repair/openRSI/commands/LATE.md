# Which question can U answer next?

**2a · One message before the question.** At the [same cut](MEMORY.md) U can ask whether C will pay alongside a chosen later mark. [J and G](MIX.md) have identical fourteen signed prefixes and stop positions up through the complete second S intake. At this cut the seven spending reports also agree across inputs. After the cut the two permissions differ. U can use one fixed payer sequence to ask for any of the three balanced binary partitions of four openings.

| Question scored | Release | U looks for C at | U records |
|---|---|---|---|
| $x$ | J | S3 | $1-x$ |
| $y$ | J | P3 | $1-y$ |
| $x\oplus y$ | G | S3 | $1-(x\oplus y)$ |

Flip U's bit to give the scored answer. [The reader](mix.py) checks these equal prefixes and all three predictions for both priorities on all three panels. The registered trials used preset programs. Their matched prefixes allow the question to be posed on copies. They provide no certification of an independently randomized late choice or of an isolated memory channel.

## What a restriction on the memory would predict

Prepare the four openings equally often. A sender who has the two local counts at B sends one system. Only then choose the question independently and uniformly. Score a decoder's prediction against U on the matched reference run. The decoder has only the message, common data, question and an optional independent shared classical seed. No earlier U word, uncharged timing information, controller replies, other input-dependent signals or preshared entanglement. Count every trial. The decoder's output cannot change the reference answer.

| Available levels | Best classical mean | Best quantum mean |
|---:|---:|---:|
| 1 | $1/2$ | $1/2$ |
| 2 | $3/4$ | $(1+1/\sqrt3)/2$ |
| 3 | $5/6$ | [**$7/8$**](TRINE.md) |
| 4 | 1 | 1 |

Run `python3 -IBS late.py` here. It enumerates every classical answer table, verifies the three-level construction and checks polynomial identities in the upper bound. The proofs concern a supplied restriction. A four-symbol classical memory suffices for every observed answer. Unlimited classical information would also allow a single quantum level.

**A discriminating comparison.** With an independent bound of three classical symbols a score strictly above $5/6$ would exclude that description. At three quantum levels the margin is at most $1/24$. For example if a fraction $r$ of the optimal three-level preparations are replaced independently by a message unrelated to the opening, the score is $(1-r)7/8+r/2$. A separation requires $r<1/9$. A measured score above $7/8$ would also violate the three-level quantum bound. Check leakage and the dimension premise before interpreting either observation. No such constrained score has been measured.

## Why these numbers are sharp

For a fixed seed a classical decoder can be taken deterministic. It offers at most $d$ triples of answers. Choose the nearest in Hamming distance. The four target triples have pairwise distance two. A class of two assigned to the same triple costs at least two errors and a class of three at least three, by summing their pairwise distances. The majority triple of the three attains three. One triple for all four costs six by balance. These give respectively six, three, two and zero minimum errors out of twelve for one through four messages.

For a qubit code write the target signs as $s_i=(-1)^{b_i}$ with $b=(x,y,x\oplus y)$. Write the three binary observables as $a_i I+v_i\cdot\sigma$ in Pauli coordinates. Each $|v_i|\le1$ and each scalar term drops out on averaging because every sign is balanced. For any encoding the mean success is at most
$$
 \frac12+\frac16\mathbb E_s\left|\sum_i s_i v_i\right|
 \le \frac12+\frac16\sqrt{\sum_i |v_i|^2}
 \le \frac{1+1/\sqrt3}{2}.
$$
The signs are pairwise independent. Choose three orthogonal unit axes with zero scalar terms and send the pure qubit along their normalized signed sum. This attains the bound. The [three-level proof](TRINE.md) also characterizes equality. Conditioning on the seed and averaging preserves all bounds.
