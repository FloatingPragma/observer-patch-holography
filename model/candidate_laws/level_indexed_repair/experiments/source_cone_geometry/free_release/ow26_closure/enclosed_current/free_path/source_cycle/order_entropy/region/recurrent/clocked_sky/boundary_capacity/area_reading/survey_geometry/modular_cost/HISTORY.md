# Two consecutive payments distinguish three entropy tests

**2a and 2b.** Observer 7 keeps the paths of successive payments through its first outlet. Can a payment along $0,33,0,7$ be followed there by one along $33,0,7$? Two balanced experiments give **zero and two** such pairs per 216 marks. Every one of the 51 path frequencies agrees. Even the complete signed book of each home agrees up to its own cyclic origin.

On a continuous family between the experiments, the [one-path entropy](FORWARD.md) is constant. The entropy of the next path given the previous one and the entropy rate of the shared record have **different unique maxima**. No correction from a mean score on single paths can reconcile the two choices.

[Reader](history.py) · [Two native double traversals](history.json.gz) · [How to match paths](PASSIVE.md)

## Measurement without the funding order

Use the [Level 2 four homes](PATHS.md#which-readings-are-shared), seed 2026, reversed priority, one unit apiece. Clear each grant through 640. After the known warm-up $7,7,33,33,65,65$, match directed tickets by ordinal in the four signed books. At each of the six numbered outlets, read paths in terminal issue order on that leaf. Pair each mark with the next at the **same** outlet. This uses local issue order even when two issues have the same receipt date. Pool the pairs. Each outlet contributes equally. There is no choice of order between different outlets.

At the first outlet of 7 call the paths $X=(33,0,7)$, $Y=(0,33,0,7)$ and $Z=(7)$, written as issuing homes. The table gives all changed counts per 1,296 pairs. They all occur at that outlet. Each traversal repeats, so the last-to-first comparison is observed.

| Trial | $XX$ | $XY$ | $XZ$ | $YX$ | $YZ$ | $ZX$ | $ZY$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Equal bits | 8 | 1 | 6 | 0 | 4 | 3 | 2 |
| Opposite bits | 7 | 0 | 8 | 2 | 2 | 2 | 3 |

The reader forms this table before inspecting any grant or cut. The two arrangements preserve both marginals, including outlet identity.

## How to realize the comparison

Start at next doors 0000. Give one grant to 33, reaching 0010. Use the [three-grant orders](OFFSETS.md#the-experiment) $W_{00}=(0,33,7)$, $W_{01}=(7,0,33)$ and $W_{10}=(33,0,7)$. For bits $a,b$ use four such orders
$$
 W_{a0},\quad W_{0b},\quad W_{(1-a)0},\quad W_{0(1-b)}
$$
with grants $0,0,65$ between successive orders. Each order ends at 2200 and each intervening triple restores 0010. The four orders have the same multiset for every choice of bits. Complete the 22 grants for $00$ to a balanced circuit using each recurrent opening and buyer pair three times. The same suffix works for **every** choice by the common endpoints and multiset. Call the 648-grant result $B_{ab}$.

Each block has three copies of the balanced census, with $(P,Q,z,f)$ totals $(981,297,189,216)$ in the [forward identity](FORWARD.md). Work, sweep and all single-path means agree exactly. Each outlet sees 108 paths. Its last path is common to the four blocks, so the cyclic pair counts add under **any** concatenation. At the first outlet of 7 the first four marks are
$$
 (X,Y)_a,\quad (X,Z)_b,\quad (X,Y)_{1-a},\quad (X,Z)_{1-b},
$$
using zero-based indexing. The intervening triples make no payments there. These marks recover both bits from the shared record.

The equal trial runs $B_{00}B_{11}$ and the opposite trial runs $B_{01}B_{10}$. Within each block 33's book depends only on $a$, 7's only on $b$, the other two on neither. Thus the entire book of 7 rotates by 324 issues between trials. The others are unchanged. Even the laboratory list of outlet, forward count and signed sweep in grant order depends only on $b$, so it too rotates by one block.

## Three predictions at fixed work

For repeated blocks take $a$ fair and choose $b=a$ with probability $p$, otherwise $b=1-a$. Draw independently across blocks. This randomization is supplied. Every coalition missing 33 or 7 has exactly the same distribution of entire signed books for every $p$, even with fixed origins. With the common block start, 33 need only report whether its second issue was directly funded and 7 whether its fourth was. Those are $a,b$. Both advance by 324 issues per block. Sharing the two bits tests the preparation without disclosing the buyer list. Alternatively the frequency of $YX$ among all first-outlet marks at 7 is $(1-p)/108$ in the pooled law, without block labels.

* **One mark.** Every $p$ gives the balanced distribution. The entropy and forward price stay constant.
* **One previous mark.** Let $A_i,B_i$ be the equal and opposite table entries. Set $c_i=B_i+p(A_i-B_i)$. The joint entropy of a pair and the conditional entropy of the next mark have the same derivative since the first marginal is fixed. It is
$$
 -\frac{1}{1296}\ln\prod_i c_i^{A_i-B_i}.
$$
At $p=1/2$ this equals $\ln(196/135)/1296>0$. The second derivative is $-\sum_i(A_i-B_i)^2/(1296 c_i)<0$ in the interior. Exact substitution places the unique maximum between $0.5417$ and $0.5418$.
* **Full history.** The first-outlet list at 7 is a fixed-length injective code for the two bits per block. Its entropy rate per such mark is
$$
 \frac{\ln 2-p\ln p-(1-p)\ln(1-p)}{108}.
$$
Indeed $n$ whole blocks encode exactly $n$ independent bit pairs. An unknown common phase costs at most $\ln108$ nats and at most two incomplete blocks are lost at the ends. The full six-list record carries the same information per block. Its unique maximizing $p$ is $1/2$.

The two optima remain incompatible among **all stationary block choices** with the same individual fair i.i.d. bit streams at the two leaves. Their one-block law still has the displayed form for some $p$ by the two fair marginals. Additivity of pair counts makes the next-mark test depend only on $p$. In contrast the rate per block is at most $2\ln2$, with equality only for independent uniform bit pairs across time. If any $n$-block law is nonuniform, its entropy divided by $n$ is strictly smaller and bounds the rate above by subadditivity.

Even fixing any finite window length need not fix the rate. Compare independent fair bits to fair independent $a_j$ with $b_j=a_{j-L}$ on a two-sided sequence of blocks. Any $L$ consecutive blocks use distinct independent bits and have exactly the independent law. Choose $L$ large enough to cover every window under test. The separate home processes also agree at all lengths. Yet $n\ge L$ complete shared blocks now carry $(n+L)\ln2$ nats, halving the rate. Comparing the two leaf bits $L$ blocks apart distinguishes the preparations.

Run `python3 -IBS history.py` here, or `python3 -IB history.py --acquire` to repeat both native acquisitions. The deterministic traversals establish the pair table. The entropy rates follow for the specified random preparations. A periodic repetition by itself has zero rate. The comparison leaves open which entropy a physical source selects and why it should enforce the matched means.
