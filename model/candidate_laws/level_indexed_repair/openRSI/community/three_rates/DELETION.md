# Three copies through 25/54 at every alphabet size

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact mixture](any_indices.py)**

The stronger mixture in [ANY_INDICES.md](ANY_INDICES.md) works for **any finite number of indices**. Thus every allowed three-copy test in the perfect-word experiment is Bell-local through $p=25/54$. The [two-index result](CORNERS.md) is stronger still. The unrestricted copy question remains open.

We prove a uniform probability of at least $1/4$ for the half-success model by deleting either of two different sign calls when insertion alone would give only $1/8$. The simulation concerns the supplied probabilities of laboratory records. It supplies no microscopic realization.

## Records and available distributions

Use [scalar compression](COMPRESSED.md). Fix the preparation transcript and local coins before the external settings, reduce to untouched copies, pad to three and fix Bob's deterministic policy. On each copy Bob submits a word $y$, gets a flag, chooses an index $a$ and gets a fair sign $z$ on success or a dummy on failure. Alice chooses $(b,d)$, an index and a bit. Conditional on Bob's path, she must get $z y_a^d$ on a successful match $b=a$, and a fair sign otherwise, independently on each copy.

Share independent fair signs $U_c,R_c$ per copy and $V_{cb},D_{cb}$ per copy and index. Alice answers $V_{cb}U_c(D_{cb}R_c)^d$. Fix $V,D$. For every prescribed success set and compressed signs $u_c$ on it, replay the actual policy with replies $z_c=V_{ca}u_c$ at the indices it chooses. The scalar demand at this query is $m_c=D_{ca}y_a$. For fixed masks this gives a bijection between compressed records and physical paths. The transport couples the uniform scalar tables to the compressed records. It enforces $U_c=u_c,R_c=m_c$ at successes, and any choice of $U_c$ or $U_cR_c$ per failed slot is jointly independent fair conditional on the record.

Each distribution below prescribes equal mass for the sign strings on a given success set. Activation means asking for the record law with independent half success on the active slots and forced failure elsewhere. Distributions of activation sets specify mixtures of these laws. We only need a transport for the resulting mixture.

* Every compressed list supports $R$, the product at $22/49$ from [compression](COMPRESSED.md), and $B_0$ from the [four distributions](CORNERS.md#four-distributions-suffice).
* If two demands are constant on the three-success set, all three $G_0,G_1,G_2$ from that table are also available.
* If [insertion or deletion](COMPRESSED.md#which-lists-need-certificates) works, the full-activation distribution $H$ is available, along with all three $G$ distributions. For each proper activation set, give forced failures independent unused tables and use the one- or two-copy rule on the rest.

The aim is to find an event supporting $H$ of probability at least $1/4$ inside an event supporting all three $G$ laws of probability at least $7/16$.

## A first sign on each success set

Conditional on fixed flags before any successful reply, all preceding questions and dummy replies are fixed. If a word is fixed and a question on it can range over $s$ distinct indices on the prescribed success set, the probability its demand is constant is $2^{1-s}$. The set of possible indices is independent of $V$, since the compressed signs visit all physical paths.

Call $h$ the first sign caller on three successes. Its demand there is constant. On a pair $hi$, the reduced singleton for insertion of $h$ is valid in either of these cases.

1. The demand at $h$ on $hi$ is constant. For any frozen table at $h$ the decision to insert success or failure is then fixed. The question at $i$ cannot depend on its own sign.
2. The sign at $i$ precedes the word at $h$. Its demand is identical on $i$ alone and on $hi$, since its question precedes even the flag at $h$.

If $h$ is first on the pair, case 1 holds. If it is last but submitted its word before the sign at $i$, that word is fixed and at most two indices are possible there, so case 1 holds with probability at least $1/2$. If $h$ is first on either pair or case 2 holds on either pair, only one pair remains to check. This gives insertion with probability at least $1/2$. Indeed, the reduced two-success set is valid because the constant three-success demand at $h$ fixes inclusion for any frozen table. Simply feed the corresponding fixed answer into the original tree. This proves both bounds in this case.

Otherwise $h$ is last on both its pairs, and on each pair its word precedes the other sign. Also, all three words precede the first sign on three successes. Omitting any still-pending copy from the success set would otherwise leave $h$ first on a pair.

Name the remaining callers $i,j$, with $j$ first on the pair $ij$. Thus $j$ is first on both its pairs. Whenever $m_j$ is constant on three successes, insertion of $j$ works. If $j$ uses at most three indices on that set, this event has probability at least $1/4$.

For the $G$ laws use the event that either $m_i$ or $m_j$ is constant on three successes. It includes this insertion event. The numbers of indices used by $i,j$ are bounded by $(2,4)$, $(4,2)$ or $(3,3)$, since on each branch of the first sign one caller asks a fixed question and the other can ask at most two. Their alignment events use independent masks. The union thus has probability at least $1-(1-1/4)^2=7/16$.

## Four distinct questions at the last caller

It remains to raise the probability for $H$ when $j$ uses four distinct indices on three successes. This requires the sign order $h,i,j$ on both branches. Fix $V$. On this success set the four values of $m_j(u_h,u_i)$ are independent fair signs over $D_j$. Indeed, the four compressed input pairs visit the four distinct physical questions in some order. Use these disjoint events.

| Pattern on three successes | Additional condition | Rule | Probability at least |
|---|---|---|---:|
| $m_j$ constant | None | Insert $j$ | $1/8$ |
| $m_j$ varies only with $u_i$ | $m_i$ constant on three successes | Delete $h$ | $1/16$ |
| $m_j$ varies only with $u_h$ | $m_h$ constant on $hi$ | Delete $i$ | $1/16$ |

Each pattern has two possibilities out of sixteen. The additional conditions each have probability at least half, since the corresponding question uses at most two indices on a fixed word. Neither uses $D_j$.

In the second line, $h$ cannot change any demand on three successes or on its two pairs, where it is last. In the third line $i$ cannot change any demand on three successes. On $hi$ it cannot change the demand at $h$ by the additional condition, and on $ij$ it is last. These are exactly the hypotheses for deletion. Their union with the first line has probability at least $1/4$.

For the larger event supporting $G$ take the union of this $H$ event with the earlier two-constant event. In particular, the third line may have only one constant demand on three successes. Its $G$ laws follow from deletion and the proper activation subsets.

The same events also support [a stronger mixture of flag laws](FLAG_LAWS.md). The path argument below applies to both choices of weights.

## Why the sign masks still work

Use the [verified mixture](any_indices.py) with weights in the order $R,B_0,G_0,G_1,G_2,H$,
$$
 (117649,137360,723,72000,11800,113177)/452709.
$$
Allocate $H$ by a fixed private coin probability inside the first event and the $G$ laws by fixed probabilities on the unused part of the larger event. This works because the $H$ weight is at most $1/4$ and the combined $H,G$ weight at most $7/16$. Split the remainder between the two universal laws. For the four-question case, use only the displayed patterns and additional conditions together with the two-constant test to select these events. The event probabilities over $D$ are identical for every $V$, as shown next, so the coin probabilities can be the same throughout.

The earlier cases choose distributions independently of $V$. In the four-question case the pattern may depend on $V$. Fix any physical path, including the questions asked. Its probability conditional on the masks and the selected law is just that law's prescribed mass for the corresponding success set and sign string. That mass depends on the success set and law alone. The joint mask law still needs checking, since each successful Alice mismatch has value
$$
 V_{cb}V_{ca}z_c(D_{cb}D_{ca}y_a)^d,\qquad b\ne a.
$$

* Selection never uses $V_j$. Even the pattern at $j$ uses only replies at $h,i$ before the question at $j$. Thus $V_j$ remains uniform conditional on the physical path, all $D$ and the other $V$. If $j$ is a successful mismatch, averaging over $V_j$ gives a fresh fair reply.
* Hold $D_h,D_i$ fixed and average over **only** $D_j$ and the private coins. The pattern table consists of four independent fair signs for every $V$. The constant-demand conditions at $h,i$ do not depend on $V$, since they test all possible physical signs. Hence both the event probabilities and the path mass after this averaging are independent of $V$. In particular $V_h,V_i$ remain independent uniform conditional on $D_h,D_i$ and the physical path. This gives fresh independent signs on the remaining successful mismatches, including at bit one.

Successful matches are deterministic given the path. Failed Alice answers already have the independent fair law conditional on all masks and the path. Together these facts establish the joint conditional law for any one Alice question per copy, including adaptive paths. The transport probabilities within a law may depend on the whole demand list, but its prescribed masses and conditional failed readings are the same on every eligible list.

By the mixture identity the mass per activation subset of size $a$ is $(25/27)^a(2/27)^{3-a}$. The physical records therefore have the product law at $25/54$ and local thinning gives every smaller rate. Run `python3 -IBS any_indices.py` to check the identity. The [mask check](deletion.py) runs with `python3 -IBS deletion.py`. It tests all eight possible preceding sign flips and exhibits a control where changing just one of them changes the deletion rule at fixed $D_j$. For $k\ge2$ this improved rate can also be used as $P$ in the [positive mixture theorem](THREE_LOWER.md#how-far-can-positive-mixtures-go).
