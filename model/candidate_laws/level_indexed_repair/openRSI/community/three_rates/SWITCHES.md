# A larger half-success branch for two indices

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact check](switches.py) · [56 transports](switches.json.gz)**

For two indices in the perfect-word experiment, **every allowed test on at most three copies is Bell-local** through
$$
 P=(1-t)/2,\qquad 24t^3+104t^2+24t=1,\qquad
 0.4819984760<P<0.4819984761.
$$
This raises the [earlier bound](FLAG_LAWS.md) by examining which lists of demands can occur together on the *same* Bob policy when one mask changes. The [Bell violation](../feedback/SECOND_TEST.md) above $0.4945918942$ still leaves a gap. The theorem concerns the supplied experiment. The unrestricted copy question and a microscopic realization are separate.

## The two probabilities we need

Use the [preparation reduction and scalar compression](COMPRESSED.md). Fix Bob's deterministic policy after preparation and padding to three copies. A physical path specifies success sets and signs $z$ returned on the successful queries. Conditional on it, Alice asking for index $i$ and bit $d$ gets $z y_i^d$ on a successful match to Bob's index, and a fair sign otherwise. These laws must hold independently over the copies for every choice of Alice questions.

Use Alice's uniform tables $V_{hi}U_h(D_{hi}R_h)^d$ with independent fair signs. For fixed $D,V$, replay Bob's policy with prescribed flags and compressed signs $u_h$, returning physical sign $V_{hj}u_h$ at query $j$. The list gives the demand $m_h=D_{hj}y_{h,j}$ at each successful question. A transport couples the uniform 64 scalar tables to these records. Success requires $U_h=u_h$ and $R_h=m_h$. Given the record, one choice of $U_h$ or $U_hR_h$ at each failed slot must give independent fair signs.

For a given word the mask at its copy **aligns** when its two entries multiplied by the word agree. This fixes the demand on that word whichever index is queried. With two indices there are just two equally likely alignment classes, distinguished by the product of the mask entries. Flipping the class changes which of the two word parities aligns.

Use the [flag laws](FLAG_LAWS.md). Each prescribes probabilities for success sets and uniform signs conditional on the set. B1 and B3 work on every list. G1 works when two demands are constant on three successes or a reduction applies. H is the half-success product. We will show

* H is available with probability at least $5/8$ over the masks $D$.
* G1 is available with probability at least $3/4$.

The two events need not be nested. They will be chosen independently of the sign masks $V$.

## Reductions and three short tables

Name the receiving copies $A,B,C$. Write $AB$ for exactly those two successes. A demand is constant on a set if it does not vary with any prescribed signs there. Use the [insertion and deletion rules](COMPRESSED.md#which-lists-need-certificates) and [their extension to decreasing flag laws](FLAG_LAWS.md#a-closure-property-of-insertion-and-deletion). The following sufficient tests cover most of the proof. We also use insertion directly once.

* Delete a caller if changing its sign never affects any demand on the same success set.
* Insert a caller if its demand is constant on three successes and, on each pair containing it, either its own demand is constant or the partner's demand equals the partner's singleton demand throughout that pair. Indeed, freezing the inserted table then fixes inclusion on the two-success reduced tree, and either fixes inclusion or leaves the demand unchanged on each reduced singleton.

On any pair, the first sign caller has constant demand. If the first sign precedes the other caller's word, that first demand also equals its singleton value. Otherwise the second caller's word is fixed and can be aligned by one choice of its mask class. The same reasoning applies when the remaining copy has already given a failure, since any dummy answer is fixed.

Here are all the additional H transports needed. Normalize each singleton demand to bit zero by a flip of its $R$ coordinate. Use bits $a,b,c$ for the compressed signs on $A,B,C$. The pair columns list demand bits in the indicated order. Letters $d,v,x,y$ stand for arbitrary constant bits and $f$ for any Boolean function of two bits.

| Family | $AB$ | $AC$ | $BC$ | $ABC$ | Count |
|---|---|---|---|---|---:|
| I | $(b,1)$ | $(1,a)$ | $(c,1)$ | Any three constants | 8 |
| II | $(1,1)$ | $(1,a)$ | $(c,1)$ | $(f(b,c),1,d)$ | 32 |
| III | $(1,0)$ | $(1,d)$ | $(c,1)$ | $(c\oplus v,0,y)$ if $b=0$, $(x,0,a)$ if $b=1$ | 16 |

We may permute the copies or reverse a sign bit throughout its list together with the corresponding $U$ coordinate. This preserves the transport tests. In particular an arbitrary nonconstant function of one bit becomes the displayed bit by a reversal if that input orientation is free.

**Every list constant on three successes supports H.** If no insertion works, each copy must have a pair on which its demand varies and its partner's demand differs from the singleton. Each pair can support only one such direction. The three required directions form a cycle, which after permuting copies and orienting each sign gives I.

## Find a second choice after the first word fails to align

Name $A$ the copy receiving Bob's first word. Its aligned class has probability $1/2$ and supports H and G1 by insertion. Fix its unaligned class. We show that at least one of the four equally likely class pairs at the remaining copies supports H, and at least two support G1.

If the sign at $A$ is read before the second word is submitted when $A$ succeeds, its demand is fixed on every success set containing it. Insert $A$. Otherwise name the second word receiver on that branch $B$, and the remaining copy $C$. On three successes let $h$ be the first sign caller.

First suppose the sign at $h$ precedes the word at $C$ on three successes. Then $h$ is also first on $AB$.

* If $h=B$, insertion of $B$ requires checking only $BC$. As explained above, this works on at least half the classes.
* If $h=A$, align $B$ on its fixed word on the $A$-success branch. The demands at $A,B$ are identical on $AB$ and $ABC$. If $A$ is first on $AC$, insert $A$. If $B$ is first on $BC$, insert $B$. Otherwise $C$ is first on both its pairs and can be inserted. Here inclusion of $C$ on the reduced double success may vary, but the reduced $AB$ demands are unchanged. Singletons work because $C$ is first.

These reductions support both H and G1 on at least half the class pairs.

Now all three words precede any successful sign on $ABC$. For G1, align one caller other than $h$ and $A$ on its word there. This gives two constant demands on $ABC$ on at least half the class pairs. To get H, if $h=A$, align both $B,C$ on their triple words and use the constant-triple result. If $h\ne A$ and $h$ is first on either pair, insert $h$ by checking only its other pair.

It remains that $h\ne A$ is last on both its pairs. The caller first on the pair omitting $h$ is then first on both its pairs. If this caller differs from $A$, align it on its triple word and insert it. Otherwise $A$ is first on both $AB$ and $AC$. If $h=C$, align $B$ on its word on the $A$-success branch. Its demands on $AB,ABC$ are then constant, and it is first on $BC$, giving insertion of $B$.

## The remaining order

Thus $B$ is first on $ABC$ and last on $AB,BC$, with $A$ first on $AB,AC$ and $C$ first on $BC$. Denote by $B^+,C^+$ alignment on the respective fixed words on $ABC$, and by $B^-,C^-$ the other classes.

We can assume none of the easy insertions below has already given us H for any class pair. They force the following entries.

1. In $B^+$ the demand at $B$ is a common constant $b_0$ on $AB,ABC$. Hence to prevent inserting $B$, its demand on $BC$ must vary, and the demand at $C$ there must differ from its singleton for **both** $C$ classes. Thus $C$ has normalized demand one on $BC$. Its sign cannot precede the word at $B$ there. The fixed word at $B$ on $BC$ is unaligned in $B^+$ and so aligns in $B^-$. Consequently $B^-$ must have variable demand at $B$ on $AB$ and normalized demand one at $A$ there, again to prevent inserting $B$.
2. In $C^+$ the demand at $C$ is constant on $ABC$, and it is first on $BC$. To prevent insertion its demand must vary on $AC$, with normalized demand one at $A$ there. The word at $C$ on $AC$ must therefore precede the sign at $A$, and aligns in $C^-$.

All descriptions of constant values and variation here can be tested directly on physical sign paths. The relevant classes are independent of $V$.

**If $b_0=1$**, take $B^+,C^+$. The varying demands at $C$ on $AC$ and $B$ on $BC$ use separate sign bits $a,c$ which we orient independently. On $ABC$ only $A$ can have a variable demand. This is family II.

**If $b_0=0$**, first inspect the following two possible deletions.

* In $B^-,C^+$, the demand at $B$ on $BC$ is constant, and $C$ is last on $AC$. Unless the sign of $C$ can change the demand at $A$ on $ABC$, delete $C$.
* In $B^+,C^-$, the demands at $B$ on $AB$ and at $C$ on $AC$ are constant. Unless the sign of $A$ can change the demand at $C$ on $ABC$, delete $A$.

In both tests $B$ is first on $ABC$. Test influence at each **fixed physical sign at $B$**. Reversing either subsequent input sign at its query does not change whether the later demand varies. Thus these decisions are independent of $V$. Also, the first test concerns the demand at $A$ on physical paths. The variation persists on moving to $B^+,C^-$, since the physical policy and mask at $A$ did not change.

If neither deletion works, the two influences require opposite orders after the sign at $B$. They must occur on different branches of that sign. Orient $b$ so $C$ precedes $A$ at $b=0$ and $A$ precedes $C$ at $b=1$. On the first branch $A$ has a nonconstant function of $c$, and on the second $C$ has a nonconstant function of $a$. Use $c$'s orientation for the demand at $B$ on $BC$, allowing either $c$ or its opposite in the first branch. Use $a$'s orientation for the second branch. With $B^+,C^-$ this is family III.

This exhausts the orders. In each case at least one class pair gives H for all sign masks. Adding back the aligned half at $A$, H is available on mass at least $1/2+(1/2)(1/4)=5/8$ and G1 on at least $1/2+(1/2)(1/2)=3/4$.

## Recover the product law

Use the following unconditional weights at the stated root.

| Law | Weight |
|---|---:|
| B3 | $s=100t^2$ |
| B1 | $1/4-s$ |
| G1 | $g=5t(1-7t-t^2)$ |
| H | $h=3/4-g$ |

The root is unique in $[0,1]$ by strict increase. The [reader](switches.py) verifies the bracket and $0<s<1/4$, $1/2<h<5/8$. Take H throughout the aligned half at $A$ and thin the extra available H event to mass $h-1/2$. This leaves at least $1/4-(h-1/2)=g$ for G1 outside that half, even if every extra H choice used a G1 opportunity. Use fixed private coins for thinning and for the two B laws on the rest.

In units of eight times the probability per subset, the mixture gives
$$
 x=1+3s/50+g/5,\quad
 y=1-2s/25-g/5,\quad
 z=2/3+7s/150+2g/15+h/3 .
$$
Here $x,y,z$ are for one, two and three successes respectively. The flag table gives $x=8P(1-P)^2$ and $y=8P^2(1-P)$. The difference $z-8P^3$ is $(24t^3+104t^2+24t-1)/12$, hence zero. Normalization fixes the empty mass.

Class selection is independent of $V$. For any fixed physical path and $D$, each chosen law gives a mass depending only on its success set and sign count. Thus the sign masks remain uniform conditional on that path and $D$, even if the appropriate transport within the selected law depends on the sign masks. This is precisely the [compression argument](COMPRESSED.md#removing-the-indices-from-the-finite-check) giving all the conditional Alice answers and arbitrary adaptive paths. Local thinning covers smaller rates. The [finite-budget bound](THREE_LOWER.md#how-far-can-positive-mixtures-go) also applies with this new $P$.

Run `python3 -IBS switches.py` beside [compressed.py](compressed.py) and [switches.json.gz](switches.json.gz). Each of the 56 rows uses the earlier 152-entry eligible-table order with a leading multiplier, at rate $1/2$. The verifier checks all masses, table capacities and failed-slot products, including all failures. The [optional search](find_switches.py) regenerates just these small cases with NumPy and SciPy. The common B and G transports have their [own exact verifier](flag_laws.py). No new search over the full family is needed.
