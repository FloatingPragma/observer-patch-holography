# A necessary call order for a low-rate violation

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Integer check](order_cases.py) · [160 transports](order_cases.json.gz)**

Consider the two-index experiment on at most three copies. Let
$$
 8P(3-2P+2P^2)=39/4,\qquad 0.4874384688<P<0.4874384689 .
$$
A Bell violation through $P$ requires a policy with the following structure, up to naming the copies. Apply the test after fixing preparation histories, external Bob settings and coins, and padding unused calls as in [scalar compression](COMPRESSED.md). At least one resulting deterministic Bob policy on three untouched copies must pass **all** these tests.

* All three words precede the first successful sign on every path. Words may depend on earlier success flags.
* On three successes the word order is $A,B,C$ and the first sign is $B$. On exactly two successes the sign orders are $A,B$ on $AB$, $A,C$ on $AC$ and $C,B$ on $BC$.
* The word at $B$ on $BC$ has parity opposite to that on $ABC$. The word at $C$ on $AC$ has parity opposite to that on $ABC$. Here parity means the product of the two entries.
* On each pair the index asked second changes with the first sign. The index at $A$ is the same on $AB$ and $AC$ and different on $A$ alone.
* On $ABC$ the indices at $A$ and at $C$ each vary over the paths. For at least one fixed sign at $B$ the last index varies with the second sign.

In particular a single priority order of sign calls, restricted to the successful copies, always gives a Bell model through $P$. The criteria above are necessary. We do not show that a policy passing them gives a violation. The [unequal flag laws](UNEQUAL_FLAGS.md) handle this last order too and establish the same guarantee for unrestricted policies. These are bounds for supplied laboratory probabilities.

## The half-success event

Use [the mask construction](WORD_PARITY.md) and the [insertion and deletion tests](SWITCHES.md#reductions-and-three-short-tables). A demand at a successful question $j$ on copy $i$ is $D_{ij}y_j$. A mask class records the parity of the two $D$ signs on a copy. It aligns with a word when the demand is constant across its two indices. Each class has probability one half independently. Normalize singleton demands to bit zero by flipping the corresponding scalar table coordinates $R$. Orient each compressed sign bit $a,b,c$ freely by flipping the corresponding $U$ throughout its list.

It suffices to get the half-success product H on six out of eight class triples, with the choices independent of the sign masks $V$. The [mixture at mass $3/4$](WORD_PARITY.md#recover-the-product-distribution) then gives the desired rate and all smaller rates, with a common Alice table prior across settings. Use these sufficient tests.

1. Insert a caller whose demand is constant on $ABC$ if on each of its pairs either its own demand is constant or the partner's demand is the partner's singleton value.
2. Delete a caller whose sign changes no demand on any success set.
3. Use [family I or insertion](SWITCHES.md#reductions-and-three-short-tables) if all demands are constant on $ABC$.

The first sign caller on a given success set has constant demand. On a pair if this caller signs before the other word its demand is its singleton value. Otherwise the other word is fixed, so one class makes that other demand constant. All tests of constancy use all physical paths of the indicated flags and are independent of $V$.

## Where two more classes are needed

Call the first word receiver $A$. When its mask aligns we have H by insertion. Fix the other class at $A$. We need two of the four class pairs on $B,C$.

Here is the count from the [sign-order argument](SWITCHES.md#find-a-second-choice-after-the-first-word-fails-to-align). If $A$ signs before the second word when it succeeds, insert $A$. Otherwise let $B$ receive the second word on that branch and $C$ the third. Let $h$ sign first on $ABC$.

* If $h$ signs before the word at $C$, it is also first on $AB$. For $h=B$, insertion needs only the $BC$ check, giving at least two classes. For $h=A$, align $B$ on its fixed word when $A$ succeeds. Then the demands on $A,B$ are identical on $AB$ and $ABC$. Insert $A$ if first on $AC$, or $B$ if first on $BC$. Otherwise $C$ is first on both pairs. Insert $C$ directly since even if its inclusion varies on the reduced double success the two remaining demands stay unchanged.
* Now all three words precede the first successful sign on $ABC$. If $h\ne A$ is first on either of its pairs, insert it by checking only the remaining pair. If last on both, the caller first on the remaining pair is first on both its pairs. If this caller differs from $A$, align it on $ABC$ and insert it. Otherwise $A$ is first on $AB,AC$. If $h=C$, align $B$ on its fixed word when $A$ succeeds. This gives constant demands at $B$ on $AB,ABC$, and $B$ is first on $BC$, so insert $B$.

Each choice above works for at least two class pairs. We are left with $h=A$ and one order with $h=B$. Write $B^+,C^+$ for alignment on the respective words on $ABC$ and use minus for the other class.

## First sign at A

Here $B^+,C^+$ works by the constant-triple test. To get a second pair examine $B^+,C^-$ and $B^-,C^+$. Suppose insertion has not already given either one.

* In $B^+,C^-$ the demand at $B$ is constant and identical on $AB,ABC$. Blocking its insertion requires variable demand on $BC$ with $C$ first and the normalized demand at $C$ equal to one there. Thus the word at $B$ on $BC$ precedes the sign at $C$. It is fixed and aligns in $B^-$.
* In $B^-,C^+$ the demand at $C$ is constant on $ABC$, and $C$ is first on $BC$. Blocking insertion requires variable demand on $AC$ with $A$ first and normalized demand one at $A$. Thus the word at $C$ on $AC$ precedes the sign at $A$, and aligns in $C^-$.
* In both choices $A$ is first on $AC,ABC$. Blocking insertion requires variable demand at $A$ on $AB$ with $B$ first and normalized demand one at $B$ in both choices.

The normalized demand $\alpha$ at $A$ on $ABC$ is constant and the same in both choices. Select the following row according to $\alpha$. Each pair column lists demands in the indicated order, $d,e,g$ are arbitrary constant bits and $f$ is an arbitrary Boolean function.

| $\alpha$ | Classes | $AB$ | $AC$ | $BC$ | $ABC$ | Count |
|---:|---|---|---|---|---|---:|
| 1 | $B^+,C^-$ | $(b,1)$ | $(1,d)$ | $(c,1)$ | $(1,1,f(a,b))$ | 32 |
| 0 | $B^-,C^+$ | $(b,1)$ | $(1,a)$ | $(d,e)$ | $(0,f(a,c),g)$ | 128 |

In either row orient $b$ to describe the varying demand on $AB$. Orient $c$ in the first row and $a$ in the second to describe the other varying pair. Any orientations are absorbed in $f$. Run `python3 -IBS order_cases.py` to verify H for every row instance. The [reader](order_cases.py) checks the uniform scalar tables, all path masses, successful matches and every failed-slot product using the [integer tests](compressed.py). The [optional search](find_order_cases.py) can regenerate these certificates with NumPy and SciPy. No solver is used in verification.

## First sign at B in the remaining order

The only case left has the pair orders in the statement. Suppose we cannot obtain two class pairs by the tests above.

* In $B^+$ the demand at $B$ is constant on $AB,ABC$. If also constant on $BC$, or if $C$ signs before the word at $B$ there, insert $B$ in both $C$ classes. Thus the word at $B$ on $BC$ precedes the sign at $C$. Its parity is opposite to that on $ABC$, and the index at $B$ varies with the sign at $C$. Now $B^-$ aligns on $BC$. To prevent insertion of $B$ for both $C$ classes in $B^-$, its demand must vary on $AB$ and the normalized demand at $A$ must be one on $AB$.
* In $C^+$ the demand at $C$ is constant on $ABC$, and $C$ is first on $BC$. To prevent insertion for both $B$ classes the demand at $C$ must vary on $AC$ and the normalized demand at $A$ must be one there. Thus the word at $C$ on $AC$ precedes the sign at $A$ and its parity is opposite to that on $ABC$. The index at $C$ varies with the sign at $A$. At $A$ the same unaligned word is used throughout, so both pair indices differ from its singleton index.
* On $ABC$ a constant index at $A$ allows insertion of $A$ throughout. A constant index at $C$ allows insertion of $C$ in $C^-$ for both $B$ classes, since $C^-$ aligns on $AC$. If the last index never depends on the second sign at fixed first sign, delete $C$ in $B^-,C^+$ and delete $A$ in $B^+,C^-$. Indeed, $C$ is last on $AC$ and cannot affect $B$ on $BC$ in $B^-$. In $B^+,C^-$ both partners of $A$ have constant demands on their pairs with it. On $ABC$ only the first sign could change another demand.

This proves every index condition. All words also precede the first successful sign on each singleton path. On $A$ success use the common prefix with $ABC$ if $B$ succeeds and with $AC$ if $B$ fails. On $A$ failure, if the next word succeeds use the common prefix with $BC$. If it fails, only the last copy can return a sign. Dummy calls carry no information. Thus even the submitted words of this remaining policy can depend only on flags.
