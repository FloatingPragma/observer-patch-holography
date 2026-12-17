# One comparison bit for the symmetric quotient

**2b · Shared receipt coordinates.** Sending $e,f,g$ to the three unit axes and $h$ to $-(1,1,1)/3$ loses information even with a receiver's own count. One bit from C restores the four-coordinate lift for all seven receivers on the [registered chart](../../receivers/glue.py). This recovers the seven counts. Distinct homes with the same lift can still coincide.

[Four records](proof.json) · [Inverse and source check](find.py) · [Count and port calibration](../../receivers/assess.py)

Write $D=3728$, $r=t_C$, $b=t_B$, $p_i=[t_{A_i}<r]$ and $k=\sum p_i$. For $x=(a,l,c,d)$ the projected numerators in sixths are $I=2a+l-3c$, $K=2a+l-3d$ and $(I,6l-I-K,K)$. For a relative reading add the known projected anchor first.

| Keys | Four lifts | Common numerator | Equal own counts |
|---|---|---|---|
| 1597151160, 1597150344 | $(2,6,4,4)$, $(8,6,8,8)$ | $(-2,40,-2)$ | $A_0=7$ |
| 1565594244, 1565594260 | $(3722,3713,3720,3720)$, $(3728,3713,3724,3724)$ | $(-3,22284,-3)$ | $(B,B^-,B^+)=(12,11,13)$ |

All four opening loads equal one. The second pair agrees even on all seven ingress slots.

## Why one bit suffices

The [survey](../../receivers/survey.json) checks $p_0=[\text{C slot}=0]$ on each shared home. C can send
$$ p_0\ \mathrm{XOR}\ [r+1-2p_0>3725]. $$
The expression inside the bracket is $t_{A_0}$ before comparison. An alternative invariant under permuting the near neighbours is $[k=1\text{ or }(k=3\text{ and }r>3726)]$, computed after comparing the near reports.

Here is the full argument using the [signed extrema](../../receivers/glue.json) and [seven special rows](../../receivers/four.json). Two distinct lifts with the same quotient differ, in one order, by $(3m,0,2m,2m)$ for a positive integer $m$. To keep a specified receiver's extremum unchanged, the fixed slot $l$ must attain that extremum at both rows. At near receivers take the maximum after subtracting the anchor. At far receivers take the minimum.

* On ordinary rows (case 2, $b>1$, $k<3$), $a=D-b$, $l=r-2p_0$ and $(c,d)=(r-2p_1,r-2p_2)$. Since $r+b$ is even, $l$ cannot equal the far minimum requirement $D-3-b$. Equal $l$ fixes the parity of $a$, forcing $m$ even. Both $c,d$ range from $l-2$ to $l+2$, hence $m=2$ and the lead masks must be $6,1$ in order. Only $A_0$ has equal count. Its count stays fixed as $p_0$ flips.
* On triple rows (case 2, $b>1$, $k=3$), $a=r$, $l=D-3-b$ and $c=d=\min(r-2,D-4)$. Here $l\le r-3$ by the $A_0$ extremum and parity, so no near count can tie. On either piece of the minimum the slope in $r$ is one or zero. A secant of slope $2/3$ must straddle $r=3726$ strictly. Now $p_0=1$ stays fixed while the threshold bit flips.
* The seven remaining lifts are listed in the receipt. Three admit a far extremum at $l$, with distinct $l$ in $D-4,D-3,D-2$, outside the triple range. Four admit a near extremum at $l$, all for $A_0$. Their $c-d$ are $2,-4,-5,-3$. Only the first can match an ordinary difference. It has $a=D,l=D-2,c=D-4$, whereas a matching ordinary row would have larger $c=r\ge D-2$ but smaller $a$. This contradicts the kernel direction.

For an explicit inverse use $l=(I+J+K)/6$ and $q=I-l=2a-3c$. The ordinary cases offer $2a=q+3(l+e')$ for $e'=-2,0,2$. The triple cases offer $a=6-q$ or $2a=q+3(D-4)$. Check the slot formulas, seven exceptions, own count and bit. At least one extra binary comparison is necessary on this fixed quotient because the two pairs above are genuine aliases.

## Reproduction

Run from the research repository root. The full census hypotheses are inherited from the linked certificates. This check compares four 11-byte rows at retained offsets against the joined file if supplied and does not recompute its full hash. The file hash and Level 202 run manifest are recorded in the receipt.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.cycle.symmetry
python -B -m "$pkg.find" --check
python -B -m "$pkg.find" --check --joined "$OPH_STAGED_202/v5-matched.bin"
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/cycle/symmetry
```
