# Six or seven visits to read the ordered score from the ends

**2a · Observer comparison.** Observers 152 and 153 can measure the
initial ordered score of 291 using only the ends of the [Level 2
guide](five_chart.md). Six visits suffice and are necessary for arbitrary
unknown inputs with access restricted to those ends. Waiting one more
visit gives a simpler readout with lower error amplification.

Use release `20261203-electric-seams-v1`, seed 2026120113, Level 2 manifest
SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.
Index 152–288–291–290–153 by 0…4. Keep five occupied colour holders, the
same exterior and the registered order. Start just after 23. Count local
continuing records including waits. This is a calculated follow-up using
supplied equivalent copies, matched visits, end resets, aligned bases and
comparison of the two logs. The four common bases are the computational
one and the three bases with columns exp(2πi(aj²+bj)/3)/√3 for row j,
column b and setting a=0,1,2.

## Which colours to compare

Draw one common basis uniformly per trial. Each end supplies an independent
uniform tag in it before its first contact. Use fresh copies for the
two stopping times.

| Visit | Contact | Operation |
|---:|---|---|
| 1 | 12 | Allow the exchange, with no measurement. |
| 2 | 01 | At 152 record y₁. |
| 3 | 34 | At 153 record y₃. |
| 4 | 23 | Leave both interior holders alone. |
| 5 | 12 | Leave both interior holders alone. |
| 6 | 01 | For the six-visit detector, reblank 152 just before the contact and record z there after it. Otherwise let the contact run. |
| 7 | 34 | For the seven-visit detector, reblank 153 just before the contact and record z there after it. |

A blank is a uniform colour other than that end's **original tag**.
Keep failure if either first answer matches its own tag. On joint
success compare the following three frequencies, averaged over the bases.

    v = Pr(y₁=z),     u = Pr(y₃=z),     h = Pr(y₁=y₃).

They are conditional on joint success. Choose one comparison by a fresh
lottery on each success, retaining its match bit. Use weights 16,32,1
for v,u,h at six visits or 1,2,0 at seven. The unconditioned record has
three flags with probabilities (8/9, R/9, (1−R)/9).

| Stop | Conditional match rate R | Initial mean Q | Gain K |
|---|---|---|---:|
| 6 | (16v+32u+h)/49 | 16−49R | 261.988647 |
| 7 | (v+2u)/3 | 9−24R | 162.415078 |

Thus ε error on the unconditional match frequency costs at most 441ε or
216ε on Q. The gain concerns the entropy of these three pooled flags.

## 1 · Why both estimates work

Let S swap two colours, P=(I−S)/2 and T=(I+iS)/(1+i). The target is the
mean of q=P₁₂+2T₁₂†P₂₃T₁₂ before visit 1. Call the odd rates just after
it p₁₂ and p₂₃. Since P₁₂ commutes with that contact, Q=p₁₂+2p₂₃.
The first [tag mismatch](boundary_read.md) at each end projects the
neighbour on the reported ray and leaves the tag there. Each succeeds
with input-independent probability 1/3, including on entangled inputs.
Joint success therefore has probability 1/9. Conditional on the replies,
the tags are independent and uniform among the two other colours at
their respective ends.

In that basis let j be the letter one would read on 2 after fixing the
two replies. Equivalently, average over the diagonal of its conditional
matrix. No such measurement is performed. The common-basis mean equality
operator is (I+S)/4, hence Pr(y₁=j)=(1−p₁₂)/2 and
Pr(y₃=j)=(1−p₂₃)/2. With a diagonal partner T averages the two colour
probabilities on each output, since the commutator has zero diagonal.

* **Seven.** At 23 the right tag on 3 mixes with 2. Subsequent contacts
  12 and 01 act on discarded outputs. At 34 the complement blank cancels
  the right tag contribution, giving Pr(z=k)=(1+[j=k])/4 after averaging
  the blank. Here brackets denote indicators. Thus v=(3−p₁₂)/8 and
  u=(3−p₂₃)/8.
* **Six.** At 23 the colour retained on 2 mixes with the right tag x₃.
  Then 12 and 01 transfer this mixture to the left end with the same
  visibility 1/4. The result is
  Pr(z=k)=1/4+([j=k]+[x₃=k])/8.
  Now x₃ differs from y₃ and matches y₁ with probability (1−h)/2.
  This gives v=(6−p₁₂−h)/16 and u=(5−p₂₃)/16. Keeping h cancels the
  extra contribution exactly.

**Earlier control.** Give the ends identical independent initial colours.
Prepare the interior by inverting the first 12 turn on the words 000
and 010 in zero-based colour notation. The initial means are 0 and 3/2.
After visit 1 the inputs at 1 and 3 coincide across trials. Through
visit 5 no signal from the differing colour on 2 has reached an end.
Even adaptive measurements and memory there have the same laws. This
bound uses the stated start, uninterrupted interior visits, and no
side channel from the preparation or interior.

## Entropy calibration

For the [ordered reference](five_reference.json) at β=2 ln(2)/3 the
27 label probabilities are proportional to exp(−βq) in the score basis.
Their mean Q₀ is .575506383. Write Q=a−bR and R₀=(a−Q₀)/b. Then

    K = 9bβ / ln((1−R₀)/R₀).

Indeed the interior cross entropy against that reference changes by
βΔQ. The three-flag cross entropy changes by
ln((1−R₀)/R₀) ΔR/9. They cancel with gain K, giving the
[finite entropy identity](exterior_balance.md) for one triple, with its
own pair of relative entropies. The two instruments read the same
quantity with different gains. Neither supplies a proper boundary area.

[Checks](test_five_ends.py) contract the tag and blank instruments and
compare both end estimates with the input operator on all 27 interior
columns, to absolute tolerance 3×10⁻¹³. They also check the earlier
control, positivity of each flag and the gains.

```sh
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_five_ends.py
```
