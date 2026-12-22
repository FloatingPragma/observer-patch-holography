# Does normal packet delivery select the boundary?

**On the named register, no choice of delivery step at four
receivers gives one positive area coefficient at both sizes.**
This includes selecting a different receiver and step for each
size. The receiver can distinguish more as packets arrive. The
information gained still fails this particular area test.

[Records](front.json) · [Reader](front.py) · [Audit](test_boundary.py)
· [Earlier timing question](DEADLINE.md)

## 1 · Which records?

Use all 2,120 complete executions on L2-1552002 for support only.
For every origin take all three contact words on active label 5
with the sender attached. The order on 5 is fixed. The final
delivery sweep brings the last active versions one hop at a time
after the stop. Start each receiver's count at its own stop and
include the origins in the sweep through the given delivery step.
The final empty check seals the record. This tests a question of
the final packets. Earlier prefixes can already be available
during repair. A hop count here measures delivery, with no
identification as a physical distance.

The [law](../../unison/versions.py) preserves full records. This
question omits analog offers, other active labels and hand signs.
Do not condition the alphabet on the run length. The four
receivers with verified seals throughout are 0, 319, 294 and 258.
The independent check uses [the delivery routine](../../chime/delivery.py)
and counts equal visible transcripts directly.

## 2a · Which histories can a receiver distinguish?

The seven decisions around 295 place one double among eight
seats. Each of the two other trees leaves one vacancy among
four seats. The [slot check](test_trials.py) fixes the remaining
contacts. On a tree the terminal seat identifies every transfer
on the occupied path. The unused choices compare singles with
singles. This fixes all the words on that tree. Each seat also
determines a different final load pattern. Thus there are
$8\cdot4\cdot4=128$ different complete word arrays.

The first 960 trials show 125. Adding the repeat gives 126.
The input intervals complete **128/128**. No missing array was
filled by simulation of an isolated branch. The panels have
different sampling weights. Only support is pooled. Every
combination has positive probability at the two widths since
all required winner directions have positive probability.

At a fixed delivery step, a named transcript fixes a separate
equivalence class of seats on each tree. The full completion
count is the product of those three class sizes. The audit
checks this on each observed array and all 90 receiver steps,
including step zero and ending just before seal.

## 2b · What the two sizes require

Balance the preparation polarity and omit it from the register.
The eight seats have probabilities $(1-q)/4$ each inside and
$q/4$ each outside. The two vacancy trees each have uniform
marginals. They need not be jointly independent of the first
tree. Taking log of the completion count gives a sum, so its
mean depends only on these marginals. **Every fixed delivery cut
has $K=a+cq$ independent of width.** This works for any setting
independent selection of the named words, even one outside the
four receivers. The particular slopes depend on which words
were delivered.

| Receiver | Last nonempty step | First step distinguishing all 128 | Positive slopes |
|---|---:|---:|---|
| 0 | 23 | 17 | $\ln6/2,\ln2/2$ |
| 319 | 21 | 17 | none |
| 294 | 21 | 16 | none |
| 258 | 21 | 14 | $\ln6/2,\ln4,\ln2/2$ |

Slopes compare the average log multiplicity of the four exterior
seats to that of the four inside seats. For example, step 14 at
home 0 receives words from 223 origins. The upper and lower positive
slopes over all these choices have ratio four.

At fixed volume the [area derivative](GEOMETRY.md) is proportional
to $\Phi$. With $s=\sin^2\chi$, substituting $x=s z$ into
$B=\int_0^s\sqrt{x/(1-x)}\,dx$ and rationalizing gives

$$
 \frac{\Phi}{s^2}=\frac32\int_0^1
 \frac{\sqrt z(1-z)}{(1-sz)(1+\sqrt{(1-s)/(1-sz)})}\,dz .
$$

This is strictly increasing. The larger to smaller s ratios
are 2.1097 at q = 0.75 and 2.1210 at q = 0.95. The ratios of
area derivatives therefore both exceed four. No pair of the
positive slopes above can match. Fix each cutoff locally along
the corresponding variation. A cutoff selected from outcomes,
an additional timing signal, or a different alphabet is a
different test.

The [two-home count](PAIR.md) breaks this factorization by merging
the two possible senders of a split answer. That operation is
supplied. A physical candidate needs to show how a receiver's
actual comparison brings the two inputs together. These records
still permit the original labelled replies to be read.
