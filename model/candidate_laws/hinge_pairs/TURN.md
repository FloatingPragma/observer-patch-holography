# Can receivers separate a local turn from a shift of the delivery list?

[Plan and loss of rank](TURN_PLAN.md) · [Reader](turn_reader.py) · [Slot registration](turn_frames.py) · [Trial](turn_trial.py) · [Tests](test_turn_reader.py)

**On Hinge Pairs the corner differences independently recover all 1,260 directed contacts, their relative offsets and the correspondence of the three slots on every contact.** The receivers also identify an intervening local response which a change of partner or lag cannot replace in this family. The final law remains open.

## 2a · Two readings of one packet

On each screen all homes record the three incoming words per side per local delivery. One reader keeps their [sum modulo 251](BYTE.md). The other discards it. It keeps two numbers modulo 241, using $w=15$ with $w^2+w+1=0$:

$$
x^+=x_0+w x_1+w^2 x_2,\qquad
x^-=x_0+w^2 x_1+w x_2 .
$$

Adding a common value cannot change either number. They specify the two differences because the three characters of a cyclic permutation are independent over this field. The reader works on actual integer deliveries after settlement. These are complementary measurements with shared preparation and grouping. They are not statistically independent samples.

The controller shuffles homes, lanes and corner slots. A home uses one unknown ordering of its slots throughout, the same on all three sides. It reports 22 complete successive groups after missing the first eight to ten. Each projection has its own hidden nonzero factor per home. Both fits and recursive predictions are made separately. Neither reader gets the contacts, orientation, opening, gains or local starts.

## 2a · Which reading locates the turn?

Use the [local reflection](README.md) to derive a comparison at any age. Let $G$ be the raw gain and $K=G^2$. At one home write $m_t$ for the three corner means, $U_t$ for the three external totals and $d=1/h$ for the number of inputs per corner. The internal total is $d m_t-U_t$. In the local cyclic order let $Jv$ at slot $i$ be $v_{i-1}-v_{i+1}$. In the two-step rule the extra opposite pairs cancel at the intermediate delivery. The two turns around the corners contribute $2GJm_{t+1}$. Thus

$$
m_{t+2}=h(U_{t+2}+K U_t)+(1-6h)K m_t+2hGJm_{t+1}.
$$

The sum removes $J$ entirely. The two combinations multiply its action by opposite factors $\pm(w-w^2)$ in the original order. Reversing the local order exchanges those signs.

Test each possible partner, both choices of which combination it receives, and all integer lags $l$ from $-3$ to $5$. In one combination write $x_t$ for the input on the chosen lane, $u_t$ for the sum across the three lanes and $z_t$ for the partner's reading at its own position $t+l$. Reflection gives $z_t=A(2m_t-x_t)$ in that combination. The directed coefficient $A$ includes the send sign, gain, change of readout scale and slot correspondence. Substitution gives

$$
z_{t+2}=-A x_{t+2}+B u_{t+2}+E x_t+F u_t+L x_{t+1}+C z_t+D z_{t+1}.
$$

Fit all seven coefficients freely for $t=3,\ldots,14$ in zero-based positions. Require

$$
h=B/(2A),\quad K=F/B,\quad C=(1-6h)K,\quad E=AC,\quad L=AD,\quad D^2=-12 h^2 K .
$$

The two fits must have the same $h,K$ and opposite $D$. For a slot $i$ sent to $\eta i+b$ modulo three, $\eta=\pm1$ selects the receiver's combination. The two transmissions have factors $w^{\eta b}$ and $w^{-\eta b}$ times the same directed scale. Their ratio therefore determines $b$. This recovers the slot permutation without supplying the names of the corners.

**Exclusion test.** On the first nine comparisons, four row combinations annihilate the five sender columns. For a fit, all three-by-three minors on the resulting three reply columns must vanish. Solve the survivors on all twelve comparisons. On the matched runs below every consistent candidate in both channels has full rank in each. Explicitly check for a solution with both intermediate coefficients zero even before imposing the physical coefficient relations. There is none among the 17,622,360 choices per law. A separate Level 0 test visits all 61,560 choices without the filter.

## 2b · From slot comparisons to a common surface

Use the [recovered rings](RINGS.md). At one home try all six assignments of slots to incident rings. For each adjacent pair require the two shared rings to retain their names, with the remaining slots matched. Propagate each assignment and test every revisit. On every matched release just one assignment survives. Going round any five-sided ring fixes exactly one slot. Going round a six-sided ring fixes all three. Every recovered assignment matches the withheld incidences.

The two readers agree on every partner and every relative origin under the [one-delivery convention](LATE.md). They independently check the later readings without using new inputs. The [Pairs](turn.json) and [Corners](../hinge_corners/turn.json) receipts include the SHA-256 digest of each kernel trace. Both kernels execute the full repair and verify all forty deliveries by a second implementation.

| Level | Root | Opening | Directed contacts | Held sums per law | Held differences per law |
|---|---|---|---:|---:|---:|
| 0 | 0 | 14130294 | 60 | 480 | 960 |
| 1 | 12 | 14130295 | 240 | 1,920 | 3,840 |
| 2 | 7 | 14130296 | 960 | 7,680 | 15,360 |

Reverse tree priority on Level 1. Both readers predict every held byte. Dropping the intervening terms in the fitted rule misses 20,071 of 20,160 difference bytes on Pairs and 20,077 on Corners. Pairing equal reported slot numbers misses 20,069 and 20,061 respectively.

## 2a and 2b · Change the actual routing

In [another experiment](../hinge_corners/turn_routing.json) use Hinge Corners at the same three levels and roots, openings 14130297 through 14130299. Run once with matching endpoints and once with the kernel carrying each **original** slot number straight across the contact. Keep the same repair, local turn and anonymous detectors. On the straight control at Level 0 the separate rank test fails for reported lane 45 against 53 at lag zero. The first equation has rank seven and the second six. Use the three transmissions allowed by the full first fit and require every row of the second to agree. Just one survives. Both matched and straight releases at the fresh Level 2 pass without that recovery.

All 50,400 raw lane sums agree across routings, as do the contacts, offsets and fitted local terms. Each routing predicts all its own reserved differences. Only the matching rule admits the common assignment to the surface. The two rules applied to one another's last input groups miss 20,069 and 20,084 later difference bytes, respectively, out of 20,160 each. Thus the difference channel tests how the surface is joined independently of the sum.

**Limit for OPH-09 and OPH-10.** These comparisons identify a local dependence on the intervening reading, even with an unknown lag. A common shift of the entire outgoing packet remains indistinguishable from shifting its transit by the same amount. For instance, holding the computed reply for one unit with immediate transfer gives the same received sequence as releasing it immediately for one unit of travel. There is no independent send stamp here. The test assumes one complete group at each local step. It establishes neither proper duration nor a third spatial direction.

```sh
python -B -m model.candidate_laws.hinge_pairs.turn_trial
python -B -m model.candidate_laws.hinge_pairs.turn_trial --control
python -B -m model.candidate_laws.hinge_pairs.turn_trial --routing
```
