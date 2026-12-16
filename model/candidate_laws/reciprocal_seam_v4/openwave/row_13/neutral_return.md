# A return after the first isolated upper

**Given the first recorded opening, at least one in eight releases
has all nine back within eleven seats one sweep later.** A separate
unobserved flight predicts this two-record frequency. Recording the
opening increases the later compact frequency even when the answer
is discarded. The original gap cannot persist with certainty through
four consecutive B appointments, wherever the counting starts.

[Predictions](neutral_return.json) · [Calculation](neutral_return.py) ·
[Native controls and error checks](test_neutral_return.py)

## 2a · What returns

Use the [original two low lines and seven visits](neutral_window.md)
on each N and P path. Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
supplies the wiring. These are simulated follow-ups. Keep all electric
writes, parked companion, fixed faces and zero exterior. Use the same
launch on fresh copies, counting aligned local writes including waits
from before A. Holders 1557806156, 1557806145 and 1557806147 at
444,445,446 compare charge and occupancy with the outer prefix.
Supply the appointments, horizon and binary tests preserving coherence
within each reply.

* G requires one upper U in 0…444 and nothing else in 0…445.
* R requires U at 445 and all seats 0…444 empty.

Both put the other eight in 446…455. On independent copies take the
terminal frequencies g at C10, G and R at B16 with no earlier query.
On a second panel also ask G at B9. Write + and − for this first hit
or miss, with later results **joint per original launch**. Then

    R₊ = g/4,     G₊ = 3g/4,     G₋ = R₋,
    R₊ + R₋ = (G+R−g/2)/2,      G₊ + G₋ = (G+R+g/2)/2.

Thus three terminal frequencies predict the effect of recording the
earlier opening. Lower bounds per million launches, uniformly on both
lines and their coherent combinations and mixtures, are

| Reading | N | P |
|---|---:|---:|
| R without the B9 question | 3,490 | 8,800 |
| B9 hit and R at B16 | 910 | 2,200 |
| Increase in R on asking at B9, pooling the answers | 1,650 | 1,200 |

**Proof.** The first possible path into 0…444 uses C3 to enter 445
and B9 to enter 444. On arrival 445 is vacant. Thus the earlier hit
is exactly U at 444. C10 can bring another
member to 445 with probability at most 1/2. This follows from the
[detuned transfer](../../SPEC.md#the-local-comparison) at g₀=π/4
since |sin w/w| never exceeds its value at g₀ for w≥g₀.
No other contact crosses 445–446 through B16. Hence g is also the
joint probability of the earlier hit with 445 still vacant after C10,
at least half that hit probability.

On this component A15 leaves U at 444 with probability 1/2,
otherwise at 443. B16 moves it to 445 with probability 1/2 if still
at 444. There is no second path into R. On a B9 miss, a later G or R
requires U at 445 immediately after C10 with no stock farther out,
whether it stayed there or entered on C10. This gives equal probabilities
under B16. The union G or R only asks
the inventory in 0…445. Pulled back to B9, it commutes with the
earlier question on the incident support since only C10 can alter that
inventory and does not touch 444. Its full probability survives an
unread query. These facts give the four identities. A free R outcome
alone has no measured history.

**Contact or reinsertion.** After a B9 hit, either the returned U is
adjacent to another member at B16 or 446 is empty and C17 can carry
it in with probability 1/2. All nine can first fit back on their
original ten at C17 only through this latter channel. On separate
copies with the B9 question, no B16 question on the C17 trials,

    Pr(+, R and 446 occupied at B16)
        + 2 Pr(+, all nine on 446…455 at C17) = g/4.

The [two-seat reduction](delayed_gap.md) keeps 440…447 after B2.
The latest relevant contact on 445–446 is C10 and on 446–447 is D4.
No earlier turn after B2 can feed this pair from 448 before D4.
Only columns containing U can pass. The script propagates the two
orders coherently, with their exterior and all idle phases, comparing
the undisturbed amplitude with both recorded branches. The
[earlier calculation](neutral_window.md) independently checks G.
Use its four-input minimum and tolerances, 4×10⁻⁸ plus 2δ+δ² per
form with δ=10⁻⁵. The bounds include three such errors on the
difference. Physical sampling and apparatus allowances remain extra.
The short native test checks the C17 identity with a coherent
spectator, including a second U.

## 1 → 2a · An age-independent limit for this particular split

Ask only the binary G question after each B. From any pass, the chance
of three further passes is **at most .955**. The expected wait to
the first failure is at most 3/.045 sweeps. Thus on the indefinitely
repeated protocol eventual failure has probability one. The bounds
allow arbitrary internal signs, phases and correlations.

To prove it, condition on G. At the next C contact across 445–446,
any admission to 445 makes the next G impossible. It would leave
two stocks in 0…445 until then. On no admission the other eight
move on 446…455 and the single upper moves on 0…444, meeting an
empty 445 at B. The electric price on the outer side is constant
since U and vacancy have equal charge. Thus the surviving one-sweep
map factors as two contractions, one on each side. Bounding the
inner contraction alone suffices, also on entangled inputs.

On that core track three successive C admissions. For each exchange
used below the seats farther outward are empty or U. Thus the
entering field is e=0 or −3 in thirds. Exchange of charge q with a
vacancy has |q²+2eq|/216≤1/8. Its transfer amplitude exceeds
t=.705 in modulus by the sine series through degree seven. Its stay
modulus is at most s=√(1−t²).

Let xᵢ be the norm with 446 occupied before C opportunity i=0,1,2
on the unnormalized core with prior admissions removed. Define yᵢ
similarly for 446 vacant and 447 occupied. Initially z denotes the norm
with both vacant. Then 448 is certainly occupied since only two holes
exist. For normalized input, x₀²+y₀²+z²=1. Loss through the three tests
is at least t²Σxᵢ².

* Immediately after each C filter the occupied norm at 446 is at most
  s xᵢ. D on 446–447 transfers from the 447-only sector with amplitude
  at least t. The interfering stay into 446-only costs another factor
  s. No further turn touches 446 before the next C. Thus
  t yᵢ ≤ xᵢ₊₁ + s² xᵢ for i=0,1.
* Let b be the norm with 447 only in this pair just after the first D.
  Run D backwards to get t b ≤ s x₀ + s x₁. Until the next B no
  contact alters this pair. Its both-vacant component still has norm
  z and 448 is occupied. Applying B on 447–448 gives t z ≤ y₁ + s b.

Hence (x₀,y₀,z) is bounded componentwise by M(x₀,x₁,x₂), where

    M = [1       0        0   ]
        [s²/t    1/t      0   ]
        [s²/t²   2s²/t²   1/t²].

The [three exact leading minors](neutral_return.json) of
t²I−.045 MᵀM are positive. This proves the loss bound. Iterating
in blocks of three gives the claimed waiting time.

**No measurements in flight.** At any four consecutive B stops ask
G on separate fresh copies. Their average is **below .9972**. In
the initial frame let Pᵢ be the four pulled-back pass projections,
v₀ a normalized input, vᵢ₊₁=Pᵢvᵢ and r=‖v₄‖≤√.955. This includes
a purification if necessary. For the four independent terminal miss
probabilities qᵢ=‖(I−Pᵢ)v₀‖², telescoping gives

    1−r ≤ Re⟨v₀,v₀−v₄⟩ ≤ √[(Σqᵢ)(1−r²)].

Use Cauchy–Schwarz on the rejected components. Thus Σqᵢ≥(1−r)/(1+r).
This is an ensemble bound without an assigned first failure time.

**Control.** At a B cut put U at 0 and pack the other eight on
448…455. The first three B checks including that cut are certain
even freely. The first admission can only follow B on 447–448,
D on 446–447 and then C. Withhold just C on 445–446, keeping the
electric wait, and all four checks pass. This tests the dependence on
a live boundary. The three-sweep argument needs two spare places
on the core side and this contact order.

A failure can mean that another member came out. It need not mean
the detached U came back. These results neither bound every other
fragmentation geometry nor establish a mechanical binding threshold,
three persistent tags or a rest scale.

Run from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.neutral_return`.
