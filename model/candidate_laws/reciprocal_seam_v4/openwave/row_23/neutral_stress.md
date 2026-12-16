# Measure a moving exchange current from one holder

**Slot 3 can distinguish opposite currents even when the total and all
initial pair prices agree.** Its terminal frequencies predict a later
reading at slot 1. The current crossing each link obeys its own local
momentum balance, with the same pressure determining the wall correction.

[Calculation](neutral_stress.py) · [Rates](neutral_stress.json) ·
[Checks and direct v4 replay](test_neutral_stress.py)

## 2a · Three terminal questions

Use the six [neutral holders and release](neutral_balance.md) at entry
1235, Level 202 r13952. Slot 3 is 1370899716, slot 1 is 1370901816.
Release before B=(23,45), then A=(12,34,56), counting continuing records
including waits. Each terminal reading is on a fresh preparation with
no earlier intervention. These are simulated follow-ups.

Start with u=040440 or v=044040. Supply one isolated [native turn](../../SPEC.md#the-local-comparison)
on 34 for preparation, then use the unaltered live schedule. Up to phase
the arms are (u+i v)/√2 and (u−i v)/√2. They have the same label law,
every initial swap rate agrees by conjugation, and their total Q is 6.
They are mirrors, so the summed active price agrees at every visit.

For **any** mixture or coherent launch on the span of u,v let pₜ be
slot 3's probability of a 4 after t visits. In the units below,

    J₃₄(0) = p₀ + 4p₂ − 7/2,        Q = 7 + p₀ + 4p₂ − 8p₃
    Pr(slot 1 sees 4 after four) = 1/8 + 9p₀/16 + p₂ − p₃.

The test compresses each effect to two dimensions and checks the identities
entry by entry. The first two stops 0,1 alone miss the current.

| Prepared from | p₀ | p₁ | p₂ | p₃ | J₃₄ | Held end rate |
|---|---:|---:|---:|---:|---:|---:|
| u | 1/2 | 3/4 | 1 | 11/16 | +1 | 23/32 |
| v | 1/2 | 3/4 | 1/2 | 7/16 | −1 | 15/32 |

Independent exponentiation reproduces both predictions. Simultaneous
absolute rate errors ε cost at most 5ε per current and 57ε/8 on the
two-arm prediction minus the held difference. Below ε=2/57 the latter
allowance is smaller than the 1/4 signal.

**Control.** On the larger three-upper sector mix each launch equally
with its label complement. Interchanging all 0s and 4s commutes with
all turns and currents. The two currents remain opposite, while *every*
single-site 4 frequency is 1/2 forever. The detector needs its preparation
calibration. Joint measurements remain available.

## 1 · The link current itself carries momentum

Use the positive ordered site readings q of [neutral_balance](neutral_balance.md).
At cut t write P for an odd probability and dᵢ for the upcoming active
rate at site i, zero on waits. Orient links to the right. The [existing
current](clock_flux.md) Jᵢ(t) is zero at active links and outside, and
(qᵢ−dᵢ)−(qᵢ₊₁−dᵢ₊₁) on idle link i. Define **site pressure**
Hᵢ(t)=qᵢ−P_left−P_right with absent links zero. Then

    qᵢ(t+1) − qᵢ(t) = Jᵢ₋₁(t) − Jᵢ(t)
    Jᵢ(t) − Jᵢ(t−1) = Hᵢ(t) − Hᵢ₊₁(t).

The first equation is the [ordered transport identity](../row_26/source_transport.md).
If i is idle its previous current is zero. The two H terms subtract the
same idle P, leaving Jᵢ. If i is active the previous idle current moved
that much q from left to right. Both previous active rates were preserved
by their own visit. Subtracting them now leaves −Jᵢ(t−1). This proves
the second equation on interior links for either matching and any path
length with the same turns. H at an end equals its adjacent odd rate.
The second equation applies when both visits exist.

Unlike the [centred tensor](../row_26/stress_balance.md), this places
momentum on the very link carrying energy. It gives a symmetric discrete
balance with one link and one visit as units. The sum of q−H times π/8
is exactly the mean exchange action derivative over the preceding and
following visits, since each adjacent odd rate counts twice. On a triple
with active a and idle b the pressure is

    H = 2Tₐ†PᵦTₐ − Pᵦ = SₐPᵦSₐ + (i/2)(SₐSᵦ−SᵦSₐ).

It can be measured by two odd questions on separate copies, with a
supplied isolated turn on one. Its spectrum here is −1/2,0,3/2.
On this code H₃=1/4+J₃₄/2 and H₄=1/4−J₃₄/2.
Dropping the imaginary term would lose the entire current contrast.

On a sweep-steady input each current vanishes. Its two-visit sum is zero
by prefix conservation and one visit is active. Thus pressure is spatially
constant at each cut. On the matched changes in [neutral_balance](neutral_balance.md)
the wall change vanishes, so ΔH=0 and Δq=(0,b,b+c,b+c,b,0) at both
appointments. This is a spatial statement beyond the total price.

### Can the two outer contributions be moved to the centre?

**Only if b=0 already**, for assignments repeating with the two cuts
and preserving these two balance equations, zero exterior energy current,
the total and the **sitewise** action trace q−H. In fact, even allow the
pressures to change. The difference d between two q assignments is also
the pressure difference. Eliminating their current difference gives

    dᵢ(t+1)+dᵢ(t−1)=dᵢ₋₁(t)+dᵢ₊₁(t),    d₀=d₁, d₇=d₆.

The endpoint conventions follow by using zero current outside. The mean
over the two appointments has vanishing second spatial difference, so is
constant by the left endpoint and zero by the total. The alternating
part has coefficients `(-1)^(i-1) (2i-1)` times its first value. The right
endpoint forces that value to vanish. Even without recurrence, fixing
the left pressure for all times gives d₁=0 and the same equation forces
every dᵢ to vanish successively.

The trace requirement matters. On the stationary contrasts alone adding
b(0,−1,1,1,−1,0) to q at both cuts preserves total, first moment, currents,
pressures and boost. It moves the support to 3,4 by changing the trace
at four sites. Here each wing can use its own neighbouring crossing rate.
This tests localization of the measured exchange response in this
dictionary. It gives no conversion of slot membership to proper radius.

## 2b · A conditional test of the ruler

Put Cₜ=Σ i qᵢ(t), Pₜ=Σ Jᵢ(t). Then Cₜ₊₁−Cₜ=Pₜ and the discrete boost
Cₜ−tPₜ changes by −t(H₁−H₆) from t−1 to t. For assigned positions Xᵢ,
the first moment change instead equals Σ(Xᵢ₊₁−Xᵢ)Jᵢ. Requiring the same
conversion to Pₜ for all inputs forces **every gap** to equal that
conversion. The current effects on the idle links have full ranks 3 and
2 in the two layers. This fixes relative gaps conditional on the boost
rule and a common unit. It supplies neither that unit nor an observer's
physical boost. A calibrated spacetime stress, transverse pressures and
gravitational strength remain open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.neutral_stress` from RER.
