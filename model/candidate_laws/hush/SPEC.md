# Hush · the law

[What the records show](README.md) · [Premises](SCORECARD.md) · [Numbers](results.json)

Hush is a repair and memory law on the sphere of the reciprocal seam law. Four rules act at every step of a corner's own count. The first two are those of the reciprocal seam law. The third lets the screen registers forget, and the fourth writes the only records of them. Observers never read b or E. They read coins, and they describe their coin records as measurements on a 2+1D quantum field.

## 1 · Matter

The fair repair of the reciprocal seam law, unchanged ([`matter.py`](matter.py)). Loads are 0, 1 or 2. Seven labels carry the charges 0, +1, +1, +1, 0, −3, −3 in thirds of e. A contact compares the loads of its two cells.

- Equal loads: nothing happens.
- A tie (loads differ by 1): a fair coin decides whether the two stocks stay or change places whole.
- A strict pair (loads differ by 2): the double and the vacancy become the two weak singles, in an order that a fair coin picks.

The seam's from-cell writes E′ = E + q(new) − q(old), so every cell keeps its Gauss balance. Every round serves every contact once, in the order of sealed ballots. A sphere is at rest when every load is 1. Then no contact can change anything, and the matter writes nothing more.

## 2 · Screen step

The screen registers move by the step b′ = b − h A⁻¹Cᵀ E, E′ = E + h C b′ with h = 1/3 and [E_s, A_f b_f] = i C_sf ([`sphere.py`](sphere.py)). Its modes turn by the step angles θ_j = 2 arcsin(h √k_j / 2). The band reaches π/3, and the lowest nonzero mode sets θ₁.

## 3 · Memory

Every corner f keeps a bank of blank qubits ([`memory.py`](memory.py)). Qubit r turns by Ω_r = (r − ½) 2π/τ per step, so the bank covers the band (0, π/3] in steps of 2π/τ. While it dwells it feels the corner's register b_f through

    H_int = γ √A_f b_f X_r / √2,   X_r = |0⟩⟨1| + |1⟩⟨0|,

with one gain γ for every qubit. Every τ steps the bank is sealed. Its qubits are set aside, never act again and are never read, and fresh blanks take their place.

| Setting | Rule | Level 3 | Level 4 |
| --- | --- | ---: | ---: |
| Dwell | τ = ⌈c/θ₁⌉, c = 256 | 2951 | 5895 |
| Qubits per corner | cover (0, 1.05 π/3] | 518 | 1033 |
| Gain | γ = √(4h/(Qτ)), Q = 10⁴ | | |

## 4 · Coins

Every corner X holds one coin per step ([`coins.py`](coins.py)). The coin is a fresh blank qubit turned to |+⟩. It couples to the corner's register b_X for one instant,

    U = exp(−i g √A_X b_X σ_z / 2),

and is read sharply. The outcome is copied into the corner's journal. After an even number of its own coins the corner reads σ_y, a **probe coin** with outcome o. After an odd number it reads σ_z, a **kick coin** with outcome s. The coupling is g = √(n_c / 3751.5) with the coin occupation n_c = 0.01, so g = 1.633 × 10⁻³.

## Carrier

At rest every cell holds one single, the five-level code C³ ⊕ C² of the echosahedral carrier with twelve ports. Observers pulse the ports of a held single with the service of the reciprocal seam cell, U_p(t) = exp(i t H_p). [`carrier.py`](carrier.py) checks the four conditions of the gauge theorem on this cell.

## Records

The journals hold the repair events of the matter and the coin outcomes. The sealed banks are not records that anyone reads. At Level 3 they carry between 10⁻⁵ and 10⁻⁴ quanta per field mode per dwell, too few for any reading.

## Settled

A sphere is settled when (1) every load is 1, (2) the covariance of the screen registers is within the tolerance 10⁻³ of the law's fixed point and (3) the mean displacement left by the seam writes is below the same tolerance in units of each mode's quiet fluctuation ([`law.py`](law.py)).

| | Level 3 | Level 4 |
| --- | ---: | ---: |
| Preparation seed | 1803 | 1804 |
| Rest (all loads 1) at round | 764 | 7,073 |
| Settled at round | 2,219,152 | 4,863,375 |
| Occupation left by the memory, mean (largest) | 1.2 × 10⁻⁴ (1.15 × 10⁻³) | 6 × 10⁻⁵ (1.16 × 10⁻³) |
| Occupation added by the coins, every mode | 0.0101 | 0.0101 |

## What one coin does

In the Wigner representation let λ = g√A_X/2 and let δ shift x_X by g/(2√A_X). A coin maps the Wigner function W of the screen registers to

    probe coin, outcome o:  [W(z − δ) + W(z + δ)]/4 + (o/2) sin(g√A_X b_X) W(z),
    kick coin, outcome s:   W(z − sδ)/2.

Three consequences are exact.

1. P(o) = ½(1 + o⟨sin(g√A b)⟩). This is ½ in every state whose b is symmetric about zero, so every probe coin of a settled sphere is fair. P(s) = ½ in every state.
2. Averaged over its outcome every coin is the kick ±δ. On the modes of the step this is an uncorrelated noise of variance g²/4 per mode and step. Against the memory it settles at the occupation n_c = g²Q/(8h) per mode, the same for every mode.
3. Probe-coin pairs see the symmetric part of the registers' two-time function and kick-then-probe pairs its commutator. With V the variance of b,

        E[o_X(0) o_Y(t)] = exp(−g²(A_X V_X + A_Y V_Y)/2) sinh(g² √(A_X A_Y) Re⟨b_Y(t) b_X(0)⟩),
        E[s_X(0) o_Y(t)] = exp(−g² A_Y V_Y/2) sin(g² √(A_X A_Y) Im⟨b_Y(t) b_X(0)⟩).

    The journals therefore record the ordered two-time function ⟨b_Y(t) b_X(0)⟩.

The binary kicks make the registers' characteristic function a Gaussian times a product of cosines. Evaluated with the Gaussian, each pair average errs by at most (1.01/3)(k_X + k_Y)² + a²/2, where k_X = g²A_X times the variance that the kicks add to b_X and a is the argument of the sine above. On Level 4 the bound is 7.7 × 10⁻¹² per pair average, or 2.9 × 10⁻⁶ in units of the smooth readings, whose smallest sampling error is 2.6 × 10⁻³. The [tests](test_hush.py) check the identities, the cosine factor of a binary kick and the bound on single modes in Fock space.

## Run

    python -m model.candidate_laws.hush.observers --level 3
    python -m pytest -q model/candidate_laws/hush/test_hush.py

Level 4 settles in about seven minutes on one core and its record analysis takes a few minutes more.
