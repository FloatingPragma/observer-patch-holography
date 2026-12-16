# A local exposure test fixes the pressure

**Four successive active parity distributions agree. The next left-end odd rates
are 1/2 and 1/6.** One extra comparison on the right predicts the difference.
On this six-holder inventory the two local balance laws and a site condition
at a symmetric blank also force the stress up to a common factor. In particular
the local action trace follows without imposing its profile.

[Calculation](neutral_response.py) · [Fractions and rank](neutral_response.json)
· [Tests](test_neutral_response.py) · [Current and pressure](neutral_stress.md)

## 2a · Change a preceding exposure and predict an untouched visit

Use the [six neutral holders](neutral_balance.md) in the same order at
Level 202 r13952, entry 1235, release `20261203-electric-seams-v1`,
seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. Number continuing records from just before
B=(23,45) at 0, with A=(12,34,56) at −1 and 1. Include waits.
On fresh copies prepare at 0

    (|040044⟩ − |004404⟩ ± i |000444⟩)/√3.

For the earlier reading supply the inverse A image as the input at −1.
Three A applications prepare this image up to phase. Use the same fixed
exterior, three neutral uppers and three vacancies throughout. Resolve
odd versus even exchange on an active link at the terminal visit.
Every answer counts. No interrogation occurs earlier on that copy.

Call a the upcoming link at an interior site and b its preceding link.
On separate probe copies extend b by k isolated native turns at the cut,
then read odd on a. Call this probability fₖ. In a phase interpolation
f(δ) with an extra exp(−iδ Pᵦ), fₖ=f(kπ/2). The electric contribution
is common on this sector. The registered odd projector P gives exactly

    f′(0) = ⟨i[Pᵦ,Pₐ]⟩ = (f₁−f₃)/2,
    H = f₂ − 2f′(0),             q = pᵦ + f₀ + H.

Indeed f contains only the constant and first harmonic. Two extra turns
exchange the two letters, so f₂ reads odd on the outer pair of the
triple. Expanding Tₐ=I−(1+i)Pₐ gives
H=⟨2Tₐ†PᵦTₐ−Pᵦ⟩, precisely the [pressure](neutral_stress.md).
The probe is a supplied extension. No fractional repair or stored
interference reference is needed.

Use b=34 and a=45. The [test](test_neutral_response.py) independently
exponentiates the registered generators. At each of visits −1,0,1,2
the **whole joint** active parity histogram agrees between arms. These
are four terminal experiments, each on its own copies.

| Arm | f₀ | f₁ | f₂ | f₃ | H₄ | J₃₄ | Held p₁₂(3) |
|---|---:|---:|---:|---:|---:|---:|---:|
| +i | 1/3 | 1/4 | 1/2 | 7/12 | 5/6 | −2/3 | 1/2 |
| −i | 1/3 | 7/12 | 1/2 | 1/4 | 1/6 | 2/3 | 1/6 |

Both totals Q are 4. For arbitrary inputs the [local transport identity](../row_26/source_transport.md)
through B,A,B gives

    2p₁₂(3) = H₄(0) + p₂₃(0) + p₃₄(−1) + p₁₂(1) − p₃₄(1) − p₂₃(2).

Follow q₄(0) successively to 3, 2 and 1, adding the destination active
price and subtracting the departing one at each visit. The end reads
twice its adjacent probability. The phase-blind replacement H₄=f₂
predicts 1/3 on both arms. The single extension k=1 already distinguishes
these preparations. For general inputs the three extension rates give H₄
to 3ε at absolute error ε per probability. The prediction costs 4ε per
arm, or 10ε on the two-arm discrepancy including the two held rates.
This is below the 1/3 split for ε<1/30.

## 1 · Why is this the stress?

Consider any real mean scores from Hermitian effects on a site and its
nearest neighbours, using only the adjacent pair at an end. Allow different
energy q and pressure H operators at every site and at both repeating cuts.
Subtract each mean on Ω, the uniform coherent sum of the 20 words,
normalized. Both layers preserve this blank up to phase. Require

* one rightward J in both balances, zero exterior energy flow, on **every**
  preparation of this inventory,
* each qᵢ stationary to first order at Ω under arbitrary coherent changes,
  equivalently qᵢΩ=0 after subtraction.

The second condition holds if the blank minimizes each energy. It also
holds for every signed linear sum of exchange exposure derivatives along
the free schedule. Every swap fixes Ω and every odd projector kills it.
The blank is a calibration on this inventory.

The equations, in one link and one continuing record as units, are

    qᵢ(t+1)−qᵢ(t) = Jᵢ₋₁(t)−Jᵢ(t),
    Jᵢ(t+1)−Jᵢ(t) = Hᵢ(t+1)−Hᵢ₊₁(t+1).

For each layer U, pull later effects back by U†(·)U. Prefix sums of
q(t)−q(t+1) fix all currents. Require the final sum zero and the second
equation on all five links. No assumption on the support of J or its
vanishing on active links enters.

**Finite certificate.** A block of two or three sites resolves local
upper counts. Each count block permits an arbitrary Hermitian matrix,
since different counts have orthogonal outside completions. Their real
dimensions sum to 6 or 20. Remove one diagonal unit and centre the rest
on Ω, giving 5 or 19 independent contrasts. Thus there are
4(2×5+4×19)=344 real coefficients. The calculation stacks the twelve
operator residuals and twelve qᵢΩ constraints. It uses 20 times the
centred operators and the unnormalized blank. The two layer denominators
are 4 and 8, so 1024 clears every nested pullback. Integer arithmetic in
the dyadic products is exact at these sizes. After reduction modulo 1009
every Gram entry sums at most 5280 products below 1009², safely inside
the exact integer range. The integer Gram reduction has rank **343**.
This lower bounds the real rank. The independent check substitutes the
nonzero ordered solution in all equations, so exactly one direction
remains. The proof allows arbitrary site gains and label asymmetries.
It concerns exact balances, without a conditioning claim for noisy ones.

## The calibration and its control

Fix one unit by taking the end q to be twice its adjacent odd rate,
as in the measured exchange convention. The unique solution then has
qᵢ−Hᵢ equal to the sum of the two incident odd rates, padding missing
links by zero. For the two visits straddling the cut, change each incident
exchange exposure by half the site's fractional variation. Since the
generator is (π/2)P, the action derivative iU†∂U per record averaged
over those two visits is (π/8)(qᵢ−Hᵢ), referenced at the cut. This
identifies a relative local trace in angular units.

**Keeping only a total minimum fails.** Take φ₃ equal to the indicator
of 4 minus 1/2, all other φ zero. Add its second spatial difference to q,
its second centred time difference to H, and the negative forward time
difference of φᵢ₊₁−φᵢ to Jᵢ. These changes obey both balances by
commuting differences. Each transported single-site term reaches only
one neighbour. The energy change sums to zero and all blank means vanish,
but the new site energies have nonzero first derivatives there. The test
checks this counterexample on the whole inventory.

**2b.** The two balances fix a longitudinal stress in guide units under
the stated hypotheses. They do not supply a proper clock, physical strain,
transverse stresses, an absolute energy or an interaction strength at
different physical scales.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.neutral_response`.
