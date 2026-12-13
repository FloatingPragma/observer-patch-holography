# Can an electric reading identify a vacancy in a neutral gap?

**No.** On the [signed ten](escape.md#one-launch-and-one-release), two preparations give exactly the same electric readings, even after any number of the registered free visits. On the two colour triples use the same normalized product of alternating determinants. Here C is a colour, L a lower, U an upper and `_` a vacancy.

    UCLCC__CLCCU
    _CLCCUUCLCC_

The first has two vacancies between the charged groups. The second has both vacancies at the ends. The squared cut sum is 12 in each and the exchange on sites 5,6 gives the even answer with certainty. Both attain the fourth matching price 1/9. Only the first is in the [60 directions with an interior vacancy](floor_space.md). Including the electric twins adds **four directions**, for a total of **64**.

## Which records agree?

Use the twelve holders from 1557806156 to 1557806862 with fixed exterior, faces parked and all eleven contacts active. Compare fresh releases at matched continuing counts including waits. In this inventory there are two uppers and two vacancies. Interchange U and vacancy everywhere on the twelve holders by a permutation T, leaving all colour names and lowers unchanged. The new preparation has the same inventory. T is a comparison of inputs and need never be operated by the receiver.

Every cut reading commutes with T because the two labels both have zero charge. A whole exchange Sᵢ commutes with T because it permutes the labels and writes only the charge difference. Thus T commutes with every matching generator

    H = Σ F²/108 + (π/4) Σactive (I − Sᵢ).

Any sequence of electric readings, internal whole exchanges, their coherent controls and free visits gives the same distribution of records for the two inputs if all intervening operations preserve this symmetry. Indeed each product of the corresponding measurement operators commutes with T, so the squared norm for each record is unchanged. This also covers controls chosen from earlier answers. For a sharp electric reading alone at one stop, even arbitrary rearrangements of U and vacancy among the zero-charge seats are invisible. An exchange test can distinguish some such rearrangements. The global interchange is the symmetry proved here.

Knowing the preparation can exclude one twin. For example the signed launches start with vacancies at both ends. An inference using that prior answers a different question from identifying an unknown preparation by these records. An additional calibrated stock reference can also break the symmetry. Comparing a sharp neutral seat to a known external vacancy by the odd whole-exchange test gives probability zero for a vacancy and one half for U. This uses another holder outside the interchange and can disturb the input.

## Counting the extra directions

Keep the [fourth-minimum and determinant conditions](floor_space.md#counting-the-alternatives). Demand at least one neutral seat between the charged blocks without specifying its occupancy. The two blocks A and B are each CLCC or CCLC. Each neutral seat lies before, between or after the blocks. As in the vacancy count, at most one seat can be outside at either end. The argument uses only a nonempty neutral gap. Two outside at one end force a swap off the electric floor, and three force either an off-floor swap or a colour exchange odd within a determinant.

Thus the middle has 2, 3 or 4 seats with respectively 1, 2 or 1 choices of the exterior counts. Sites 5,6 are neutral. For each choice of A, B and exterior counts the six orders of two U and two vacancies yield two fixed words and two even swap pairs. This gives respectively 16, 32 and 16 orthogonal directions. The only ones without an interior vacancy are

    _ A U U B _

for the four choices of A and B. Each has a twin `U A _ _ B U` in the central sixteen. The original 60 and their images therefore share 56 directions and together span all 64. This count excludes touching charged blocks, other colour sectors, different prices and other inventories.

## Consequence for a terminal receiver

If a pass effect commutes with T, each added input has the same pass rate as its central mate at every matched age. For uniform basis challenges with the same age weights, the mean rates obey 64 h₆₄ ≤ 120 h₆₀ by summing nonnegative probabilities. A bound ε for **every normalized superposition** of the 60 gives a bound 2ε over the 64 at the same age. Split a unit vector into orthogonal components a in the original span and b in the four extra directions. The successful amplitude has norm at most √ε (‖a‖ + ‖b‖), since T takes b into the original span. An exact null therefore extends to the full span under the symmetry.

The [terminal tag](veto.md#the-comparison-on-the-holders) orders **occupied** positions before testing the triples. Only 1,090 of its 4,860 admitted address words also have admitted twins. For example `__CCUCCUCCLL` passes the address selection and `UUCC_CC_CCLL` fails. The symmetry alone gives no transfer guarantee for the resulting decoder. [Challenge it directly](extended_veto.py) with the extra four.

An ideal occupancy comparison could coherently compute just the bit “any vacancy between the fourth and fifth charged reports?” and erase the address workspace. On the 64 directions this bit is constant within every even swap orbit. It distinguishes the two sectors without resolving the orbit member. It requires a supplied vacancy-sensitive instrument. Monitoring during release can alter the history, so any monitored inference needs its [own control](veto.md#how-to-bound-the-answer-after-monitoring). These alternatives establish a limit on a reader. They give neither the frequency of a split on the signed launch nor a conserved breakup threshold or persistent binding.

## Replay

This is a simulated comparison on the deposited Level 202 path, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [test](test_electric_twin.py) checks all 83,160 layouts at every contact, the colour transposition rank, the native write with individual colour labels, the gap count and the terminal mask.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_electric_twin" "$p.test_floor_space"
~~~
