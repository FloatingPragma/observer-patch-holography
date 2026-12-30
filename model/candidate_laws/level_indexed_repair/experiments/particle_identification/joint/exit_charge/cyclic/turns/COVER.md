# Can receipt clocks distinguish two lifts of the same turn?

**Their totals cannot. Their ordered receipts can identify the program.** After a release from 1940, two pairs of observers independently distinguish all 35 orders of the same seven blocks. Every one of the 22 participating stations ends with the same counts, down to the direction of each payment. The last survey and two later purchases agree exactly. If we use the binary cover to interpret the intermediate records, those records give eight different lifted answers above one ordinary answer. That interpretation is supplied.

This experiment uses level-indexed repair v0.1. The final law remains open. [Predictions](ORDER_PLAN.md) · [Native continuations](order.py) · [Receipt archive](order.json.gz) · [Independent replay and finite calculation](cover.py)

## 2a · What the two pairs buy

Use the [W entrance](FLIGHT.md). Take reading 0 to 1 with A, admit the guided unit through W to reach 2 and pay for A once more to reach 4. The last A takes sixteen questions. Use the same paid surveys throughout. The following two sequences each return to 4.

| Block | Commands | Successive readings | Questions at W | Questions at Y |
| --- | --- | --- | ---: | ---: |
| U | AB | 4 → 3 → 4 | 12 | 12 |
| V | BA | 4 → 2 → 4 | 16 | 16 |

Permute three U and four V in all 35 orders on separate runs. Each programme costs 100 questions at W and 100 at Y plus fourteen surveys. Including the marks, the 14 commands and their surveys give 2,028 payments. Compare the books between the opening survey at 4 and the end of the last survey. The stations have identical **totals per local opcode** across all 35 orders. In particular any weighted sum of these counts and any fixed periodic reduction of that sum agree. A clock that keeps the order can do more.

Catchers 32674310 and 32676871 use just their own receipt streams. Catchers 32670726 and 33360903 make the same comparison separately. Each pair reads the intermediate answers between paid marks and reconstructs the seven choices without the programme labels or grant counts. The last survey alone always gives 4. Two more questions at 3 and 5 pay catchers 5 and 4 respectively.

The same findings hold on widths 5 and 6 for both circulation senses. Repeat UVVUUVV and VUUVUVV with a local replacement for the intercepted optical input. The subsequent records agree exactly with their corresponding direct trials. The observations concern the sequence retained by the instrument. A transported spin response would require a comparison on the same excitation independent of the command record.

## 2b · Which extra memory would suffice?

Take the [sixty permutations](FRAME.md) as the base action. The following is an exact bound on **classical reversible refinements**. Require a finite set of distinguishable answers projecting onto the five readings, with the binary icosahedral group acting by permutations compatibly with the base action. Require the central minus sign to change at least one answer. Then at least **eight answers over each reading** are necessary. Forty in all suffice. This counts possible values of a memory under the stated requirements. It gives no lower bound on the dimension of a quantum spinor.

Here is the calculation. Use products in execution order. Over the field of five elements choose

$$a=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
b=\begin{pmatrix}1&0\\2&1\end{pmatrix}.$$

The [checker](cover.py) multiplies the matrices in parallel with A and B. It visits all 120 determinant-one matrices, with each pair $g,-g$ giving a single permutation. This identifies the particular projection being tested. Write $u=ab$ and $v=ba$. The two half turns $h=uv$ and $k=vu$ project to commuting permutations fixing 4. Their lifts obey

$$h^2=k^2=-I,\qquad hk=-kh.$$

The eight elements $\pm I,\pm h,\pm k,\pm hk$ form the quaternion group. Move an answer changed by $-I$ to the fibre over 4. This is possible by transitivity, and $-I$ commutes with the move. No nonidentity element of the eight can fix that answer. Each is $-I$ or squares to it. Its orbit has size eight, all over 4. Transitivity carries the bound to each fibre. In particular simply adding shifts of an abelian clock at 4 cannot work. Those two shifts would commute.

For attainment let $C=\{I,u,u^2\}$, which fixes 4 in projection. Store the class $Cg$ and multiply on the right by $a$ or $b$ for the next command. The displayed reading is the image of 4 under $g$. This is independent of the chosen representative. There are forty classes and $Cg\ne C(-g)$ since $-I$ is absent from $C$. The checker verifies the two updates, all 120 distinct actions and the eight answers per reading.

## A check at equal cost

The 35 observed words give precisely the eight quaternion elements multiplied on the right by $v$. All eight classes project to the same reading 4. The words **UVVUUVV** and **VUUVUVV** begin with $hk$ and $kh$ and have the same suffix. They give opposite matrices for any choice of signs on the two generators. All words use equal numbers of each command, so the relative result is insensitive to those sign choices.

The ordered books support the calculation. They also support a reader that stores the ordinary permutations only. No experiment here measures a coherent relative minus sign. A phase-sensitive comparison with the programme and its timing records excluded from the detector would distinguish those alternatives.

Run `python3 -IBS cover.py` here for the finite check and `python3 -IB order.py` with NumPy and a C11 compiler for the native continuations.
