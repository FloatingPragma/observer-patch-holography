# Reverse Engineering Reality

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

*An Observer-First Theory of Everything.*

Forty chapters, a prologue, an epilogue and four appendices, in 47 files.

## Reading order

The two-digit filename prefix is the reading order and the only ordering rule. Sorting
`*.md` by name gives front matter, prologue, chapters 1 to 40, epilogue, appendices A to
D. `tools/build_book_pdf.py` does exactly that and rejects a file with no prefix or a
duplicated one.

The ten parts are a property of the chapter ranges rather than of the directory:

| Part | Chapters | Title | Concepts the reader learns |
|---|---|---|---|
| One | 1 to 6 | The Only Place to Stand | The history of physics, rules and consistency, records, observers, agreement, invariants and loops |
| Two | 7 to 12 | The Protocol | Event order, agreement without a central authority, a fair update, an executable example, shared records and changes of convention |
| Three | 13 to 16 | The Machine | The observer's parts and wiring, the twelve-port geometry, how a surface can carry information about depth, and the direction of time |
| Four | 17 to 22 | What an Observer Finds | Light signals, energy, quantum measurements and probabilities, entanglement and clocks |
| Five | 23 to 25 | Why Gravity Is Different | Heat, information budgets and the conditions that connect them to measured gravity |
| Six | 26 to 28 | The Parts List | The forces' possible transformations, the particle list, waves and localized readings |
| Seven | 29 to 30 | The Numbers and the One Line | Physical scales, astronomy, inputs and predictions, and the formula for the effective physics |
| Eight | 31 to 34 | Coming Back Down | Motion, classical approximations, outstanding physical questions and the resulting picture of matter and space |
| Nine | 35 to 36 | The Loop Closes | Selection of a rule and the hypothesis of a world that computes its own history |
| Ten | 37 to 40 | Being One of These | Persistence, life, choices, experience and ethics |

The introduction has a separate job. It establishes the everyday meaning of
computation, introduces the simulation hypothesis and asks how an inhabitant
could learn about the rules of its own world. The prologue gives the physical
mysteries that motivate the investigation. Detailed architecture enters as the
reader needs it, beginning with the model in chapter ten and its parts in
chapter thirteen. Chapters can use different narrative forms. Follow the
[teaching guidance](../docs/policies/STYLE_GUIDE.md#teaching-oph-to-a-general-reader)
when revising any part of the manuscript, including the epilogue and appendices.

## Building

    python3 tools/build_book_pdf.py

Produces `book/reverse-engineering-reality-book.pdf` on a 6x9 trade trim through pandoc
and tectonic. The canonical build also writes `chapter_manifest.json`, the chapter
titles, numbers, paths, part assignments and order used for reader navigation. To
refresh or check the navigation independently, run
`python3 tools/build_book_pdf.py --write-navigation` or
`python3 tools/build_book_pdf.py --check-navigation`. CI checks that this file matches
the manuscript. The published web reader can use the JSON directly.

## Conventions

Paragraphs are single lines in the source, separated by blank lines, and wrapping is left
to the renderer. Straight quotes, American spelling. Bold marks a key term at first use
and is not used for emphasis. There are no em-dashes anywhere, by rule.


## Where the claims come from

The book tells the story of one law, the repair law of the model, which the papers call level-indexed repair. It
is one local rule that runs unchanged on the sphere of every size. A home that holds more than one unit pays one
through the gateway its hand shows and hands over the records it holds, the receiver keeps each record once, and
no record is ever revised. The one-page statement of the model in the papers gives the law and its records, and the
[paper on the executable model](../paper/executable_observer_construction.pdf) gives its proofs, its runs and its
supplied pieces.

Every claim in the book has one of four standings, and the text says which. A proved claim rests on a theorem in a
paper or a machine-checked declaration, such as the theorem that the final stocks, hands and gateway counts are the
same for every order of work with the same grants. A recorded claim rests on a run that anyone can repeat, and the law is settled on the
complete spheres up to size 5 and on bounded regions of the sphere of size 202. A supplied piece is put in by the
builders of the model, and the law has four: the opening, the priority among payments that arrive together, the
weights of the clock and the response of the twelve ports. An open premise is one that no proof or run establishes
on the law, such as the odds of a click with no supplied piece or the entropy ceiling at fixed volume. The
[basis](../docs/BASIS.md#open-premises) lists the premises that wait on a measurement.

The repair law is the reference candidate in the search for the final law, and it has not been shown to be that
law, which has to produce exactly the measured particle spectrum and discharge all premises. A second form of the
law, the sketch, supplies the instrument responses that late observers need, so wherever a supplied response
carries a reading on the sphere of size 202, its agreement with ours holds by construction. A supplied piece is
removed when records of the rule predict the reading it supplied, under a control that could have failed. Chapter
10 explains the law, and the later chapters report what observers record about order, fields, clocks and range,
and which readings of gravity, charge and particles are open. Statements about experience and ethics rest on
further steps named in the last chapters.

Two numbers are fixed inputs, the size 202 of the sphere and the area of one home, and no comparison with
observation adjusts either. [Chapter 29](30-chapter-29.md#counting-the-sphere-from-inside) explains where they
come from: the area from a self-consistency calculation for the strength of electricity, written when that
strength was known, and the size from one coarse comparison with the sky that located it among the whole numbers.
Given both, the cosmological constant follows with nothing fitted and lies 1.7 percent below the value of Planck's
fit, and on the spheres of sizes 201 and 203 it would be four times larger and four times smaller. The cosmology
starts with what a late observer measures today and keeps the repair history, that observer's history and a
reconstructed cosmological history apart. De Sitter space enters as the vacuum case and as one comparison among
others.

[Appendix D](46-appendix-d.md) explains how to repeat the checks.
