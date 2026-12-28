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
no record is ever revised. The [paper on the executable model](../paper/executable_observer_construction.pdf)
states the law, proves what it does and names every run it cites. The program of the law is public in
[its folder of the repository](https://github.com/FloatingPragma/observer-patch-holography/tree/main/model/candidate_laws/level_indexed_repair),
the records of every cited run can be downloaded from the [experiments page](https://floatingpragma.ai/experiments/),
and the [Collider](https://ldc.floatingpragma.ai/) replays them in the browser.

Very few assumptions go in. The theorems rest on three premises, A1 to A3: a screen of cells with twelve ports,
agreement on the meaning of shared data, and an entropy optimum under constraints, which for gravity says that a
settled region of fixed volume spends its whole budget of entropy and area. Two numbers are fixed. The screen is
the horizon a late observer reads. The ruler and the clock that observers make from their records are those of
independent instruments, a premise that awaits a formal proof. And the computer model sets a few instrument
responses by hand (the odds of a click, the response of the twelve ports, the weights of the clock hand and the
length of a tick in seconds, and for late observers in the sketch, the second form of the law, the light, the hot
sky and the detectors). They are scaffolding of the experiments, the research removes them one at a time, and a
reading at size 202 that such a piece carries agrees with ours by construction.

Every other claim rests on a theorem, proved in a paper or checked in Lean, or on a run of the law that anyone can
repeat, on the complete spheres up to size 5 or on bounded regions of the sphere of size 202. Chapter 10 explains
the law, [chapter 36](37-chapter-36.md#a-late-inhabitants-notes) explains why so few assumptions suffice, and the
other chapters report what observers record and what the theorems make of it. Statements about experience and
ethics rest on further steps named in the last chapters.

The two numbers are the size 202 of the sphere and the area of one home, about 1.631 Planck areas, and no
comparison with observation adjusts either. [Chapter 29](30-chapter-29.md#counting-the-sphere-from-inside)
explains where they come from: the area from a self-consistency calculation for the strength of electricity,
written when that strength was known, and the size from one coarse comparison with the sky that located it among
the whole numbers. Given both, the cosmological constant follows with nothing fitted and lies 1.7 percent below
the value of Planck's fit, and on the spheres of sizes 201 and 203 it would be four times larger and four times
smaller. The cosmology starts with what a late observer measures today and keeps the repair history, that
observer's history and a reconstructed cosmological history apart. De Sitter space enters as the vacuum case and
as one comparison among others.

[Appendix D](46-appendix-d.md) explains how to settle a sphere with the public program, read an observer's book
and repeat the checks.
