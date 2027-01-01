# xTerior documentation

Open [xTeriorDoc.nb](xTeriorDoc.nb) in Mathematica for the table of contents.
Keep the directory structure intact so that the local notebook links work.
Installation instructions are in [xTerior.readme](../xTerior.readme).

## Working through the tutorial

[Exterior Calculus with xTerior](English/Tutorials/ExteriorCalculus.nb) follows the
eight sections of the original manual by Alfonso García-Parrado Gómez-Lobo and
Leo C. Stein. It covers differential forms, Cartan structure equations, Hodge
duality, covariant and Lie derivatives, variational calculus, and coordinate
calculations.

Use a dedicated fresh kernel and evaluate the inputs in order. Later sections
reuse definitions and refer to previous outputs with `%` and `%%`. Some examples
intentionally trigger diagnostic messages. The tutorial changes session settings,
including the derivation order and dimensional simplification.

## Looking up a symbol

The [guide](English/Guides/xTerior.nb) groups the 39 documented symbols by topic.
Each [reference notebook](English/ReferencePages/Symbols/) contains usage,
notes and examples. Start a fresh kernel for each page, run the load cell, then
run the example setup once. For a first example, try
[DefDiffForm](English/ReferencePages/Symbols/DefDiffForm.nb).

In version 0.9.1, [ZeroDegQ](English/ReferencePages/Symbols/ZeroDegQ.nb) and
[DiffFormQ](English/ReferencePages/Symbols/DiffFormQ.nb) have usage messages
but no implementation. Their pages explain the available alternatives.
