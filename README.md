# PC-90259: The KCBS crossing-score bound holds in dimension six

Proposed solution for review · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90259) · [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2558) · [proof PDF](submission/proof.pdf) · [research record](log.md) · [check outputs](check_output.txt)

We give a proof that no KCBS pentagon on a complex six-space violates the crossing-score inequality, with no rank restriction. Together with the [seven-dimensional example](https://github.com/DelicateNorman/kcbs-threshold/blob/7eb7d67b3c038f0955201e1b7be2621c9e3ee30d/boundary.md), this makes seven the minimum dimension. The proof awaits review. The [initial version](https://github.com/DelicateNorman/pc-90259/tree/2e5caf5ead462bc682f9c9754a74b6a59d557cab) was partial.

1. [Statement, inputs and conventions](intro.md). The argument continues the mixed case in the [earlier supplement](https://github.com/DelicateNorman/kcbs-six/tree/7ac32c171156939d5bd44d5569258475595ea216), including its two exclusions. That supplement also gives a scalar sextic test for the remaining five-plane question.
2. [Both outer spectra split](split.md): an average of parallel sums and three polynomial sign tests.
3. [One outer spectrum high](high.md): subtraction of a square reduces a quartic to a quadratic and two sign checks. These two sections settle the remaining mixed case.
4. [Five planes](planes.md): compress a site to a ray or use parallel sums unless there is a low edge of squared score at most M with split neighbors.
5. [Low middle edge](low.md): decompose the sextic using a two-by-two product. A [29-part sign certificate](low_signs.md) controls the remainder and finishes the proof.
6. Optional: [a separate spread comparison](spread.md) valid in any finite dimension.

Run in this directory with assertions enabled, Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.5.5:

~~~sh
python3 -B split.py
python3 -B direct.py
python3 -B high.py
python3 -B square.py
OPENBLAS_NUM_THREADS=1 python3 -B planes.py
python3 -B low.py
python3 -B low_id.py
python3 -B frames.py
python3 -B substitute.py
python3 -B spread.py
~~~

The three coefficient expansions are exact. The largest, high.py, takes several minutes on one CPU here; it prints one line per completed group. direct.py and square.py test rational matrix identities using different formulas. low_id.py verifies the sextic identities, frames.py checks the scaled polynomial on rational six-dimensional systems, and substitute.py checks all substitution patterns at finite-field points against the unexpanded formula. Only planes.py uses floating point, as a control. None of the sample tests replace the polynomial sign proofs. To rebuild the PDF use **python3 -B render.py** with Pandoc and pdfLaTeX (newtx, sourcesanspro, titlesec, fancyhdr).

The dimension question is from [yinghuochong, §4 item 3](https://github.com/kadeee0711/research-notes/blob/be8054fc7e0cb858f7eae83d0d854ee9229ac65c/quantum-information/2026-11-wu-kcbs-pentagon-counterexample/main.pdf) on [Wu, Conjecture 2](https://arxiv.org/pdf/2611.24604v2). We use the comparison of [Max Ma, Lemma 2](https://github.com/giugame/kcbs-pentagon-commutator-bound/blob/d1f1ec09959988cb5891472cf7ea39c4bbcc7708/paper/main.pdf) and our earlier work linked in the introduction.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each): supervision and computing resources. Tools: OpenAI Codex (gpt-6.3-astra xhigh) for research, derivations, checks, code and writing, plus the software above and SciPy 1.18.1 for exploration. Original text and data CC BY 4.0; original code Apache-2.0.
