# PC-90259: Excluding every rank-one site in dimension six

Partial solution for review · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90259) · [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2558) · [proof PDF](submission/proof.pdf) · [research record](log.md) · [check outputs](check_output.txt)

For a KCBS pentagon on a complex six-space, any rank-one site suffices for the crossing-score inequality. In the remaining all-rank-two problem a violation must have one or two isolated edges with both squared principal cosines at most 1/2. The other edges must straddle 1/2. The existence of such a violation is unresolved here.

1. [Statement, inputs and conventions](intro.md). The argument continues the mixed case in the [earlier supplement](https://github.com/DelicateNorman/kcbs-six/tree/7ac32c171156939d5bd44d5569258475595ea216), including its two exclusions. That supplement also gives a scalar sextic test for the remaining five-plane question.
2. [Both outer spectra split](split.md): an average of parallel sums and three polynomial sign tests.
3. [One outer spectrum high](high.md): subtraction of a square reduces a quartic to a quadratic and two sign checks. These two sections settle the remaining mixed case.
4. [Consequences for five planes](planes.md) and [a separate spread comparison](spread.md) valid in any finite dimension.

Run in this directory with assertions enabled, Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.5.5:

~~~sh
python3 -B split.py
python3 -B direct.py
python3 -B high.py
python3 -B square.py
OPENBLAS_NUM_THREADS=1 python3 -B planes.py
python3 -B spread.py
~~~

The two coefficient expansions are exact. The largest, high.py, takes several minutes on one CPU here; it prints one line per completed group. direct.py and square.py test rational matrix identities using different formulas. Only planes.py uses floating point, as a control. None of the sample tests replace the polynomial sign proofs. To rebuild the PDF use **python3 -B render.py** with Pandoc and pdfLaTeX (newtx, sourcesanspro, titlesec, fancyhdr).

The dimension question is from [yinghuochong, §4 item 3](https://github.com/kadeee0711/research-notes/blob/be8054fc7e0cb858f7eae83d0d854ee9229ac65c/quantum-information/2026-11-wu-kcbs-pentagon-counterexample/main.pdf) on [Wu, Conjecture 2](https://arxiv.org/pdf/2611.24604v2). We use the comparison of [Max Ma, Lemma 2](https://github.com/giugame/kcbs-pentagon-commutator-bound/blob/d1f1ec09959988cb5891472cf7ea39c4bbcc7708/paper/main.pdf) and our earlier work linked in the introduction.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each): supervision and computing resources. Tools: OpenAI Codex (gpt-6.3-astra xhigh) for research, derivations, checks, code and writing, plus the software above and SciPy 1.18.1 for exploration. Original text and data CC BY 4.0; original code Apache-2.0.
