# Exceptional primes and factorizations of leading power sums over F_q[t]

Status: preprint; arXiv identifier to be added.

New to the topic? Start with the [plain-language guide](docs/explainer.md).

This repository holds the paper by Saar Shai, its LaTeX source, and the script and data that check its finite computations.

## Summary

The paper studies the prime factors of leading power sums over the polynomial ring F_q[t], following hypotheses of Böckle and Thakur. It proves Hypothesis 6.3 for every prime power q > 2 and every m >= q, giving an exceptional prime of degree m. It also proves the bracket factorization conjectured for q = 3 and extends it to all odd primes q. A sharper result shows that one prime of degree m survives every deletion of at most floor(m/q) - 1 digits. In contrast, one fixed deletion of floor(m/q) digits defeats every prime of degree m. For q = 3, it settles Hypothesis 6.1(1) quantitatively, for exceptional exponents with end digits 1 and top digit position N. The simple prime factors of degree above N then have total degree above 3^N/4. For optimum exponents, it proves Hypothesis 6.1(3) and a strengthened version of Hypothesis 6.1(0). It also proves the converse half of an exact base-q digit criterion for Sbar(k)/R(k) to be constant. Over prime fields, it proves a local folding rule for valuations at every prime. It gives explicit counterexamples to Hypotheses 6.1(2) and 6.1(4), and to the final clause of Hypothesis 6.4 as printed. It corrects Hypothesis 6.1(4), replaces Hypothesis 6.1(2), and proves the total-count clause of Hypothesis 6.4. The support clause of Hypothesis 6.4 and Hypothesis 6.1(1) for primes q > 3 remain open.

## Contents

- `paper/` holds the LaTeX source `paper.tex`, the bibliography `references.bib`, the generated `paper.bbl` and the compiled `paper.pdf`.
- `verify/audit_verify.py` is the verification script.
- `docs/` holds a plain-language guide, `explainer.md`, with its figure and the script `make_figure.py` that regenerates and checks the figure.
- `data/` holds the 326 witness polynomials over F_3, F_4 and F_5, in `words3.txt`, `words4.txt` and `words5.txt`.

## How to reproduce

The script needs only standard Python 3, with no external packages. Run it from the top folder of this repository:

```bash
python3 verify/audit_verify.py
```

Run it with assertions enabled. Do not use `python3 -O`, because the script stops when assertions are off. A successful run ends with this line:

```
ALL INDEPENDENT E18 VERIFICATIONS PASSED!
```

We tested the script with Python 3.15.3, using the standard library only. On a recent laptop, the run takes about 50 seconds.

The script reads Tables 1 and 2 from `paper/paper.tex` and checks them against the data files. It then checks the 11 witnesses of Theorem 1.1(a) and the exact grouped-bound test of Proposition 4.4. It also checks all 326 data rows, the counterexamples C1 to C4, Remark 4.1, the witness polynomial of Example 4.6 and the sample families of Remark 4.5. It does not cover the subset counts in Example 4.6 or the remarks after Theorem 1.3.

To rebuild the PDF with `tectonic` without overwriting the shipped copy, run this from the repository root:

```bash
mkdir -p build && tectonic --outdir build paper/paper.tex && diff <(pdftotext -layout build/paper.pdf -) <(pdftotext -layout paper/paper.pdf -)
```

## Use of AI tools

The paper states the following:

> This work was developed with AI models (OpenAI GPT-6.3 Astra and Codex, Anthropic Fable and Claude, and Google Gemini 4 Neon). They helped find proofs, draft the text, write the verification scripts, and review the manuscript. The author takes full responsibility for the content.

## How to cite

Please cite the paper as follows, until the arXiv identifier is added:

> Saar Shai, *Exceptional primes and factorizations of leading power sums over F_q[t]*, preprint, 2026.

```bibtex
@misc{Shai2026ExceptionalPrimes,
  author = {Saar Shai},
  title  = {Exceptional primes and factorizations of leading power sums over $\mathbb{F}_q[t]$},
  year   = {2026},
  note   = {Preprint; arXiv identifier to be added}
}
```

The file `CITATION.cff` gives the same information in a machine-readable form.

## Licence

The code in `verify/` is under the MIT License (see `LICENSE`). The paper and the data in `data/` are under CC BY 4.0 (see `LICENSE-CC-BY-4.0.md`).
