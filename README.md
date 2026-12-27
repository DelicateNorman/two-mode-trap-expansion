# Frictionless expansion with two frequencies and one control

Does the best single off/on cycle give the asymptotic speed of exact joint trap expansion at frequency ratio 1:2? The equality is open to us. See the [20-page note](proof.pdf), [source](proof.md), [research log](log.md) and [selected development records](development.jsonl).

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), proposers, 50% each, including equal supervision and computing resources. Prepared with OpenAI Codex (gpt-6.3-astra xhigh) for search, analysis, implementation, validation and writing.

## Review route

1. Read §§1–6 for the model, rotations and exact endpoints, then §7 for the necessity of the weighted test. Sections 8–9 prove a strict slow-mode penalty without interval computations.
2. Check the equal-rate construction in §10, the conjugations in §11 and the Hessian in §12. Use the two programs together for §§10–14. Each is part of the argument: the first defers its central boxes to the second.
3. Section 15 treats isolated pulse insertions; §16 supplies converging upper approximations. See §§17–20 for certificates, checks, related work and limitations.

## Run from this directory

Tested with Python 3.12.3. Use an isolated environment with python-flint 0.9.0 and mpmath 1.3.0. No network access is needed once installed.

```sh
python -m pip install python-flint==0.9.0 mpmath==1.3.0
python -B benchmark.py
python -B products.py
python -B audit.py
```

- [benchmark.py](benchmark.py): bracket the root and check single-pair exteriors. Terminal counts 8 / 11 / 3917, depth 24.
- [products.py](products.py): 2048 closed curvature boxes, then 7 / 8 / 8942 exterior leaves, depth 26. This covers all finite products with every off duration at least 1 and every on duration at least 13/8. The norm bound is not asserted outside that class.
- [audit.py](audit.py): independent numerical reconstruction and rejection checks. This complements, but does not replace, the analytic arguments and rigorous enclosures.

Use [word.py](word.py) to test a proposed **strict joint** improvement. Arguments are positive rational durations (fractions or decimal strings), alternating off and full intensity. Example expected to fail with nonzero exit:

```sh
python -B word.py --bits 260 3.92539 1.98242
```

A successful check requires a strict lower bound above the enclosed benchmark for both modal exponents. Failure does not disprove a word. For long products increase precision; refining the benchmark itself beyond its fixed root bracket would require a further verified bracketing step. This is a sufficient certificate test, not an automated referee for proofs of equality.

To rebuild the note with Pandoc and TeX Live (including [layout.tex](layout.tex)):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Licenses

Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Literature and short attributed research excerpts remain subject to their respective rights. The records are selected public research excerpts, not a complete session or a substitute for the final files.
