# Research and validation notes · 27 December 2026

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers. See the guide for licenses, contributions and test commands.

## Status check

We searched for joint large-expansion times with a single bounded squared frequency, looking also for formulations via squeezing and common switching. Sources and scope distinctions are in §§19–20 of the note. Searches included arXiv titles and abstracts, Crossref metadata and available Semantic Scholar and OpenCitations citation records. We inspected the equations or scope in the cited preprints. Some publisher and citation endpoints returned errors or rate limits; the citation graph is incomplete. No claim of exhaustive coverage.

- [Stefanatos](https://arxiv.org/abs/1706.07483v1), (27), Theorem 2: one mode and a lower bound on the squared frequency that depends on the target. The two-mode rate reduction works for that floor too.
- [Palmero et al.](https://arxiv.org/abs/1502.00998v2), (11)–(14): several widths tied to a single frequency, also displacement conditions. [Marocco et al.](https://arxiv.org/abs/2601.22283v1), (1): simultaneous odd quarter turns. [Sagi et al.](https://arxiv.org/abs/2608.04812v1), §VI.C: an open minimum recovery time for a mandatory release followed by return. This is not their question.
- Common-intensity search also covered the Physics Commons catalog and proposals. PC-90982 concerns motion of centers with robustness constraints, PC-011150 concerns loss of purity in an inverted potential, and PC-000676 concerns minimum work in overdamped dynamics.

## Cross-checks and scope

1. Preliminary differential evolution over up to five pairs (NumPy 2.5.5 and SciPy 1.18.1) did not find a joint improvement. This is heuristic. A weighted objective motivated using a supporting line and two different adapted bases.
2. Ball arithmetic confirmed the bracket, single-cell exterior, local Hessians and duration-restricted product bound. Coarse intervals were insufficient for the curvature check. Expanding the linear extraction in the trigonometric basis and subdividing resolved it. The origin in the single-cell test requires a non-strict zero-exponent treatment.
3. The independent mpmath computation solves for two durations and a weight directly. It reproduces 0.24117773292012318328192474706839 numerically, with individual second derivatives agreeing with their ball enclosures. The slow-only optimum gives a nonidentity fast matrix whose difference from identity squares to zero. The proof is the half-trace identity in §9; the numerical residual was about 1.2e-72.
4. A differentiation test caught a misplaced shear in the numerical insertion check. The corrected chronological product places the shear between the two rotations; both analytic signs then agreed at all 38 interior samples. Two independent covariance reconstructions gave errors below 1e-60. The position of the rotations, the factor j and use of absolute half-traces all matter.
5. Tests reject both one-sided near misses, indeterminate and equality comparisons, and five invalid inputs. The separately lowered threshold passes. The strict-gap argument, exact control synthesis and spectral-rate equivalences still need human review.

Tools: OpenAI Codex (gpt-6.3-astra xhigh), Python, NumPy, SciPy, mpmath, python-flint, Ruff, Pandoc, TeX Live, Poppler, Git, GitHub CLI, curl and the search services noted above. The 73 selected development records include draft sections, diagnostic failures, research calls, short output excerpts and progress updates. Preliminary code and snapshots can differ from the formatted final scripts.
