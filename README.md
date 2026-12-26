# PC-1534: Zero Saddles and Differentiability of Component Densities for the Random Plane Wave

**Author:** Bo Chen (University of Hong Kong)

Complete affirmative resolution of OpenPhysics Commons problem **PC-1534** (continuous differentiability of the excursion-set and level-set component densities $c_{\mathrm{ES}}(\ell)$ and $c_{\mathrm{LS}}(\ell)$ across $\ell = 0$ for the planar Gaussian random plane wave $K(x-y) = J_0(|x-y|)$).

## Main Result

1. Under the zero-saddle Palm law (conditioning on $f(x) = 0, \nabla f(x) = 0$ with $|\det H_x|$ weighting), the probability of an infinite four-arm saddle at $x$ is **zero**.
2. Consequently, both $c_{\mathrm{ES}}(\ell)$ and $c_{\mathrm{LS}}(\ell)$ are continuously differentiable through $\ell = 0$, with exact derivatives
   $$c_{\mathrm{ES}}'(0) = \frac{1}{8\pi\sqrt{2\pi}}, \qquad c_{\mathrm{LS}}'(0) = 0.$$

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Compiled manuscript and LaTeX source.
- `PROOF.md` — Full proof in Markdown (Sections 1--6).
- `check_1534.py` — Pure standard-library Python exact rational verification of the graph color identity and switch jumps (16,128 exact configurations), the nonsingular 6-by-6 limiting two-point circle Gram matrix, and the frame/resolvent/trace bounds (128 exact rational cases).
- `check_output.txt` — Recorded output of `python3 check_1534.py`.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI-assisted derivation and independent-review trajectory (73 events).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and file checksums.
