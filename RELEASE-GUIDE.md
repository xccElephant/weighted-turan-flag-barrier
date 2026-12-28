# Release & Submission Guide: Weighted Hypergraph Turán Flag-Algebra Barrier

- **Prepared:** 2026-12-27 (UTC+8)
- **Author:** Chucheng Xiang (`xcc2020@mail.ustc.edu.cn`, ORCID: `0009-0000-3310-5528`, no institutional affiliation)
- **Suggested GitHub Repository Name:** `xccElephant/weighted-turan-flag-barrier`
- **Target Release Tag:** `v1.1.0`
- **Target Preprint Venues:** aiXiv (`math.CO`), Hexagon (`math.CO`), Zenodo archival DOI
- **Target Journal Venues:** *The Electronic Journal of Combinatorics*, *Discrete Mathematics*, *SIAM Journal on Discrete Mathematics*

---

## 1. Pre-Release Checklist

Before pushing or uploading externally, verify every item locally:

1. **Verify integrity manifest and run the zero-float exact rational verifier under both `-I` and `-O`:**
   ```bash
   sha256sum -c SHA256SUMS.txt
   python3 -I verify_barrier.py
   python3 -O verify_barrier.py
   ```
   Confirm `ALL 6 ZERO-FLOAT EXACT RATIONAL SUITES PASSED 100%` (exit code 0, runtime ~9 seconds, Python 3 stdlib only, zero `assert`-only checks).
2. **Verify LaTeX manuscript builds cleanly with zero warnings/errors:**
   ```bash
   cd paper && pdflatex -interaction=nonstopmode -halt-on-error main.tex && pdflatex -interaction=nonstopmode -halt-on-error main.tex && pdflatex -interaction=nonstopmode -halt-on-error main.tex
   ```
   Confirm `main.pdf` compiles cleanly (11 pages) with zero undefined references, zero warnings, and zero overfull boxes.
3. **Publication hygiene check:**
   - Author everywhere is `Chucheng Xiang <xcc2020@mail.ustc.edu.cn>`, ORCID `0009-0000-3310-5528`, with no institutional affiliation.
   - Single-author git commits only, with no extra attribution trailers.
   - No unrelated project identifiers, internal paths, or machine-specific paths anywhere in source files or PDF metadata.

---

## 2. GitHub Repository & Release `v1.1.0`

1. Commit updates to `README.md`, `LICENSE`, `CITATION.cff`, `RELEASE-GUIDE.md`, `SHA256SUMS.txt`, `verify_barrier.py`, `paper/main.tex`, and `paper/main.pdf`:
   ```bash
   git config user.name "Chucheng Xiang"
   git config user.email "xcc2020@mail.ustc.edu.cn"
   git add README.md LICENSE CITATION.cff RELEASE-GUIDE.md SHA256SUMS.txt verify_barrier.py paper/main.tex paper/main.pdf
   git commit -m "Release v1.1.0: disambiguate threshold/measure notation, clarify W^(0) degree branch, and harden verifier against -O"
   ```
2. Push `main` to `https://github.com/xccElephant/weighted-turan-flag-barrier` and create tag `v1.1.0`.
3. Create GitHub Release `v1.1.0` attaching `paper/main.pdf` and a clean source archive `paper-source.zip` containing `main.tex`.

---

## 3. Zenodo Archival DOI

1. Upload `paper/main.pdf` and the `v1.1.0` source archive as a new version on Zenodo (or link the GitHub repository via Zenodo's GitHub integration).
2. Fill metadata from `CITATION.cff`:
   - **Resource type:** `Publication / Preprint`
   - **Title:** `A Universal Finite-Order Flag-Algebra Barrier for Weighted Hypergraph Turan Densities`
   - **Creator:** Family name `Xiang`, Given names `Chucheng`, ORCID `0009-0000-3310-5528` (leave Affiliation blank)
   - **License:** `MIT License`
   - **Version:** `1.1.0`
3. After publishing, backfill the minted Zenodo DOI into `CITATION.cff` and `README.md`.

---

## 4. Preprint & Journal Submission

- **aiXiv / Hexagon:** Upload `paper/main.pdf` and a zip containing `paper/main.tex`, select `Combinatorics (math.CO)`, enter author `Chucheng Xiang` (`0009-0000-3310-5528`, no affiliation), and link the GitHub repository and Zenodo DOI.
- **Journal submission (*EJC* / *Discrete Mathematics* / *SIDMA*):**
  - *EJC* accepts standard LaTeX source (`paper/main.tex`) directly; adapt preamble to `e-jc` class upon acceptance.
  - Emphasize in the cover letter that the note proves bare finite-order flag-algebra SDPs cannot even establish James–Lidický–Mubayi's already-proved $(F_5, 3k+2)$ theorem (`arXiv:2610.39085`), establishes the sharp Order-5 vertex-degree stationarity dichotomy between $F_5$ and $K_4^{(3)}$, and includes a 9-second zero-float stdlib Python verifier.
