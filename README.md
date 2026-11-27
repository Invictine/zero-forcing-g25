# A 25-Vertex Graph with Non-Unimodal Zero-Forcing Polynomial and Partial Minimality Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24590447.svg)](https://doi.org/10.5281/zenodo.24590447)

Standalone manuscript and verification artifact reducing the minimum known non-unimodal zero-forcing graph from 81 vertices (Newton & Brimkov, `arXiv:2611.11352`) and 73 vertices (Graham, `2611.00868v1`) down to **25 vertices**: $G_{25} = (K_4 \sqcup K_4 \sqcup K_6) \vee (4K_2 \sqcup K_3)$.

- **Zenodo Preprint DOI:** [10.5281/zenodo.24590447](https://doi.org/10.5281/zenodo.24590447)

## Files

- `paper.pdf`: Compiled preprint PDF ready for review.
- `paper.tex`: Complete AMS-LaTeX manuscript source ready for arXiv / Zenodo / journal submission.
- `verify.py`: Zero-dependency Python 3 verifier confirming all intra-module forts on $G_{25}$, direct color-change forcing across all 56,700 module-singleton white sets, exact 3-state tree DP cross-check through $n=10$, and fault-injection controls.
- `.zenodo.json`: Metadata template for minting a citable Zenodo DOI.
- `CITATION.cff` & `LICENSE`: Citation metadata and CC-BY-4.0 / MIT licensing.

## Reproduction

```bash
python verify.py
```
