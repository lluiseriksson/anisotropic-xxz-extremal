# Exact Three-Branch Two-Qubit Anisotropic XXZ Extremal States, Sharp Star/Clique Monogamy, and Continuous-in-$\Delta$ Approximation Ratios

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0%20pure--Init-success)](AnisotropicXXZ.lean)
[![Zero-Float Python](https://img.shields.io/badge/Python-Zero--Float%20Exact--Q-brightgreen)](verify_m15_zero_float.py)

Standalone dual-layer formal and exact-rational verification repository accompanying the paper:

> **Lluís Eriksson (2026)**, *Exact Three-Branch Two-Qubit Anisotropic XXZ Extremal States, Sharp All-$m$ Star/Clique Monogamy, and Continuous-in-$\Delta$ Two-Axis Entangled-Matching Approximation Ratios*.

## What Is Verified Here

We consider the continuous anisotropic spin-$1/2$ XXZ local Hamiltonian on any graph $G = (V, E, w)$ with nonnegative edge weights $w_{ij} \ge 0$,

$$H^{(\Delta)}(G) = \sum_{(i,j)\in E} w_{ij}\, h_{ij}^{(\Delta)}, \qquad h_{ij}^{(\Delta)} = \frac{1}{2}\bigl(I - X_i X_j - Y_i Y_j - \Delta\, Z_i Z_j\bigr), \qquad \Delta \in [-1, 1],$$

together with its shifted positive semidefinite form $\tilde{h}_{ij}^{(\Delta)} = h_{ij}^{(\Delta)} + \frac{1-\Delta}{2} I \succeq 0$, interpolating continuously between **Quantum XY** ($\Delta = 0$) and **Quantum Max-Cut / Antiferromagnetic Heisenberg** ($\Delta = 1$).

### Layer 1 — Standalone Pure-`Init` Lean 4.36.0 (`AnisotropicXXZ.lean`, `AuditAxioms.lean`)

Zero Mathlib dependencies, zero `sorry`, zero `native_decide` / `Lean.ofReduceBool` / `Lean.trustCompiler`. Formally verifies **25 exact algebraic & combinatorial theorems**:
- Bell-basis rank-2 dual degeneracy at $2 a^2 = 1 + \Delta$ (Branch M),
- Exact $C^1$-tangency perfect-square identities for $E_{\mathrm{M}} - E_{\mathrm{L}}$ and $E_{\mathrm{M}} - E_{\mathrm{R}}$,
- Exact one-line sum-of-squares matching gain $\Delta_{\mathrm{M}} = \frac{s_c^2 + (c\sqrt{1+t} - \sqrt{1+\Delta})^2}{2} \ge \frac{s_c^2}{2} > 0$,
- Exact linear matching-gain identities on Branches L and R,
- Critical bifurcation law $c_{\mathrm{crit}}(\Delta)^2 = \frac{8(1+\Delta)}{(3+\Delta)^2}$ collapsing continuously to $c_{\mathrm{crit}}(1) = 1$ at the isotropic Heisenberg point,
- Universal strict positivity of Branch R gain at $t = 1$ whenever active,
- Exact $2 \times 2$ star-monogamy sector discriminant identity and Heisenberg continuity,
- Exact $K_3$ kink at $\Delta = -1/2$, odd-clique $K_{2k+1}$ energy identity, triangle excess lemma, and unconditional Edmonds odd-set polytope scaling $d = 4/5$ (and stars-only $d = 2/3$),
- Exact axial $Z$-marginal-preserving matching gains (antiparallel and parallel),
- Exact Bell-triangle eigenvalue sum identity and shifted-PSD ratio monotonicity,
- All 7 exact Pythagorean rational Bloch radii and dominance over the classical product-state ceiling.

### Layer 2 — AST-Audited Zero-Float Exact-$\mathbb{Q}$ Verifier (`verify_m15_zero_float.py`, `test_m15_verify.py`)

Uses Python `fractions.Fraction` exclusively with a self-checking AST gate (`0` float literals, `0` `float()` calls, `0` floating-point module imports). Certifies **30 exact theorems** (`14,894` valid 2D boxes per theorem across the exact two-qubit Bell triangle $|2s_{xy}| \le 1 - s_z$, $s_z \in [-1, 1]$) using exact Abel summation of our closed-form 2D $O(2)$ Gaussian rounding CDF $F_{\mathrm{CDF}}(\alpha; s)$:
- **10 exact benchmark certificates** at $\Delta \in \{0, 1/4, 1/2, 3/4, 1\}$ for both unconditional $d = 4/5$ (`0.678, 0.628, 0.600, 0.590, 0.584`) and full-polytope $d = 1$ (`0.684, 0.634, 0.608, 0.600, 0.595`), beating the classical product-state ceiling at every $\Delta$.
- **20 contiguous continuous $\Delta$-slabs** partitioning the entire real interval $\Delta \in [0, 1]$, certifying universal approximation ratio floors $\alpha(\Delta) \ge 0.578$ (unconditional $d = 4/5$) and $\alpha(\Delta) \ge 0.588$ (full polytope $d = 1$) for **every real $\Delta \in [0, 1]$**.

## Quick Reproduction

```bash
# 1. Layer 1: Lean 4.36.0 compilation and axiom audit (requires Lean 4.36.0)
lean -o AnisotropicXXZ.olean AnisotropicXXZ.lean
LEAN_PATH=. lean AuditAxioms.lean

# 2. Layer 2: AST-audited zero-float exact-Q verification suite (Python >= 3.10 + pytest)
pytest -v -W error test_m15_verify.py

# 3. Regenerate vector STIX figures (optional, requires numpy + matplotlib)
python make_figures_m15.py
```

## Repository Contents

| File | Description |
|---|---|
| `AnisotropicXXZ.lean` | 25 standalone pure-`Init` Lean 4.36.0 theorems |
| `AuditAxioms.lean` | Axiom audit script (`#print axioms` for all 25 theorems) |
| `verify_m15_zero_float.py` | AST-audited zero-float exact-$\mathbb{Q}$ verifier (30 certificates) |
| `test_m15_verify.py` | 5-test `pytest` verification suite |
| `make_figures_m15.py` | Reproducible STIX figure generator |
| `figures/` | Generated vector PDFs (`fig1_xxz_phase_diagram.pdf`, `fig2_xxz_approx_curve.pdf`) |
| `lean-toolchain` | Pinned Lean toolchain (`leanprover/lean4:v4.36.0`) |
| `.github/workflows/ci.yml` | GitHub Actions CI running both Lean 4.36.0 and zero-float `pytest` |
