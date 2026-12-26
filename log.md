# Development Log — PC-001956

Chronological record of source checks, derivations, false alarms ruled out, self-fixes, and verification steps.

1. **Duplicate and problem-record check.** Read `PC-1956` (`PC-001956`) from `problems_index_live.json` and the full problem statement from the OpenRSI Founding catalog snapshot. Searched `OpenRSI-Foundation/physics-commons` issues (`--state all`) for `"PC-1956"`, `"PC-001956"`, `"2503.14678"`, `"sub-meV"`, `"energy-gain"`, and `"EEGS"`: confirmed zero prior submissions for `PC-1956` (issue `#1956` is a review of `#1938` / `PC-328`, unrelated).
2. **Primary-source retrieval and direct inspection.** Downloaded and opened 7 open-access arXiv primary sources (6 LaTeX source bundles + 2 PDFs extracted with Ghostscript `txtwrite`):
   - `arXiv:2503.14678v2` (García de Abajo et al., *Roadmap for Quantum Nanophotonics with Free Electrons*, Secs. 2, 6, 8, 9, 11, and references)
   - `arXiv:2010.13510` (García de Abajo & Di Giulio, *ACS Photonics* **8**, 945–974, 2021; ref 30 of Roadmap)
   - `arXiv:2212.12457v1` (Auad et al., *Nat. Commun.* **14**, 4442, 2023; ref 11)
   - `arXiv:2105.03729v2` (Henke et al., *Nature* **600**, 653–658, 2021; ref 10)
   - `arXiv:2305.03005v1` (Gaida et al., *Nat. Photonics* **18**, 509–515, 2024; ref 17)
   - `arXiv:2405.12017v1` (Müller et al., 2024; ref 134)
   - `arXiv:2411.14518v1` (Baum & Ropers, 2024; ref 188)
   (Also retrieved `arXiv:2504.16894` and `arXiv:2505.06124` for background context.)
3. **Derivation checks, false alarms ruled out, and self-fixes:**
   - **False alarm ruled out (`arXiv:2411.14518v1`):** Initial script accidentally multiplied `Delta` by `f_diff` a second time, giving `16,000 h` instead of `~170 h`. Re-reading the PDF text confirmed `Delta = f_gate * dI_inst ~ 2e-5` (relative Bragg change), giving `T_min = 173.61 h` (rounded `f_gate = 1e-3`) or `160.0 h` (exact `625/600000`).
   - **False alarm ruled out (`arXiv:2010.13510` Eq. `MMnum`):** Verified Graf's addition theorem identity `sum_l J_l(u) J_{l+m}(u) e^{i l phi} = i^m e^{-i m phi/2} J_m(2 u sin(phi/2))` to `~1e-81` at 80 dps; Eq. `MMnum` and the `< 34%` bound (`max J_1^2 = 0.3385671392`) are exact.
   - **Real erratum confirmed (`arXiv:2010.13510` line 619):** The printed free-propagation density-matrix kernel `T(z,z') = (-i gamma^2 q_0 / 2 pi d) exp[(i gamma^2 q_0 / 2 d)(z^2 + z'^2)]` violates both Hermiticity and trace normalization (`Tr = 0.961427 - 0.156018i` at `a=3, s=1`). Exact unitary propagation gives `(gamma^2 q_0 / 2 pi d) exp[(i gamma^2 q_0 / 2 d)(z^2 - z'^2)]` (and the prose reverses `PPINEM` and `PPINEMd`).
   - **Minor source omissions confirmed:** Missing `c/(4 pi hbar omega)` prefactor inside the integral on `arXiv:2212.12457v1` line 480 (final RHS `c/(8 Q hbar)` is exact); missing `2 pi` in prose on `arXiv:2010.13510` line 417 (`v/omega_{n0}` vs. Eq. `psicomb` `2 pi s v / omega_{n0}`).
   - **SymPy 1.14.0 integrator bug caught and fixed:** `sp.integrate` returned a bogus closed form for `I_lor(b)` (factor-of-2 error and `4 b^{3/2}` instead of `8 b^{3/2}`, going negative at `b=1`). Re-derived via partial fractions by hand: `(pi/G)*(1 - 4b - 8b^2 + 8 b^{3/2} sqrt(1+b))`, verified to `~1e-80` against 80-dps `mpmath.quad`.
   - **Self-fixes in `generate_data.py`:** (i) Fixed sign of `exp(-i m Omega t0)` in `M_harm` and increased `M_max` from 24 to 45 after assertion failure (`0.4122` vs `9.9456`); (ii) fixed missing `* dt` in `norm_err = abs(den_var * dt / T_Om - 1)` after inspecting output JSON (`144.079`); (iii) replaced hardcoded `eta_W = 0.1503976` in Theorem 3 with the exact Theorem 2 `eta_comb_exact` value for exact cross-theorem consistency.
4. **Heavy compute on Slurm, fast independent verifier.** Ran 80-dps certificate generation (`generate_data.py`) on a dedicated CPU compute node via Slurm. Built `verify.py` (SymPy + 60-dps `mpmath` + `python-flint` Arb) with 16/16 independent tamper mutations (`--tamper`).
