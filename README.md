# PC-001956 — Sharp Time–Energy Uncertainty Bounds, Comb-EEGS Response Theory, Fisher Calibration, and Primary-Source Audit

**Claim:** `partial result` for [PC-1956 / PC-001956](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1956) (*Simultaneous sub-femtosecond and sub-meV resolution in electron energy-gain spectroscopy*).

This package provides a rigorous theoretical and numerical resolution of the uncertainty, signal-filtering, calibration, and shot-noise physics posed in `arXiv:2503.14678v2` (Sec. 6.5) and related primary literature. It does **not** report an experimental laboratory demonstration (which remains open, as `PC-1956` is marked `needs_data: true`). See [proof.md](proof.md) for complete theorems, proofs, tables, caveats, and source-by-source comparisons.

## Main Results

1. **Theorem 1 (Uncertainty hierarchy & causal obstruction):** Exact single-particle Robertson–Schrödinger bound ($\hbar/2 = 0.3291059785\,\text{eV}\cdot\text{fs}$; FWHM–FWHM $4\ln(2)\hbar = 1.8249510487\,\text{eV}\cdot\text{fs}$; target $1\,\text{fs}\times 1\,\text{meV} = 0.0030385349\,(\hbar/2)$), exact chirped-pulse coherent overlap bound $\sigma_\omega^{\rm eff\,2} - 1/(4\sigma_e^2) = (\sigma_0^2+\sigma_e^2)/(\phi_2^2 + 4\sigma_0^4 + 4\sigma_0^2\sigma_e^2) > 0$ (verified against `arXiv:2405.12017v1`: `9.4416 meV` vs. `11 meV` observed), bipartite $4\times 4$ covariance positivity allowing arbitrarily small $\sigma_{t_e}\sigma_{E_p}$ (explicitly `0.00012154` $\hbar/2$ separable and `0.00018755` $\hbar/2$ entangled TMSV), and causal LTI resonance obstruction ($\tau_r\cdot\Delta E_r = \hbar$; envelope Fourier weight at $m=1$ harmonic of $2\,\text{eV}$ suppressed by $e^{-5\times 10^5}$).
2. **Theorem 2 (Exact comb-EEGS kernel, Talbot blur, gate–comb trade-off, and withdrawn working point):** Exact Bessel energy variance ($2|\beta_m|^2$) and Graf harmonic identity $M_m = i^m e^{-im\Omega t_0} J_m(4|\beta_m|\sin(2\pi m d/z_T))$ (global ceiling $|M_1|^2 \le 0.3385671392$), universal velocity-dispersion Talbot blur $\sigma_{t,{\rm blur}} = 2(d/z_T)T_\Omega\sigma_{E,0}/(\hbar\Omega)$ independent of $(m_e, v, \gamma)$, exact half-harmonic ($\omega_L = \Omega/2$) FREHD-type gain–loss collision cross-term $-2\operatorname{Re}\{\beta_s^2 e^{i\Omega\tau} M_1^*\}$, exact periodic comb-passband filter kernel $K_{W_{\rm comb}}(\Delta t)$ with echo series, and the universal AM–GM gate–comb bound $V_E^{(1)} V_\tau^{(1)} \le e^{-\pi} = 0.043214$. The revision-0 sub-fs / sub-meV working point ($\sigma_M = 0.25\,\text{fs}$) is **explicitly withdrawn** after evaluating the full coherent real-field joint signal $P_W(\omega_L, \tau; \phi_L)$: the gate sets `94.18%` of the `625.06 as` delay FWHM (vs. `108.31 as` blurred bare probe above baseline), broadens gated teeth by `1.316 eV` rms (erasing the `2 eV` comb so $\eta_W = 0.15037$ is `0.99984×` the window filling fraction and gated loss leaks at `0.99995×` gain; finite-$\sigma_{E,0}$ elastic leakage is `3.440e-6`), and produces a `93.59%` on-resonance dip and `-348.97 as` peak shift at fixed $\phi_L=0$. Consistent cross-products for the gated diagnostic are `2.25092e-4 eV·fs` (FWHM×FWHM) and `4.05924e-5 eV·fs = 1.23341e-4 (ħ/2)` (Gaussian-eq rms×rms, correcting rev-0's `2.198e-5 ħ/2`).
3. **Theorem 3 (2×2 Fisher calibration & fair energy-filtered shot-noise comparison):** Exact closed-form Lorentzian Fisher information with background $I_{\rm lor}(b) = (\pi/\Gamma)(1 - 4b - 8b^2 + 8b^{3/2}\sqrt{1+b})$ (fixing a factor-of-2 / coefficient bug in `SymPy 1.14.0`'s symbolic integrator, confirmed to `~1e-80` against 80-dps `mpmath.quad`), Gaussian timing Fisher information, exact $2\times 2$ coupled chirped FIM inflation $(1-\rho^2)^{-1/2}$, and a fair shot-noise comparison against conventional energy-filtered EEGS of the same gated signal (rev-0's unfair `6,587×` unfiltered baseline is **withdrawn**; the Gaussian comb filter carries a `14.26×` dose penalty vs. ideal $\eta=1, B=0$ EF EEGS and `8.63×` vs. unmodulated high-pass $E > E_0 + 0.25\,\text{eV}$).
4. **Theorem 4 (Primary-source audit of 7 arXiv papers):** Exact verification of published equations/constants across `arXiv:2503.14678v2`, `2010.13510`, `2212.12457v1`, `2105.03729v2`, `2305.03005v1`, `2405.12017v1`, and `2411.14518v1`, including an **exact erratum** in `arXiv:2010.13510` line 619 free-electron density-matrix propagator $T(z,z')$ (spurious `-i` prefactor and `z^2+z'^2` instead of `z^2-z'^2`, breaking Hermiticity and trace normalization).

## Verification

Requires Python 3 with `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper
```

Expected: `verify.sh` emits `SUMMARY_JSON={...}` deterministically (single-core, `<3 s`), and `--tamper` prints `TAMPER_TESTS_REJECTED=20/20`.

## Files

- `proof.md` — complete statements, proofs, tables, caveats, and literature comparison
- `log.md` — chronological research log including self-fixes and errata discoveries
- `verify.py`, `verify.sh` — independent SymPy / 60-dps `mpmath` / `python-flint` Arb verifier and 20/20 tamper suite
- `data/theorem1_uncertainty.json`, `data/theorem2_comb_eegs.json`, `data/theorem3_fisher_calibration.json`, `data/theorem4_literature_audit.json` — certified outputs (generated at 80 dps)
- `summary.json`, `check_output.txt`, `manifest.json` — canonical summary JSON, verifier stdout, and SHA-256 inventory
- `trace/events.jsonl` — redacted research tool trajectory for this problem
