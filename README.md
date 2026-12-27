# PC-001956 — Sharp Time–Energy Uncertainty Bounds, Comb-EEGS Response Theory, Fisher Calibration, and Primary-Source Audit

**Claim:** `partial result` for [PC-1956 / PC-001956](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1956) (*Simultaneous sub-femtosecond and sub-meV resolution in electron energy-gain spectroscopy*).

This package provides a rigorous theoretical and numerical resolution of the uncertainty, signal-filtering, calibration, and shot-noise physics posed in `arXiv:2503.14678v2` (Sec. 6.5) and related primary literature. It does **not** report an experimental laboratory demonstration (which remains open, as `PC-1956` is marked `needs_data: true`). See [proof.md](proof.md) for complete theorems, proofs, tables, caveats, and source-by-source comparisons.

## Main Results

1. **Theorem 1 (Uncertainty hierarchy, reclassified chirped-product identity, and stationary-LTI bound):** Exact single-particle Robertson–Schrödinger bound ($\hbar/2 = 0.3291059785\,\text{eV}\cdot\text{fs}$; FWHM–FWHM $4\ln(2)\hbar = 1.8249510487\,\text{eV}\cdot\text{fs}$; target $1\,\text{fs}\times 1\,\text{meV} = 0.0030385349\,(\hbar/2)$); exact Fourier variance identity for the coherent product wavepacket $\psi_e(t)E(t)$ (explicitly **withdrawn** in rev 2 as a chirped delay-scan resolution limit or explanation of `arXiv:2405.12017v1`'s `11 meV` feature, contrasted against the `W=1` intensity-gated delay-scan width which stays flat at `6.66–6.76 meV` optimal / `10.75–10.81 meV` for a `2.1 meV` Gaussian line across `25–100 fs` vs. `73.00–18.29 meV` from $\psi_e E$); bipartite $4\times 4$ covariance positivity allowing arbitrarily small $\sigma_{t_e}\sigma_{E_p}$ (`0.00012154` $\hbar/2$ separable, `0.00018755` $\hbar/2$ TMSV); and the stationary causal LTI Gaussian-envelope bound ($\tau_r\cdot\Delta E_r = \hbar$; $m=1$ envelope weight at $2\,\text{eV}$ suppressed by $e^{-5\times 10^5}$).
2. **Theorem 2 (Exact comb-EEGS kernel, Talbot blur, gate–comb trade-off, and conditional gated case):** Exact Bessel energy variance ($2|\beta_m|^2$) and Graf harmonic identity $M_m = i^m e^{-im\Omega t_0} J_m(4|\beta_m|\sin(2\pi m d/z_T))$ (global ceiling $|M_1|^2 \le 0.3385671392$), universal velocity-dispersion Talbot blur $\sigma_{t,{\rm blur}} = 2(d/z_T)T_\Omega\sigma_{E,0}/(\hbar\Omega)$ independent of $(m_e, v, \gamma)$, exact half-harmonic ($\omega_L = \Omega/2$) FREHD-type gain–loss collision cross-term $-2\operatorname{Re}\{\beta_s^2 e^{i\Omega\tau} M_1^*\}$, exact periodic comb-passband filter kernel $K_{W_{\rm comb}}(\Delta t)$ with echo series, and the Gaussian AM–GM gate–comb bound $V_E^{(1)} V_\tau^{(1)} \le e^{-\pi} = 0.043214$ (both factors can equal `0.207880` at $x=\sqrt{\pi}$; it trades comb contrast against delay-fringe visibility and raises dose, and does **not** by itself rule out simultaneous sub-fs / sub-meV resolution). The revision-0 sub-fs / sub-meV working point ($\sigma_M = 0.25\,\text{fs}$) is **withdrawn** as an unconditional claim and retained as a **conditional** gated diagnostic (assuming an external `0.25 fs` multiplicative gate, phase averaging/control, and $T_\Omega = 2.06783\,\text{fs}$ periodicity): `94.18%` of the `625.06 as` delay FWHM is set by the gate (vs. `108.31 as` bare blurred probe above baseline), `1.316 eV` rms broadening erases the `2 eV` comb ($\eta_W = 0.15037$ is `0.99984×` filling fraction; gated loss leaks at `0.99995×` gain; finite-$\sigma_{E,0}$ elastic leakage is `3.440e-6`), and fixed $\phi_L=0$ yields a `93.59%` on-resonance dip and `-348.97 as` peak shift. Consistent cross-products: `2.25092e-4 eV·fs` (FWHM×FWHM) and `4.05924e-5 eV·fs = 1.23341e-4 (ħ/2)` (Gaussian-eq rms×rms).
3. **Theorem 3 (2×2 Fisher calibration & fair energy-filtered shot-noise comparison):** Exact closed-form Lorentzian Fisher information with background $I_{\rm lor}(b) = (\pi/\Gamma)(1 - 4b - 8b^2 + 8b^{3/2}\sqrt{1+b})$ (fixing a factor-of-2 / coefficient bug in `SymPy 1.14.0`'s symbolic integrator, confirmed to `~1e-80` against 80-dps `mpmath.quad`), Gaussian timing Fisher information, exact $2\times 2$ coupled chirped FIM inflation $(1-\rho^2)^{-1/2}$, and a fair shot-noise comparison against conventional energy-filtered EEGS of the same gated signal (rev-0's unfair `6,587×` unfiltered baseline is **withdrawn**; the Gaussian comb filter carries a `14.26×` dose penalty vs. ideal $\eta=1, B=0$ EF EEGS and `8.63×` vs. unmodulated high-pass $E > E_0 + 0.25\,\text{eV}$).
4. **Theorem 4 (Primary-source audit of 7 arXiv papers):** Exact verification of published equations/constants across `arXiv:2503.14678v2`, `2010.13510`, `2212.12457v1`, `2105.03729v2`, `2305.03005v1`, `2405.12017v1`, and `2411.14518v1`, including an **exact erratum** in `arXiv:2010.13510` line 619 free-electron density-matrix propagator $T(z,z')$ (spurious `-i` prefactor and `z^2+z'^2` instead of `z^2-z'^2`, breaking Hermiticity and trace normalization).

## Verification

Requires Python 3 with `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper
```

Expected: `verify.sh` emits `SUMMARY_JSON={...}` deterministically (single-core, `<3 s`), and `--tamper` prints `TAMPER_TESTS_REJECTED=22/22`.

## Files

- `proof.md` — complete statements, proofs, tables, caveats, and literature comparison
- `log.md` — chronological research log including self-fixes and errata discoveries
- `verify.py`, `verify.sh` — independent SymPy / 60-dps `mpmath` / `python-flint` Arb verifier and 22/22 tamper suite
- `data/theorem1_uncertainty.json`, `data/theorem2_comb_eegs.json`, `data/theorem3_fisher_calibration.json`, `data/theorem4_literature_audit.json` — certified outputs (generated at 80 dps)
- `summary.json`, `check_output.txt`, `manifest.json` — canonical summary JSON, verifier stdout, and SHA-256 inventory
- `trace/events.jsonl` — redacted research tool trajectory for this problem
