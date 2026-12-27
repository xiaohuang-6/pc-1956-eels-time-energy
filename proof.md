# Sharp Time–Energy Uncertainty Bounds, Comb-EEGS Response Theory, Fisher Calibration, and Primary-Source Audit for PC-001956

**Claim type:** `partial result` (rigorous theoretical, symbolic, and 60–80 dps arbitrary-precision resolution of the uncertainty, sideband-filtering, calibration, and shot-noise physics; no laboratory experimental demonstration is claimed, since `PC-1956` is marked `needs_data: true`).

## 0. Scope, Prior Work, and Non-Overlap

The open problem **PC-001956** (*Simultaneous sub-femtosecond and sub-meV resolution in electron energy-gain spectroscopy*, posed in Sec. 6.5 of F. J. García de Abajo et al., *Roadmap for Quantum Nanophotonics with Free Electrons*, `arXiv:2503.14678v2`, 2025) asks whether a single electron-beam experiment can measure a material's optical response with calibrated temporal resolution below $1\,\text{fs}$ and calibrated spectral resolution below $1\,\text{meV}$ when the two resolutions derive from different particles (a narrowband tunable laser and a sideband-shaped electron energy comb).

Prior issue search on `OpenRSI-Foundation/physics-commons` (`--state all`) found **zero** existing submissions for `PC-1956` or `PC-001956` (issue `#1956` is an unrelated review of `#1938` / `PC-328`).

### Delineation from Prior Literature

| Primary source | Established result (cited, not re-claimed) | New contribution in this submission |
|---|---|---|
| García de Abajo et al., `arXiv:2503.14678v2` (2025), Secs. 6.2 & 6.5 | Qualitative proposal to combine a $\sim 2\,\text{eV}$ electron energy comb with a scanned $<2\,\text{eV}$ laser to beat $\sigma_E\Delta t < \hbar/2$. | **Thm. 1–3:** exact two-particle covariance proof, causal LTI obstruction, full comb-EEGS filter kernel, universal Gaussian gate–comb AM–GM trade-off, full joint-signal audit (withdrawing the rev-0 working point), Talbot velocity blur, half-harmonic collision identity, and $2\times 2$ Fisher calibration + fair energy-filtered shot-noise comparison. |
| García de Abajo & Di Giulio, `arXiv:2010.13510` (*ACS Photonics* **8**, 945–974, 2021) | Nonrecoil PINEM factor $\mathcal{P}_d$, Talbot distance $z_T$, Graf harmonic formula `MMnum`, `< 34%` ceiling, Coulomb estimates, and free-propagation density-matrix kernel (line 619). | **Thm. 2:** exact phase of $M_m$, Bessel variance bound, universal velocity-dispersion blur (independent of $m_e, v, \gamma$). **Thm. 4:** **exact erratum** on line 619 (`-i` prefactor and `z^2+z'^2` instead of `z^2-z'^2`), plus prose `2\pi` omission on line 417 and `PPINEM`/`PPINEMd` swap. |
| Auad et al., `arXiv:2212.12457v1` (*Nat. Commun.* **14**, 4442, 2023) | Experimental $200\,\mu\text{eV}$ EEGS on WGM spheres ($Q\sim 10^4$), reciprocity ratio $\mathcal{R}^{\rm EEGS}_{\rm CL} = 2Qc^2 I^{\rm ext}/(\hbar\omega_0^4)$. | **Thm. 4:** exact audit of threshold $I_{\rm thresh}(2\,\text{eV}) = 5.001055\times 10^{10}\,\text{W/m}^2$, ratios `0.3999` / `19.9958`, PS $Q = 10784.6$ vs. `10541`, and missing `c/(4\pi\hbar\omega)` inside the integral on line 480. |
| Henke et al., `arXiv:2105.03729v2` (*Nature* **600**, 653–658, 2021) | CW $\text{Si}_3\text{N}_4$ microresonator phase modulation ($\kappa/2\pi = 390\,\text{MHz}$, FWHM $= 560\,\text{MHz}$, `3.2 ueV` double-peaked feature). | **Thm. 4:** exact conversion $h\cdot 390\,\text{MHz} = 1.6129\,\mu\text{eV}$ (`3.2 ueV` is $1.984\times \hbar\kappa$, reflecting the doublet splitting), $Q=496{,}127$, $P(g=1)=0.8842\,\mu\text{W}$. |
| Gaida et al., `arXiv:2305.03005v1` (*Nat. Photonics* **18**, 509–515, 2024) | FREHD sequential phase-reference modulation and shot-noise formula $N = 1/(4\eta^2 g^2)$. | **Thm. 2(c):** exact half-harmonic ($\omega_L = \Omega/2$) gain–loss collision yields a FREHD-type cross-term $-2\operatorname{Re}\{\beta_s^2 e^{i\Omega\tau} M_1^*\}$. **Thm. 4:** exact verification $N=2500$. |
| Müller et al., `arXiv:2405.12017v1` (2024) | Chirped-pulse PINEM (`GDD = 54,300 fs^2`, `25 ps` laser, `200 fs` electron, `11 meV` resolved feature). | **Thm. 1(b) (reclassified in rev 2):** exact coherent product-wavepacket $\psi_e E$ width (`9.4416 meV` at `200 fs`, `73.00–18.29 meV` at `25–100 fs`; **withdrawn** as delay-scan resolution or explanation of `11 meV`), contrasted against the actual `W=1` intensity-gated delay-scan width (flat at `6.66–6.76 meV` optimal, `10.75–10.81 meV` for a `2.1 meV` Gaussian line across `25–100 fs`). |
| Baum & Ropers, `arXiv:2411.14518v1` (2024) | Shot-noise wall for unfiltered sparse attosecond modulation (`T_min ~ 170 h` at `I_0 = 10^6 e-/s`). | **Thm. 3(b) & 4:** exact verification (`160.0 h` exact `f_gate`, `173.61 h` rounded `1e-3`), plus a fair energy-filtered EEGS dose comparison (rev-0 unfiltered `6,587×` claim withdrawn). |

---

## 1. Conventions and Fundamental Constants

We adopt exact CODATA 2018 SI defining/recommended constants: $h = 6.62607015\times 10^{-34}\,\text{J}\cdot\text{s}$, $\hbar = h/(2\pi)$, $e = 1.602176634\times 10^{-19}\,\text{C}$, $c = 299792458\,\text{m/s}$, $m_e = 9.1093837015\times 10^{-31}\,\text{kg}$, and $\varepsilon_0 = 8.8541878128\times 10^{-12}\,\text{F/m}$. Hence

$$\hbar = 0.658211956951\,\text{eV}\cdot\text{fs}, \qquad \frac{\hbar}{2} = 0.329105978475\,\text{eV}\cdot\text{fs}.$$

For any Gaussian intensity profile $|f(t)|^2 \propto e^{-t^2/(2\sigma_t^2)}$, the full width at half maximum is $\text{FWHM}_t = 2\sqrt{2\ln 2}\,\sigma_t$. All symbolic checks are performed in `SymPy 1.14.0`, and all high-precision numerical certificates are generated at `80 dps` in `mpmath 1.4.1` and `python-flint 0.9.0` (Arb) and independently re-verified at `60 dps` by `verify.py`.

---

## 2. Theorem 1 — Sharp Uncertainty Hierarchy and Causal Obstruction

**(a) Single-particle Robertson–Schrödinger benchmark.** For any normalized wave packet $\psi \in H^1(\mathbb{R})$ with $t\psi \in L^2(\mathbb{R})$ and $\tilde{\psi}(E) = (2\pi\hbar)^{-1/2}\int_{\mathbb{R}} \psi(t)e^{iEt/\hbar}\,dt$, the canonical commutator $[\hat{t}, \hat{E}] = -i\hbar$ implies

$$\sigma_t^2\,\sigma_E^2 - \operatorname{Cov}(t,E)^2 \ge \frac{\hbar^2}{4}, \qquad \sigma_t\,\sigma_E \ge \frac{\hbar}{2} = 0.329105978475\,\text{eV}\cdot\text{fs},$$

with equality iff $\psi$ is a chirpless Gaussian (for a linearly chirped Gaussian $\psi(t) \propto \exp[-t^2/(4\sigma_e^2) - i\alpha t^2/2]$, $\operatorname{Cov}(t,E) = \hbar\alpha\sigma_e^2$ and $\sigma_t^2\sigma_E^2 - \operatorname{Cov}(t,E)^2 - \hbar^2/4 = 0$ identically, `SymPy` residual `0`). For intensity-FWHM widths,

$$\text{FWHM}_t\cdot\text{FWHM}_E = 8\ln(2)\,\sigma_t\sigma_E \ge 4\ln(2)\,\hbar = 1.824951048685\,\text{eV}\cdot\text{fs}.$$

The target product $(1\,\text{fs})(1\,\text{meV}) = 10^{-3}\,\text{eV}\cdot\text{fs}$ equals $0.003038534896\,(\hbar/2)$ — a factor of **$329.106\times$** below the single-particle rms bound and **$1{,}824.95\times$** below the Gaussian FWHM–FWHM bound. Consequently, a single laser pulse setting EEGS spectral resolution $\sigma_E^{(L)} \le 1\,\text{meV}$ must obey

$$\sigma_t^{(L)} \ge 329.105978475\,\text{fs}, \qquad \text{FWHM}_t^{(L)} \ge 774.985355054\,\text{fs}.$$

**(b) Coherent product-wavepacket width vs. $W=1$ chirped delay-scan resolution (reclassified in revision 2).** Let a transform-limited Gaussian optical pulse of rms duration $\sigma_0$ acquire group-delay dispersion (GDD) $\phi_2 \in \mathbb{R}$, yielding duration $\sigma_L = \sqrt{\sigma_0^2 + \phi_2^2/(4\sigma_0^2)}$ and chirp rate $C = \phi_2/(4\sigma_0^2\sigma_L^2)$ (preserving spectral variance $\frac{1}{4\sigma_L^2} + C^2\sigma_L^2 = \frac{1}{4\sigma_0^2}$, `SymPy` residual `0`). The product envelope $\psi_e(t)E(t) \propto \exp[-(A + iB)t^2]$ with $A = \frac{1}{4\sigma_L^2} + \frac{1}{4\sigma_e^2}$ and $B = C/2$ has exact Fourier intensity variance $\sigma_\omega^{\rm eff\,2} = A + B^2/A$:

$$\sigma_\omega^{\rm eff\,2} - \frac{1}{4\sigma_e^2} = \frac{\sigma_0^2 + \sigma_e^2}{\phi_2^2 + 4\sigma_0^4 + 4\sigma_0^2\sigma_e^2} > 0 \qquad \forall\,(\sigma_0, \sigma_e, \phi_2) \in \mathbb{R}_{>0}^2 \times \mathbb{R}.$$

**Scope correction (revision 2):** This identity governs **only** the Fourier width of the coherent product wavepacket $\psi_e(t)E(t)$ (i.e., the width of a single electron sideband along the spectrometer energy axis $E$ at fixed delay). **It is *withdrawn* as a resolution limit for a chirped delay scan and as an explanation of the `11 meV` feature in `arXiv:2405.12017v1`.** In `arXiv:2405.12017v1`, the delay scan records electron *energy* (to fit sideband spacing $\Delta E(\tau) = \hbar\omega_{\rm inst}(\tau)$ and coupling strength $|g(\tau)|$), not electron arrival time; integrating over energy ($W \equiv 1$ in Theorem 2(d)) means only the electron intensity $|\psi_e(t-\tau)|^2$ gates $|E_{\rm loc}(t)|^2$, with no $1/(4\sigma_e^2)$ term. For a Gaussian spectral feature $H(\omega) = \exp[-\omega^2/(4s_w^2)]$ (intensity FWHM $c_{\rm FWHM}\hbar s_w$) transmitted by the chirped pulse $E(\omega) = \exp[-(s_0^2 + i\phi_2/2)\omega^2]$, setting $s_{0,{\rm eff}}^2 = s_0^2 + 1/(4s_w^2)$ and $s_{L,{\rm eff}}^2 = s_{0,{\rm eff}}^2 + \phi_2^2/(4s_{0,{\rm eff}}^2)$ gives the exact $W=1$ delay-scan FWHM (mapped via $\hbar C = 0.0121218\,\text{meV/fs}$):

$$\Delta E_{W=1} = c_{\rm FWHM}\,\hbar C\sqrt{\sigma_e^2 + s_{L,{\rm eff}}^2},$$

which is minimized at $s_{0,{\rm eff}}^2 = |\phi_2|/2$ ($\sqrt{|\phi_2|} = 233.024\,\text{fs}$, optimal line FWHM `4.70336 meV`), yielding minimum intensity FWHM `6.65156 meV` (amplitude $|g|$ FWHM `9.40673 meV`) as $\sigma_e \to 0$. Evaluated on `arXiv:2405.12017v1` ($\phi_2 = 54{,}300\,\text{fs}^2$, $\text{FWHM}_L = 25\,\text{ps}$, $\sigma_0 = 2.55733\,\text{fs}$):

| Electron $\text{FWHM}_e$ | Thm. 1(b) $\psi_e E$ width (meV) | Inst. chirp-sweep (meV) | $W=1$ opt. Gauss `4.70 meV` (meV) | $W=1$ Gauss `2.10 meV` (meV) | $W=1$ Gauss `1.00 meV` (meV) |
|---:|---:|---:|---:|---:|---:|
| 25 fs | `72.999` | `0.303` | `6.658` | `10.746` | `22.146` |
| 50 fs | `36.504` | `0.606` | `6.679` | `10.759` | `22.153` |
| 100 fs | `18.290` | `1.212` | `6.761` | `10.810` | `22.177` |
| 200 fs | `9.442` | `2.424` | `7.080` | `11.012` | `22.277` |

*(Direct FFT checks on the `2.10 meV` Gaussian line match to `<0.07%`: `10.739, 10.754, 10.806, 11.006 meV`; Lorentzian peaks of `0.5 / 1.0 / 9.7 meV` likewise stay flat across `25–100 fs` near `10.35–10.44`, `6.18–6.33`, and `10.76–10.86 meV`.)* Thus the `9.442 meV` value at `200 fs` was merely a numerical coincidence with the `11 meV` observed feature; the delay-scan image width is set by the chirp-dispersion scale $\sqrt{\phi_2}$ and the feature width, not by $1/\sigma_e$.

**(c) Bipartite electron–photon Robertson–Schrödinger admissibility.** On the composite Hilbert space $\mathcal{H}_e \otimes \mathcal{H}_p$ with canonical ordering $(\hat{t}_e, \hat{E}_e, \hat{t}_p, \hat{E}_p)$ and symplectic form $\Omega_{\rm symp} = \operatorname{diag}(J, J)$, $J = \begin{pmatrix}0 & 1 \\ -1 & 0\end{pmatrix}$, we have $[\hat{t}_e, \hat{E}_p] = 0$. The exact physicality criterion $\Sigma + \frac{i\hbar}{2}\Omega_{\rm symp} \succeq 0$ enforces $\sigma_{t_e}\sigma_{E_e} \ge \hbar/2$ and $\sigma_{t_p}\sigma_{E_p} \ge \hbar/2$ separately, while leaving the cross-product $\sigma_{t_e}\sigma_{E_p} > 0$ **unbounded from below**:
- *Separable product Gaussian:* $\sigma_{t_e} = 0.2\,\text{fs}$ ($\sigma_{E_e} = 1.64553\,\text{eV}$) and $\sigma_{E_p} = 0.2\,\text{meV}$ ($\sigma_{t_p} = 1645.53\,\text{fs}$) yield $\sigma_{t_e}\sigma_{E_p} = 4\times 10^{-5}\,\text{eV}\cdot\text{fs} = 1.215414\times 10^{-4}\,(\hbar/2)$.
- *Pure entangled two-mode squeezed vacuum (TMSV, $r=0.5$):* Arb/mpmath confirms $\det\Sigma/(\hbar/2)^4 = 1.0$, $\lambda_{\min}(\Sigma + \frac{i\hbar}{2}\Omega_{\rm symp}) = -4.75\times 10^{-75}$ (zero to 80 dps), and $\sigma_{t_e}\sigma_{E_p} = 6.17232\times 10^{-5}\,\text{eV}\cdot\text{fs} = 1.875482\times 10^{-4}\,(\hbar/2)$.
- *Single-particle contrast:* attempting $\sigma_t = 1\,\text{fs}, \sigma_E = 1\,\text{meV}$ on one mode gives $\lambda_{\min} = -0.0985897 < 0$ (unphysical).

**(d) Causal LTI resonance obstruction.** For a narrow causal Lorentzian susceptibility $\chi(\omega) = \frac{\chi_0\gamma/2}{\omega_0 - \omega - i\gamma/2}$ with FWHM $\Delta E_r = \hbar\gamma$, the impulse response decays in intensity with $1/e$ lifetime $\tau_r = 1/\gamma$, enforcing the exact causal identity $\tau_r\,\Delta E_r = \hbar = 0.658211957\,\text{eV}\cdot\text{fs}$ (e.g., $\hbar\gamma = 0.2\,\text{meV} \implies \tau_r = 3.291060\,\text{ps}$). Moreover, when driven by a narrowband Gaussian laser of rms bandwidth $\sigma_E^{(L)} = 1\,\text{meV}$ ($\sigma_t^{(L)} = 329.106\,\text{fs}$), the intensity envelope $|E_{\rm loc}(t)|^2$ carries Fourier weight at the first harmonic $m=1$ of a $\hbar\Omega = 2.0\,\text{eV}$ electron comb proportional to $\exp\!\bigl[-\frac{1}{2}(\Omega\sigma_t^{(L)})^2\bigr] = \exp(-5\times 10^5)$. **Scope of this obstruction:** within a stationary causal LTI model driven solely by a Gaussian sub-meV laser envelope, the *intensity envelope* alone cannot produce a sub-fs modulation at the $2\,\text{eV}$ comb harmonic. This does not rule out mechanisms outside that model (such as carrier-phase sampling, extrinsic fast gating $M(t)$, nonlinear/non-stationary responses, or non-Gaussian broadband pulses). $\square$

---

## 3. Theorem 2 — Exact Comb-EEGS Response Kernel, Talbot Blur, Gate–Comb Trade-Off, and Withdrawal of the Rev-0 Working Point

Let the probe electron be prepared by a monochromatic PINEM modulator of photon energy $\hbar\Omega$ (period $T_\Omega = 2\pi/\Omega$) and coupling $\beta_m$, then propagated by distance $d$ (Talbot distance $z_T = 4\pi m_e v^3\gamma^3/(\hbar\Omega^2)$). In the nonrecoil frame $s = t - z/v$,

$$\psi_e(s) = g_0(s)\,\sum_{\ell=-\infty}^{\infty} c_\ell\,e^{-i\ell\Omega s}, \qquad c_\ell = J_\ell(2|\beta_m|)\,e^{i\ell\theta_m - 2\pi i\ell^2 d/z_T},$$

with incident Gaussian envelope $g_0(s) = (2\pi\sigma_{t,0}^2)^{-1/4} e^{-s^2/(4\sigma_{t,0}^2)}$ and rms energy spread $\sigma_{E,0} = \hbar/(2\sigma_{t,0})$.

**(a) Exact sideband variance, Graf harmonic identity, and harmonic ceiling.** By Jacobi–Anger / Parseval, $\sum_{\ell=-\infty}^{\infty} \ell^2 J_\ell(2|\beta_m|)^2 = 2|\beta_m|^2$ (80-dps residual `3.37e-80` at $|\beta_m|=3$), so the comb rms energy spread is $\sigma_E^{\rm comb} = \sqrt{2}\,|\beta_m|\,\hbar\Omega$, yielding the Heisenberg spike floor $\sigma_t^{\rm spike} \ge (2\sqrt{2}\,|\beta_m|\,\Omega)^{-1}$. Shifting to the spike peak time $t_0$, the intensity Fourier series $|\mathcal{P}_d(t_0 + u)|^2 = \sum_{m\in\mathbb{Z}} M_m e^{-im\Omega u}$ satisfies the exact complex Graf identity (80-dps residuals $\le 3.26\times 10^{-81}$ for $m=1,\dots,4$):

$$M_m = i^m\,e^{-im\Omega t_0}\,J_m\!\bigl(4|\beta_m|\sin(2\pi m d/z_T)\bigr),$$

bounding every nonzero harmonic by $|M_m|^2 \le \max_x J_m(x)^2$. Explicit maxima: $m=1$: `0.3385671392` (`x = 1.841183781`), $m=2$: `0.2366809678` (`x = 3.054236928`), $m=3$: `0.1886985181` (`x = 4.201188941`), $m=4$: `0.1597217004` (`x = 5.317553126`). Thus a monochromatic sinusoidal PINEM comb strictly satisfies $|M_m|^2 < 34\%$ for all $m \ge 1$ and always carries an inter-spike pedestal.

**(b) Universal velocity-dispersion Talbot blur.** An energy offset $\delta E$ shifts the velocity by $\delta v = \delta E/(m_e\gamma^3 v)$ and the $m$-th harmonic arrival phase by $\Delta\phi_m = -m\Omega d\,\delta v/v^2 = -4\pi m (d/z_T)\,\delta E/(\hbar\Omega)$. Both $m_e$, $v$, and $\gamma$ cancel identically, yielding the universal temporal blur and Gaussian harmonic visibility factor:

$$\sigma_{t,{\rm blur}} = \frac{4\pi\hbar\,(d/z_T)\,\sigma_{E,0}}{(\hbar\Omega)^2} = \frac{2\,(d/z_T)\,T_\Omega\,\sigma_{E,0}}{\hbar\Omega}, \qquad D_m = \exp\!\left(-\frac{1}{2}m^2\Omega^2\sigma_{t,{\rm blur}}^2\right).$$

**Talbot Compression Table ($\hbar\Omega = 2.0\,\text{eV}$, $T_\Omega = 2.067833848\,\text{fs}$, peak at $t_0 = +T_\Omega/4 = 0.516958\,\text{fs}$):**

| $\|\beta_m\|$ | $(d/z_T)_{\rm opt}$ | $P_{\rm peak}$ | $P_{\min}$ | Norm err | FWHM (as) | Period rms (as) | Heis. LB (as) | $\|M_1\|^2$ | $\sigma_{t,{\rm blur}}$ at 50 meV (as) | $D_1$ (50 meV) | $D_1$ (500 meV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.114825 | 2.91214 | 0.23540 | $8.5\times 10^{-80}$ | 564.03 | 402.76 | 232.71 | 0.27723 | 11.872 | 0.999350 | 0.937007 |
| 1.0 | 0.063640 | 4.67928 | 0.08481 | $2.7\times 10^{-71}$ | 314.20 | 387.10 | 116.36 | 0.31953 | 6.580 | 0.999800 | 0.980212 |
| 2.0 | 0.030056 | 7.59359 | 0.00786 | $4.5\times 10^{-67}$ | 163.25 | 391.12 | 58.18 | 0.31157 | 3.107 | 0.999955 | 0.995552 |
| 3.0 | 0.018902 | 9.94561 | 0.00127 | $1.8\times 10^{-67}$ | 111.29 | 397.14 | 38.79 | 0.29787 | 1.954 | 0.999982 | 0.998238 |
| 5.0 | 0.010556 | 13.74160 | 0.06156 | $3.2\times 10^{-72}$ | 69.67 | 405.35 | 23.27 | 0.27823 | 1.091 | 0.999995 | 0.999450 |

*(Note: at $|\beta_m|=5.0$ the narrow peak FWHM shrinks to `69.67 as`, while sidelobes lift $P_{\min}$ from `0.00127` to `0.06156` and the single-period rms stays near `~400 as` because of pedestal wings.)*

**(c) Sideband non-overlap and exact half-harmonic collision.** For $0 < \omega_L < \Omega$, elastic teeth lie at $E_0 + \ell\hbar\Omega$, first-order gain teeth at $E_0 + \ell\hbar\Omega + \hbar\omega_L$, and first-order loss teeth at $E_0 + (\ell+1)\hbar\Omega - \hbar\omega_L$. Clean separation requires $\min(\omega_L, \Omega - \omega_L, |\omega_L - \Omega/2|) \gg \sigma_{E,0}/\hbar$. At exact degeneracy $\omega_L = \Omega/2$, gain from tooth $\ell$ and loss from tooth $\ell+1$ coalesce coherently with amplitude $A_{\ell+1/2} = -c_\ell\beta_s e^{i\omega_L\tau} + c_{\ell+1}\beta_s^* e^{-i\omega_L\tau}$. Summing over $\ell \in \mathbb{Z}$ yields the exact FREHD-type interference identity:

$$\sum_{\ell\in\mathbb{Z}} |A_{\ell+1/2}(\tau)|^2 = 2|\beta_s|^2 - 2\operatorname{Re}\!\left\{\beta_s^2\,e^{i\Omega\tau}\,M_{1,0}\right\}, \qquad M_{1,0} \equiv \sum_\ell c_\ell c_{\ell+1}^* = i\,J_1\!\bigl(4|\beta_m|\sin(2\pi d/z_T)\bigr).$$

At $\hbar\omega_L = 1.0\,\text{eV}$, $|\beta_m|=3.0$, $d/z_T = 0.01890205$, $\beta_s = 0.03 + 0.02i$, $\tau = 0.37\,\text{fs}$, both sides equal `0.003657924214608923570138` to residual **`2.51886e-68`**.

**(d) Exact post-selection filter kernel.** Passing the scattered electron through a spectral filter $W(E) \ge 0$ yields the exact bilinear response

$$P_W(\omega_L, \tau) = \int dt\,dt'\,\psi_e(t-\tau)\psi_e^*(t'-\tau)\,K_W(t-t')\,E_{\rm loc}(t;\omega_L)E_{\rm loc}^*(t';\omega_L), \qquad K_W(\Delta t) = \int \frac{dE}{2\pi\hbar}\,W(E)\,e^{iE\Delta t/\hbar}.$$

- *Unfiltered* ($W\equiv 1$): $K_W(\Delta t) = \delta(\Delta t)$ (exact density cross-correlation, but maximal ZLP shot noise).
- *Single-tooth filter* ($\sigma_W \ll \hbar\Omega$): destroys inter-sideband coherence for narrowband signals, retaining coherence only for broadband transients ($\sigma_M \lesssim 1/\Omega$).
- *Periodic comb-passband filter* $W_{\rm comb}(E) = \sum_\ell \exp[-(E - E_0 - \ell\hbar\Omega - \hbar\omega_L)^2/(2\sigma_W^2)]$: rejects all elastic comb teeth while collecting all shifted gain teeth, with exact Dirac-comb echo kernel

$$K_{W_{\rm comb}}(\Delta t) = \frac{\sqrt{2\pi}\,\sigma_W}{\hbar\Omega}\sum_{n\in\mathbb{Z}} \exp\!\left(-\frac{\sigma_W^2 n^2 T_\Omega^2}{2\hbar^2}\right) e^{i(E_0/\hbar + \omega_L)nT_\Omega}\,\delta(\Delta t - nT_\Omega).$$

**(e) Universal gate–comb trade-off, joint-signal evaluation, and withdrawal of the rev-0 working point.** Revision 0 presented $\hbar\Omega = 2.0\,\text{eV}$, $|\beta_m|=3.0$, $d/z_T = 0.01890205315$, $\sigma_{E,0} = 50\,\text{meV}$ ($\sigma_{t,0} = 6.58212\,\text{fs}$), $\hbar\omega_0 = 0.65\,\text{eV}$, $\hbar\gamma = 0.20\,\text{meV}$, $\sigma_E^{(L)} = 0.10\,\text{meV}$ (FWHM `0.235482 meV`, Voigt spectral FWHM `0.3601135677 meV`, Gaussian-eq $\sigma_{E,{\rm eq}} = 0.152926\,\text{meV}$), comb filter $\sigma_W = 0.12\,\text{eV}$, and gate intensity rms $\sigma_M = 0.25\,\text{fs}$ as a sub-fs / sub-meV working point. **Following revision-1 review, we explicitly withdraw that claim** and retain the parameter set strictly as a conditional gated-sample diagnostic, for four independent physical reasons:

1. **Physical definition and causality of $M(t)$.** An amplitude gate $M(t) = (2\pi\sigma_M^2)^{-1/4} e^{-t^2/(4\sigma_M^2)}$ with $\sigma_M = 0.25\,\text{fs}$ ($\text{FWHM}_M = 588.705\,\text{as}$) cannot precede the narrow resonance $\chi(\omega_L)$: causal filtering $E_{\rm loc}(t) = (\chi * (M E_L))(t)$ smears the duration out to the resonance lifetime $\tau_r = 3.29106\,\text{ps}$ (no sub-fs timing) and broadens the spectral response vs. $\omega_L$ to $\sigma_{E,M} = \hbar/(2\sigma_M) = 1.31642\,\text{eV}$ rms (no sub-meV resolution). To preserve the narrow $\omega_L$ lineshape alongside sub-fs timing, $M(t)$ must act *multiplicatively on* an already-established steady-state driven near-field, $E_{\rm loc}(t;\omega_L,\phi_L) = 2\operatorname{Re}[\chi(\omega_L) e^{i\phi_L - i\omega_L t}]\,M(t)$ — e.g., an extrinsic broadband ($\sigma_{E,M} = 1.31642\,\text{eV}$ rms, $\text{FWHM}_{E,M} = 3.09994\,\text{eV}$) pump pulse instantaneously quenching or switching the dipole coupling. It is therefore an assumed external sample transient, not a property of the electron comb and narrowband laser alone.
2. **Separation of instrument resolution from the assumed sample transient.** Taking $\sigma_M \to 0$ isolates the bare Talbot-compressed electron probe (with $\sigma_{t,{\rm blur}} = 1.95432\,\text{as}$, $D_1 = 0.999982$): raw FWHM `111.356 as` (unblurred `111.289 as`), FWHM above baseline `108.305 as`, peak `9.93778`, baseline `0.41221`, visibility `0.92035`, period rms `397.142 as`. Convolving with the assumed gate $|M(t)|^2$ ($\text{FWHM}_M = 588.705\,\text{as}$) yields the gain-only delay profile (incl. $n=\pm 1,\pm 2,\pm 3$ echoes): peak `2.19348`, baseline `0.42764`, visibility `0.67370`, **FWHM above baseline `625.0586892 as`** (Gaussian-eq $\sigma_{t,{\rm eq}} = 265.438\,\text{as}$), excess rms `270.369 as`, echo relative correction `6.917e-5`. The assumed gate FWHM accounts for **`94.18%`** of the `625.059 as` delay FWHM (quadrature residual $\sqrt{625.059^2 - 588.705^2} = 210.059\,\text{as}$, inflated above `111.3 as` by the comb pedestal wings).
3. **Exact Gaussian gate–comb trade-off and erasure of the $2\,\text{eV}$ comb.** For *any* comb frequency $\Omega > 0$ and *any* Gaussian gate duration $\sigma_M > 0$, writing $x = \Omega\sigma_M$, the first-harmonic spectral comb survival factor $V_E^{(1)} = \exp[-2\pi^2\sigma_{E,M}^2/(\hbar\Omega)^2] = e^{-\pi^2/(2x^2)}$ (which identically equals the $n=\pm 1$ echo envelope factor $w_M = e^{-T_\Omega^2/(8\sigma_M^2)}$) and the first-harmonic delay fringe factor $V_\tau^{(1)} = e^{-\Omega^2\sigma_M^2/2} = e^{-x^2/2}$ obey the exact AM–GM bound

$$V_E^{(1)}\,V_\tau^{(1)} = \exp\!\left(-\frac{\pi^2}{2x^2} - \frac{x^2}{2}\right) \le e^{-\pi} = 0.043213918264,$$

with equality at $x = \sqrt{\pi}$ ($V_E^{(1)} = V_\tau^{(1)} = e^{-\pi/2} = 0.207880$, so the bound does **not** drive either factor to zero and does **not** by itself rule out simultaneous sub-fs delay FWHM and sub-meV spectral FWHM — losing comb teeth primarily lowers filter acceptance and increases shot-noise dose). At $\hbar\Omega = 2.0\,\text{eV}$ and $\sigma_M = 0.25\,\text{fs}$ ($x = 0.759634$), $V_\tau^{(1)} = 0.749371$ is preserved while $V_E^{(1)} = w_M = 1.93183\times 10^{-4}$: the total gated tooth width $S_{\rm tot} = \sqrt{\sigma_{E,0}^2 + \sigma_{E,M}^2} = 1.31737\,\text{eV}$ rms (`3.10218 eV` FWHM) exceeds $\hbar\Omega/2 = 1.0\,\text{eV}$ and twice $\hbar\omega_0 = 0.65\,\text{eV}$. Consequently, the exact Poisson-summed acceptance $\eta_W = 0.1503734266$ is merely **`0.999839×`** the uniform window filling fraction $\sqrt{2\pi}\sigma_W/(\hbar\Omega) = 0.15039770$ (the $n=1$ incoherent comb modulation is only `-1.6137e-4`), the coherent gain-only energy spectrum on $[0, 2]\,\text{eV}$ at $\tau = 0$ has peak-to-valley visibility only `0.064112`, and gated **loss** teeth are equally broadened into $W_{\rm comb}$ ($\eta_{\rm loss} = 0.15036627$, ratio **`0.999952`** to gain — superseding the invalid rev-0 delta-tooth figure `4.0828e-8`). For the ungated finite-width elastic teeth ($\sigma_{E,0} = 50\,\text{meV}$), elastic leakage is **`3.43999e-6`** (`8.086×` larger than the zero-width delta-tooth estimate `4.25441e-7`). Thus $W_{\rm comb}$ acts purely as a uniform `15.04%` attenuator on the broadened gated continuum while rejecting the sharp ungated elastic teeth.
4. **Full coherent $n=0$ joint signal $P_W(\omega_L, \tau; \phi_L)$.** Evaluating the exact Gaussian–Fourier harmonic integral (retaining the finite $g_0(t-\tau_s)^2$ envelope, Talbot blur, and the physical real field with both gain and loss, normalized by `fill_frac`) gives:
   - *Fixed carrier phase $\phi_L = 0$:* Because $\omega_0\sigma_M = 0.2469\,\text{rad}$ and $\chi(\omega_0) = +i$, the real field on resonance is $2M(t)\sin(\omega_0 t)$, which vanishes at $t = 0$. At $\tau = 0$, $P_W(\omega_0, 0; 0) = 0.00127812$ vs. $0.0199354$ at $\delta = -0.10\,\text{meV}$ and $0.0199207$ at $\delta = +0.10\,\text{meV}$ — a **`93.59%` dip** (`ratio = 0.064113`) right on resonance — while the delay peak shifts to **`-348.97 as`** (`peak = 0.00353651`, `min = 0.00094933`, visibility `0.57674`; $\tau = 0$ vs. edge visibility `0.14851`). Off resonance ($\delta = +1.0\,\text{meV}$), the shift shrinks to `-11.30 as` (visibility `0.69387`). At $\phi_L = \pi/2$ ($\cos(\omega_0 t)$ on resonance), the signal peaks at $\delta = 0$ (`0.0784340`) with dispersive wings.
   - *Carrier-phase average $\langle P_W(\omega_L, \tau)\rangle_{\phi_L}$:* Averaging over random $\phi_L$ removes the gain–loss cross-term, recovering the factorized Voigt line (`0.36011 meV` FWHM) times gated delay profile (`tau=0`: `0.0398561`, edge: `0.00756349`, visibility `0.68100`; gain-only is half as large), though still `94.18%` gate-dominated and comb-erased.
- **Corrected, consistent cross-products (fixing rev-0 mixing errors; diagnostic only):**
  - *FWHM × FWHM:* $625.0586892\,\text{as}\times 0.3601135677\,\text{meV} = 2.250921146\times 10^{-4}\,\text{eV}\cdot\text{fs}$ ($1.233414533\times 10^{-4}$ of the Gaussian bound $4\ln(2)\hbar = 1.824951\,\text{eV}\cdot\text{fs}$).
  - *Gaussian-equivalent rms × rms (same `625.059 as` delay width):* $265.4379856\,\text{as}\times 0.1529261518\,\text{meV} = \mathbf{4.059240969\times 10^{-5}\,\text{eV}\cdot\text{fs}} = \mathbf{1.233414533\times 10^{-4}\,(\hbar/2)}$ (superseding rev-0's erroneous `2.1979e-5 ħ/2`, which mixed in the `111.29 as` bare comb-spike width — $5.612\times$ too small).
  - *Excess rms × Voigt Gaussian-eq rms:* $270.3689847\,\text{as}\times 0.1529261518\,\text{meV} = 4.13464884\times 10^{-5}\,\text{eV}\cdot\text{fs}$ ($1.25632748\times 10^{-4}\,(\hbar/2)$).
  - *Full periodic-pedestal rms × Voigt Gaussian-eq rms:* $397.1424752\,\text{as}\times 0.1529261518\,\text{meV} = 6.07334705\times 10^{-5}\,\text{eV}\cdot\text{fs}$ ($1.84540769\times 10^{-4}\,(\hbar/2)$; superseding rev-0's mixed-unit `4.346e-4`, which multiplied rms time by FWHM energy).
  - *Single-beam gated electron energy product:* $265.4379856\,\text{as}\times 1.316423914\,\text{eV} = 0.349429\,\text{eV}\cdot\text{fs} = 1.06175\,(\hbar/2) > \hbar/2$.
- **Periodicity caveat:** Because the comb repeats every $T_\Omega = 2.06783\,\text{fs}$, any comb delay trace is ambiguous modulo $T_\Omega$. Consequently, among our Theorem 2 results, only the exact kernels/identities (a–d), the universal AM–GM gate–comb bound, and phase-locked carrier sampling at $\omega_L = \Omega/2$ (which preserves sharp comb teeth while resolving carrier phase modulo $T_\Omega$, not a transient envelope) stand as verified mechanisms. $\square$

---

## 4. Theorem 3 — Exact $2\times 2$ Fisher Calibration and Shot-Noise Detection Budget

For Poisson counting measurements $k_j \sim \operatorname{Poisson}(N_{\rm pt}[p_{\rm sig}(\mathbf{x}_j; E_0, \tau_0) + p_{\rm bg}])$, the Fisher Information Matrix is $\mathcal{I}_{ab} = N_{\rm pt}\sum_j (\partial_a p_{\rm sig})(\partial_b p_{\rm sig})/(p_{\rm sig}+p_{\rm bg})$.

**(a) Exact continuum Fisher information for spectral and temporal calibration.**
- *Lorentzian resonance center $E_0$* with $p(\delta) = p_0/(1 + 4\delta^2/\Gamma^2)$ and uniform background $p_{\rm bg} = b\,p_0$ (derived by exact partial fractions, fixing a `SymPy 1.14.0` integration bug that returned a factor-of-2 error and wrong $b^{3/2}$ coefficient):

$$I_{\rm lor}(b) = \frac{\pi p_0}{\Gamma}\Bigl(1 - 4b - 8b^2 + 8b^{3/2}\sqrt{1+b}\Bigr), \qquad I_{\rm lor}(0) = \frac{\pi p_0}{\Gamma}.$$

Verified against 80-dps `mpmath.quad` at $b \in \{0, 0.01, 0.1, 1.0, 10.0\}$ ($\Gamma = 0.2\,\text{meV}$, $p_0=1$):

| $b = p_{\rm bg}/p_0$ | Exact closed form | 80-dps `mp.quad` | Relative error | $I_{\rm lor}(b)/I_{\rm lor}(0)$ | $I_{\rm gau}(b)/I_{\rm gau}(0)$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 15.7079632679 | 15.7079632679 | 0 | 1.000000 | 1.000000 |
| 0.01 | 15.1933688283 | 15.1933688283 | 0 | 0.967240 | 0.921109 |
| 0.1 | 12.3359345298 | 12.3359345298 | $1.4\times 10^{-81}$ | 0.785330 | 0.671432 |
| 1.0 | 4.9277215789 | 4.9277215789 | $2.4\times 10^{-80}$ | 0.313708 | 0.234853 |
| 10.0 | 0.7395079161 | 0.7395079161 | $2.3\times 10^{-77}$ | 0.047079 | 0.033548 |

- *Gaussian transient timing $\tau_0$* with $p(\tau) = p_0 e^{-(\tau-\tau_0)^2/(2\sigma_\tau^2)}$: $I_{\rm gau}(0) = \sqrt{2\pi}\,p_0/\sigma_\tau$ (`8.3554275821` at $\sigma_\tau = 0.3\,\text{fs}$).
- *Coupled chirped $2\times 2$ FIM:* for $p(\delta,\tau) = p_0\exp[-\delta^2/(2\sigma_E^2) - (\tau - \alpha_c\delta)^2/(2\sigma_\tau^2)]$ (background-free), normalizing by $2\pi\sigma_E\sigma_\tau p_0$ yields $\mathcal{I} = \begin{pmatrix}\sigma_E^{-2}+\alpha_c^2\sigma_\tau^{-2} & -\alpha_c\sigma_\tau^{-2} \\ -\alpha_c\sigma_\tau^{-2} & \sigma_\tau^{-2}\end{pmatrix}$ with $\det\mathcal{I} = (\sigma_E\sigma_\tau)^{-2}$, correlation $\rho^2 = \alpha_c^2\sigma_E^2/(\alpha_c^2\sigma_E^2 + \sigma_\tau^2)$, and joint Cramér–Rao product inflation $(1-\rho^2)^{-1/2} = \sqrt{\alpha_c^2\sigma_E^2 + \sigma_\tau^2}/\sigma_\tau$ (`SymPy` residual `0`). At $(\sigma_E,\sigma_\tau,\alpha_c) = (0.3\,\text{meV}, 0.3\,\text{fs}, 0.5\,\text{fs/meV})$: $\rho^2 = 0.2$, inflation $= \sqrt{5}/2 = 1.1180339887$.

**(b) Fair shot-noise comparison against conventional energy-filtered EEGS.** Revision 0 reported a `6,587.01×` dose advantage by comparing comb-filtered EEGS against an unfiltered total-current baseline ($N_{\min} = 6.250\times 10^{10}\,\text{e}^-$) that counted every incident electron as background as if no spectrometer were used. **That `6,587×` claim is withdrawn.** Comparing fairly against conventional energy-filtered EEGS detection of the *same* gated signal ($\text{SNR}=5$, $p_0 = 10^{-4}$, $f_{\rm gate} = 0.2$, $S_{\rm tot} = 1.31737\,\text{eV}$, $\hbar\omega_0 = 0.65\,\text{eV}$, $\sigma_{E,0} = 50\,\text{meV}$):

| Detection scheme (same gated signal) | Signal $\eta$ | Elastic bg $B$ | $N_{\min}$ ($\text{e}^-$) | Time at $10^6\,\text{e}^-/\text{s}$ | Dose vs. comb Gauss (finite $B$) |
|---|---:|---:|---:|---:|---:|
| Ideal energy-filtered EEGS ($\eta=1, B=0$) | 1.00000 | 0 | `1.2500e6` | `1.25 s` | `14.257×` less |
| Ideal EF EEGS ($\eta=1$, same finite $B_{\rm el}$) | 1.00000 | `3.4400e-6` | `1.4650e6` | `1.47 s` | `12.164×` less |
| Comb beam + notch ($|E-k\hbar\Omega|>0.25\,\text{eV}$) | 0.75000 | `5.7330e-7` | `1.7304e6` | `1.73 s` | `10.299×` less |
| Unmodulated + high-pass ($E>E_0+0.25\,\text{eV}$) | 0.61930 | `2.8665e-7` | `2.0651e6` | `2.07 s` | `8.629×` less |
| Comb beam + Gaussian comb (delta $B_{\rm el}$) | 0.15037 | `4.2544e-7` | `9.4886e6` | `9.49 s` | (`7.591×` more than ideal EF) |
| **Comb beam + Gaussian comb (finite $\sigma_{E,0}$)** | **0.15037** | **`3.4400e-6`** | **`1.7821e7`** | **`17.82 s`** | **1.000×** (`3.97 h` at `0.2 fA`) |
| Comb beam + Gaussian comb (+ gated loss as bg) | 0.15037 | `6.4473e-6` | `2.6133e7` | `26.13 s` | `1.466×` more |
| Unmodulated + single Gauss ($\sigma_W=0.12\,\text{eV}$) | 0.09071 | `3.4400e-6` | `3.9906e7` | `39.91 s` | `2.239×` more |
| Comb beam + single-tooth Gauss ($\ell=0$, $J_0^2=0.0227$) | 0.00206 | `7.8067e-8` | `1.7584e9` | `1758 s` | `98.67×` more (loses timing) |

Thus, relative to conventional energy-filtered EEGS, the narrow $\sigma_W = 0.12\,\text{eV}$ Gaussian comb filter incurs a **dose penalty** (`14.26×` vs. ideal EF, `12.16×` vs. same-$B$ EF, `8.63×` vs. unmodulated high-pass, `10.30×` vs. comb notch), because it discards `~85%` of the broadened `1.32 eV` gated continuum; it exceeds only a single narrow `0.12 eV` window (by `2.24×` unmodulated, `98.7×` single-tooth on the modulated comb). $\square$

---

## 5. Theorem 4 — Verbatim Audit of Seven Primary Sources

All published numbers and equations below were inspected directly from downloaded open-access arXiv bundles and checked symbolically (`SymPy`) and numerically (`60–80 dps` `mpmath`/Arb):

1. **`arXiv:2010.13510` (García de Abajo & Di Giulio, *ACS Photonics* 8, 945–974, 2021) — EXACT ERRATUM (line 619):**
   - Printed free-electron density-matrix propagator: $T(z,z') = (-i\gamma^2 q_0/2\pi d)\exp[(i\gamma^2 q_0/2d)(z^2 + z'^2)]$.
   - Exact unitary propagator $\rho^f = K\rho^i K^\dagger$ (with $a = \gamma^2 q_0/d$): $T_{\rm exact}(z,z') = (\gamma^2 q_0/2\pi d)\exp[(i\gamma^2 q_0/2d)(z^2 - z'^2)]$. Both the `-i` factor and the `+` sign break Hermiticity and trace conservation (for a Gaussian pure state with $s=1, a=3$: $\operatorname{Tr}\rho^f_{\rm printed} = 0.9614268818 - 0.1560181048\,i$, $|\operatorname{Tr}| = 0.9740037464 \ne 1$, whereas $T_{\rm exact}$ gives exact Hermiticity residual `0` and $\operatorname{Tr} = 1$). The accompanying sentence also swaps `eq \ref{PPINEM}` and `eq \ref{PPINEMd}`.
   - Other checks: $z_T(100\,\text{keV}, 1.5\,\text{eV}) = 158.6214\,\text{mm}$ (printed `159 mm`); $E_{\rm thres} = 5.0925\times 10^{12}\,\text{V/m}$; Coulomb estimate `14.400 meV` / `0.07842 urad`; Graf `MMnum` exact to `~1e-81`; $\max|M_1|^2 = 0.3385671392 < 0.34$ (printed `< 34%`); minor prose omission of $2\pi$ on line 417 (`v/\omega_{n0}` vs. Eq. `psicomb` `2\pi s v/\omega_{n0}`).
2. **`arXiv:2212.12457v1` (Auad et al., *Nat. Commun.* 14, 4442, 2023):**
   - Minor omission on line 480: integrand lacks the prefactor $c/(4\pi\hbar\omega)$ stated in line 477, though the final RHS $c/(8Q\hbar)$ is exact.
   - Threshold $I_{\rm thresh}(2\,\text{eV}) = \hbar\omega_0^4/(2c^2) = 5.001055484\times 10^{10}\,\text{W/m}^2$ (printed `5e10 W/m^2`); at $I = 10^8\,\text{W/m}^2$, $\mathcal{R}^{\rm EEGS}_{\rm CL}(Q=200) = 0.399916$ (`inv = 2.5005`, printed `0.4` / `2.5`) and $\mathcal{R}^{\rm EEGS}_{\rm CL}(Q=10^4) = 19.9958$ (`inv = 0.05001`, printed `20` / `0.05`); `2 pm` step at `592.6 nm` $= 7.06111\,\mu\text{eV}$; PS sphere $E_0/(194\,\mu\text{eV}) = 10784.6$ vs. printed `10541` (`2.3%`, consistent with fit/wavelength offset inside the 580–605 nm scan).
3. **`arXiv:2105.03729v2` (Henke et al., *Nature* 600, 653–658, 2021):**
   - At `1549.4 nm` (`0.800208 eV`): $h\cdot 390\,\text{MHz} = 1.612910\,\mu\text{eV}$ ($Q = 496{,}127$), $h\cdot 560\,\text{MHz} = 2.315974\,\mu\text{eV}$; the reported `3.2 ueV` feature equals `1.98399 × h\kappa` (double-peaked split linewidth); $P(g=1) = 0.884210\,\mu\text{W}$ (printed `~1 uW`).
4. **`arXiv:2305.03005v1` (Gaida et al., *Nat. Photonics* 18, 509–515, 2024):** Exact check $N = 1/(4\eta^2 g^2) = 2500.0$ at $g=0.1, \eta=0.1$.
5. **`arXiv:2405.12017v1` (Müller et al., 2024):** Coherent product-wavepacket $\psi_e E$ width is `9.44159 meV` at `200 fs` (`72.999–18.290 meV` at `25–100 fs`), which is **withdrawn** as a delay-scan resolution limit or explanation of the `11 meV` feature; the `W=1` intensity-gated chirped delay-scan width is instead set by $\sqrt{\phi_2} = 233.02\,\text{fs}$ and the feature linewidth (`>= 6.652 meV` intensity / `>= 9.407 meV` amplitude for Gaussian lines; flat across `25–100 fs`, Theorem 1(b)).
6. **`arXiv:2411.14518v1` (Baum & Ropers, 2024):** `f_gate = 625 as / 600 fs = 1.04167e-3`, `delta = 4.16667e-6`, exact `T_min = 160.0 h` (`173.611 h` with rounded `f_gate = 1e-3`, printed `~170 h`).
7. **`arXiv:2503.14678v2` (Roadmap, Secs. 6.2 & 6.5):** $\hbar/2 = 0.3291059785\,\text{eV}\cdot\text{fs}$ (printed `0.329 eV fs`); target ratio `0.0030385349`.

---

## 6. What Is Established About PC-001956, Reproducibility, and Honest Limitations

- **What is ruled out (exact obstructions proved):** (1) A single particle/pulse cannot achieve $\sigma_t\sigma_E < \hbar/2$ (Thm. 1(a)). (2) Within a stationary causal LTI model driven solely by a Gaussian sub-meV laser envelope, the *intensity envelope* cannot produce a sub-fs transient at the $2\,\text{eV}$ comb harmonic ($\tau_r\Delta E_r = \hbar$, $e^{-5\times 10^5}$ weight; Thm. 1(d)). (3) Optical chirp $\phi_2$ cannot reduce the Fourier variance of the coherent *product wavepacket* $\psi_e(t)E(t)$ below $1/(4\sigma_e^2)$ (Thm. 1(b), reclassified — this does *not* bound energy-integrated $W=1$ chirped delay scans).
- **What is *not* ruled out:** The bipartite covariance criterion $\Sigma + \frac{i\hbar}{2}\Omega_{\rm symp}\succeq 0$ imposes no lower bound on $\sigma_{t_e}\sigma_{E_p}$ (Thm. 1(c)). Likewise, the Gaussian AM–GM gate–comb trade-off ($V_E^{(1)} V_\tau^{(1)} \le e^{-\pi}$, where both factors can equal `0.207880` at $x = \sqrt{\pi}$) trades spectral comb contrast against delay-fringe visibility and raises shot-noise dose via reduced filter acceptance; it does **not** rule out simultaneous sub-fs delay FWHM and sub-meV laser-scan FWHM.
- **What is established conditionally (explicit assumptions):** We do **not** claim an unconditional sub-fs / sub-meV realization of the Roadmap's comb-plus-narrowband-laser scheme alone. *Conditionally*, assuming (i) an **external** multiplicative amplitude gate $M(t)$ ($\sigma_M = 0.25\,\text{fs}$, $\text{FWHM}_M = 588.705\,\text{as}$, requiring an external broadband source of $\sigma_{E,M} = 1.31642\,\text{eV}$ rms / $3.09994\,\text{eV}$ FWHM) acting *on* a pre-driven narrow Lorentzian mode ($\hbar\omega_0 = 0.65\,\text{eV}$, $\hbar\gamma = 0.20\,\text{meV}$, laser $\sigma_E^{(L)} = 0.10\,\text{meV}$), (ii) carrier-phase averaging $\langle P_W\rangle_{\phi_L}$ (or control, e.g., $\phi_L = \pi/2$ at $\delta = 0$, avoiding the `93.59%` dip and `-348.97 as` shift at $\phi_L = 0$), and (iii) periodicity modulo $T_\Omega = 2.06783\,\text{fs}$, a Talbot-compressed comb electron (`108.305 as` bare blurred probe above baseline) yields `625.059 as` delay FWHM (`94.18%` set by the external gate) and `0.36011 meV` Voigt spectral FWHM (consistent cross-product `4.05924e-5 eV·fs = 1.23341e-4 ħ/2`), detectable at $\text{SNR}=5$ ($p_0=10^{-4}, f_{\rm gate}=0.2$) in `1.782e7 e-` with the $\sigma_W=0.12\,\text{eV}$ Gaussian comb filter (or `1.730e6 e-` with a comb notch). Separately, phase-locked carrier sampling at $\omega_L = \Omega/2$ (Thm. 2(c)) preserves sharp comb teeth and resolves carrier phase modulo $T_\Omega$, provided $\Omega = 2\omega_L$ is locked (it does not time a non-periodic envelope transient).
- **Verification:** `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` completes in `~2 s` single-core and is byte-identical across repeated runs; `PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper` passes an unmutated baseline check and rejects `22/22` independent mutations across all four theorems.
- **What remains open:** No experimental realization (`needs_data: true`) or concrete physical implementation of the assumed sub-fs multiplicative gate (maintaining comb selectivity and respecting space-charge, nonrecoil, and laser-damage limits) is demonstrated here; extending beyond periodic combs to isolated single-spike extraction also remains open.
