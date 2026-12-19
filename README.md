# PC-014514: Seed-contamination, free-ringing GW memory, and checkerboard stability

Self-contained partial result (negative diagnostic obstruction and exact discrete stability analysis) for **PC-014514** (*Conversion of bubble-driven kinetic energy into magnetohydrodynamic turbulence*).

**Scope:** This package does **not** solve the full open problem (continuum high-$R_m$ turbulent dynamo conversion fraction and calibrated LISA GW efficiency $\varepsilon_{\mathrm{eff}}$). It proves and verifies:

1. **Theorem 1 (Seed-locking obstruction):** Exact necessary-and-sufficient criterion under which unsubtracted `peak_conv_frac` locks identically to $f_B$ at $t = 0$, pure-Ohmic Jensen lower bound, and an exact nonlinear force-free Beltrami resistive-MHD counterexample.
2. **Theorem 2 (Switch-on free-ringing GW memory & $f_B^2$ scaling):** Continuum Duhamel and exact discrete right-endpoint zero-order-hold summation-by-parts formulas proving that instantaneous turn-on of a decaying seed Maxwell stress produces a permanent non-decaying GW plateau scaling as $f_B^2 K_0^2$, closed-form Beltrami/two-mode-acoustic ratio $\overline{r}_B = \frac{4}{11}(k_c/k_0)^2 f_B^2/(1+\eta^2 k_0^2)$, and explicit 1-Lipschitz Hilbert-space bounds on $\varepsilon_{\mathrm{eff}}$.
3. **Theorem 3 (3D Rusanov + explicit diffusion SSP-RK2 stability):** Exact nonlinear checkerboard eigenmode across momentum and magnetic modes (including finite-amplitude Stage-2 amplification for $z > 2$), certified rational bounds for the old 1D-limit step ($g_{\mathrm{old}} \in (1.374233, 1.374234)$ at $N = 128$, inviscid $g_{\mathrm{old}} = 221/200$) vs repaired step ($g_{\mathrm{new}} = 109/200 = 0.545$), sharp $\mathrm{cfl} \le 1$ $L^2$ stability of the Powell-symmetrized 8-wave operator at $\bar{\mathbf{v}} = \mathbf{0}$ (arbitrary $\bar{\mathbf{B}}$, arbitrary $\nu, \eta \ge 0$), and for the unmodified conservative flux both exact $L^2$ stability on the invariant discrete-divergence-free subspace $\mathcal{V}_{\boldsymbol{\theta}} = \{\mathbf{s}\cdot\tilde{\mathbf{B}} = 0,\; \tilde\psi = 0\}$ and full 8D spectral-radius stability $\rho \le 1$ (with explicit non-normal witnesses $\|G_{\mathrm{RK2}}^{\mathrm{cons}}\|_2 > 1$ outside $\mathcal{V}_{\boldsymbol{\theta}}$).

All claims are checked against all 24 validated $128^3$ cases (504 frames), the $16^3$ comparison summary, and a 5-seed zero-velocity pure-resistive $N = 32$ control.

## Files

- `proof.md` — Full mathematical statements, proofs, numerical verification table, and honest limitations.
- `verify.py` — Pure Python standard-library verifier (no third-party packages; runs with assertions enabled under `python3 -B verify.py` or `python3 -I verify.py`).
- `verify.sh` — Isolated verification wrapper running `python3 -I verify.py`.
- `results_128.json` — Validated 24-case, 504-frame $128^3$ simulation output (251 KB).
- `scan16_summary.json` — Compact 24-case $16^3$ grid-sensitivity and free-ringing persistence summary (22 KB).
- `pure_resistive_32.json` — Supplementary 5-seed zero-velocity pure-resistive/static $N = 32$ control generated with the $k_B = 4$ seed spectrum and exact right-endpoint zero-order-hold GW propagator (14 KB).
- `log.md` — Research, audit-correction, and bug-fix log.
- `candidate.json` — Structured summary metadata for this partial result.
- `check_output.txt` — Exact stdout captured from `python3 -B verify.py`.

## Reproduce

```sh
python3 -B verify.py
# or isolated:
sh verify.sh
```

Expected exit code: `0`, ending with a JSON summary line reporting `"status": "PASS"`.

## Key limitations

- 17/24 cases in `results_128.json` hit the `v_max = 0.65` velocity cap at initialization (`K0_actual < K0_target`).
- Independent per-case RNG draws cause mild `K0_actual` variation across `f_B` within parameter groups.
- `peak_vort_frac` is not grid-converged at $128^3$ (`[2.82, 3.96]×` change from $16^3$ at `f_B = 0.1`), and effective $R_m$ is low (zero dynamo amplification).
- Theorem 3(3) separates the Powell-symmetrized 8-wave operator from the solver's unmodified conservative flux (which is $L^2$-stable on $\mathcal{V}_{\boldsymbol{\theta}}$ and spectrally stable on $\mathbb{C}^8$ for $\mathrm{cfl} \le 1$, but non-normal with $\|G_{\mathrm{RK2}}^{\mathrm{cons}}\|_2 > 1$ outside $\mathcal{V}_{\boldsymbol{\theta}}$); both assume frozen coefficients at $\bar{\mathbf{v}} = \mathbf{0}$, not arbitrary shocked nonlinear flows.
- `pure_resistive_32.json` is a supplementary numerical reference originally generated with `numpy.fft`; `verify.py` checks its consistency and bounds using pure stdlib without re-running the 3D FFT.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
