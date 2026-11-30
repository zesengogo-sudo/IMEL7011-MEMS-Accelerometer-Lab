---
name: mems-analyzer
description: Convert and validate 1-DOF MEMS accelerometer mechanical parameters (m, k, b or m, fn_hz, zeta) in SI units, and compute static sensitivity, step transient metrics (overshoot, 2% settling time), and frequency-domain bandwidth (-3 dB and 1% amplitude error).
---

# MEMS Mechanical Parameter & Response Analyzer

## Purpose and Interface
Use this skill when designing, verifying, or comparing a linear second-order MEMS accelerometer mechanical model:
$$m\ddot{x} + b\dot{x} + kx = m a(t)$$

### Required Inputs (choose one complete parameter set, all in SI units)
- **Set A (Modal form):** `m` (kg, $>0$), `fn_hz` (Hz, $>0$), `zeta` (dimensionless, $\ge 0$)
- **Set B (Physical form):** `m` (kg, $>0$), `k` (N/m, $>0$), `b` (N·s/m, $\ge 0$)
- Optional: `step_time` (s, default `0.005`), `dt` (s, default `1e-6`), `t_end` (s, default `0.03`)

### Expected Outputs (JSON)
- Consistent parameter set: `m_kg`, `k_N_per_m`, `b_N_s_per_m`, `fn_hz`, `zeta`
- Static & bandwidth metrics: `static_sensitivity_um_per_g`, `bw_3db_hz`, `bw_1pct_hz`
- Step metrics (1g step at `step_time`, RK4 fixed-step `dt`): `x_ss_um`, `overshoot_pct`, `settling_2pct_ms`

## Technical Workflow
1. **Validate inputs**: Reject missing parameters, ambiguous mixed sets without consistency, or non-physical values (`m <= 0`, `k <= 0`, `fn_hz <= 0`, `b < 0`, `zeta < 0`).
2. **Convert parameters**:
   - From Set A: $\omega_n = 2\pi f_n$, $k = m\omega_n^2$, $b = 2\zeta m\omega_n$.
   - From Set B: $\omega_n = \sqrt{k/m}$, $f_n = \omega_n / (2\pi)$, $\zeta = b / (2\sqrt{mk})$.
3. **Simulate 1g step response** using fixed-step RK4 (`ode4`, default `dt = 1e-6 s`) starting from zero initial conditions, with $a(t) = g_0 = 9.80665\text{ m/s}^2$ for $t \ge t_{\text{step}}$.
4. **Extract transient & frequency metrics**:
   - Steady-state displacement: $x_{ss} = g_0 m / k$.
   - Overshoot (%): $\max(0, (x_{\text{peak}} - x_{ss}) / x_{ss} \times 100)$.
   - 2% settling time: elapsed time from `step_time` until $|x(t) - x_{ss}| \le 0.02 x_{ss}$ holds permanently.
   - Bandwidths: evaluate $|H(j\omega)| / (m/k)$ to find $-3\text{ dB}$ ($1/\sqrt{2}$) half-power bandwidth and $1\%$ amplitude-error bandwidth.

## Execution
```bash
python scripts/analyze_mems.py --m 1e-6 --fn-hz 1000 --zeta 0.7
python scripts/analyze_mems.py --m 1.67e-7 --k 25.36 --b 0.0027
```

## Verification and Limits
- **Cross-check**: Compare simulated overshoot against analytical $M_p = \exp(-\pi\zeta/\sqrt{1-\zeta^2})\times 100\%$ (for $0 < \zeta < 1$) and simulated $x_{ss}$ against $g_0 m / k$.
- **Scope limits**: Models a linear 1-DOF mechanical element only. Does not model mechanical stops, squeeze-film nonlinearity, electrostatic spring softening, or capacitive/voltage readout electronics.
