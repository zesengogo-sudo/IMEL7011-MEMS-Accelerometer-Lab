"""Dual-realization second-order MEMS accelerometer simulator & figure generator.

Mirrors the Simulink R2024b setup (fixed-step ode4, dt = 1e-6 s) by running
two independent continuous-state realizations side by side:
  1. Transfer Fcn realization: scipy.signal.tf2ss([1], [1, b/m, k/m]) + RK4
  2. Two-Integrator ODE realization: xddot = a - (b/m)*xdot - (k/m)*x + RK4

Evaluates both the course baseline (Slide 06) and the literature capacitive
MEMS accelerometer (Boga et al., IEEE MEMS 2009, Table 2).
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy import signal
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Polygon

G0 = 9.80665  # m/s^2


def rk4_two_integrator(
    a_func,
    m: float,
    b: float,
    k: float,
    t_end: float,
    dt: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Branch 2: Two-integrator ODE realization integrated with fixed-step RK4."""
    n_steps = int(round(t_end / dt))
    t = np.linspace(0.0, n_steps * dt, n_steps + 1)
    x = np.zeros_like(t)
    v = np.zeros_like(t)

    bm = b / m
    km = k / m

    for i in range(n_steps):
        ti, xi, vi = t[i], x[i], v[i]
        a1 = a_func(ti)
        a2 = a_func(ti + 0.5 * dt)
        a4 = a_func(ti + dt)

        k1_x, k1_v = vi, a1 - bm * vi - km * xi
        k2_x = vi + 0.5 * dt * k1_v
        k2_v = a2 - bm * (vi + 0.5 * dt * k1_v) - km * (xi + 0.5 * dt * k1_x)
        k3_x = vi + 0.5 * dt * k2_v
        k3_v = a2 - bm * (vi + 0.5 * dt * k2_v) - km * (xi + 0.5 * dt * k2_x)
        k4_x = vi + dt * k3_v
        k4_v = a4 - bm * (vi + dt * k3_v) - km * (xi + dt * k3_x)

        x[i + 1] = xi + (dt / 6.0) * (k1_x + 2.0 * k2_x + 2.0 * k3_x + k4_x)
        v[i + 1] = vi + (dt / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)

    return t, x, v


def rk4_transfer_fcn(
    a_func,
    m: float,
    b: float,
    k: float,
    t_end: float,
    dt: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray]:
    """Branch 1: Transfer Fcn realization converted to state-space (tf2ss) + RK4."""
    A, B, C, D = signal.tf2ss([1.0], [1.0, b / m, k / m])
    n_steps = int(round(t_end / dt))
    t = np.linspace(0.0, n_steps * dt, n_steps + 1)
    y = np.zeros_like(t)
    state = np.zeros(2, dtype=float)
    b_vec = B[:, 0]
    c_vec = C[0, :]
    d_val = float(D[0, 0])

    for i in range(n_steps):
        ti = t[i]
        u1 = a_func(ti)
        u2 = a_func(ti + 0.5 * dt)
        u4 = a_func(ti + dt)

        y[i] = float(c_vec @ state) + d_val * u1

        k1 = A @ state + b_vec * u1
        k2 = A @ (state + 0.5 * dt * k1) + b_vec * u2
        k3 = A @ (state + 0.5 * dt * k2) + b_vec * u2
        k4 = A @ (state + dt * k3) + b_vec * u4
        state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    y[n_steps] = float(c_vec @ state) + d_val * a_func(t[n_steps])
    return t, y


def step_metrics(t: np.ndarray, x: np.ndarray, step_time: float, x_ss_theory: float) -> dict:
    """Compute steady-state value, overshoot (%), and 2% settling time from step_time."""
    mask = t >= step_time
    t_post = t[mask] - step_time
    x_post = x[mask]

    x_final = float(x_post[-1])
    x_peak = float(np.max(x_post))
    overshoot_pct = max(0.0, (x_peak - x_ss_theory) / x_ss_theory * 100.0)

    band = 0.02 * x_ss_theory
    outside = np.where(np.abs(x_post - x_ss_theory) > band)[0]
    settling_s = float(t_post[outside[-1] + 1]) if len(outside) > 0 and (outside[-1] + 1) < len(t_post) else 0.0

    return {
        "x_ss_um": x_final * 1e6,
        "x_ss_theory_um": x_ss_theory * 1e6,
        "overshoot_pct": overshoot_pct,
        "settling_ms": settling_s * 1e3,
    }


def analytic_bode(freqs_hz: np.ndarray, m: float, b: float, k: float) -> tuple[np.ndarray, np.ndarray]:
    """Return relative gain (|H(jw)| / H(0)) and phase (deg) for X(s)/A(s)."""
    w = 2.0 * np.pi * freqs_hz
    s = 1j * w
    h = 1.0 / (s**2 + (b / m) * s + (k / m))
    h0 = m / k
    rel_gain = np.abs(h) / h0
    phase_deg = np.rad2deg(np.angle(h))
    return rel_gain, phase_deg


def measure_sine_steady_state(
    m: float, b: float, k: float, freq_hz: float, dt: float = 1e-6
) -> dict:
    """Run dual-branch sine simulation and extract relative gain, phase, and last-3-cycle waveform."""
    period = 1.0 / freq_hz
    t_end = max(0.05, 20.0 * period)
    w = 2.0 * np.pi * freq_hz
    amp_a = G0

    t, x_ode, _ = rk4_two_integrator(lambda ti: amp_a * np.sin(w * ti), m, b, k, t_end=t_end, dt=dt)
    _, x_tf = rk4_transfer_fcn(lambda ti: amp_a * np.sin(w * ti), m, b, k, t_end=t_end, dt=dt)
    max_diff = float(np.max(np.abs(x_tf - x_ode)))

    t_start_window = t_end - 3.0 * period
    idx = t >= t_start_window
    tw = t[idx]
    xw = x_ode[idx]
    aw = amp_a * np.sin(w * tw)

    basis = np.column_stack([np.sin(w * tw), np.cos(w * tw), np.ones_like(tw)])
    coeffs, _, _, _ = np.linalg.lstsq(basis, xw, rcond=None)
    c1, c2, _ = coeffs

    amp_x = float(np.hypot(c1, c2))
    phase_rad = float(np.arctan2(c2, c1))
    if phase_rad > 0:
        phase_rad -= 2.0 * np.pi

    x_static = amp_a * m / k
    rel_gain = amp_x / x_static
    return {
        "rel_gain": rel_gain,
        "phase_deg": float(np.rad2deg(phase_rad)),
        "amp_x_um": amp_x * 1e6,
        "max_tf_ode_diff_m": max_diff,
        "tw_ms": (tw - tw[0]) * 1e3,
        "aw_g": aw / G0,
        "xw_um": xw * 1e6,
    }


def draw_model_architecture(out_path: Path, fn_lit: float, zeta_lit: float) -> None:
    """Draw a clean engineering block diagram matching Simulink Slide 23."""
    fig, ax = plt.subplots(figsize=(12, 6.2))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 6.5)
    ax.axis("off")

    def box(x, y, w, h, text, fc="#f8fafc", ec="#1e293b", fontsize=9):
        rect = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.06",
                              facecolor=fc, edgecolor=ec, linewidth=1.3)
        ax.add_patch(rect)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize, color="#0f172a")

    def gain_tri(x, y, w, h, text, direction="right"):
        if direction == "right":
            pts = [(x, y), (x, y + h), (x + w, y + h / 2)]
            tx = x + w * 0.36
        else:
            pts = [(x + w, y), (x + w, y + h), (x, y + h / 2)]
            tx = x + w * 0.64
        tri = Polygon(pts, closed=True, facecolor="#eff6ff", edgecolor="#1d4ed8", linewidth=1.3)
        ax.add_patch(tri)
        ax.text(tx, y + h / 2, text, ha="center", va="center", fontsize=8.5, color="#1e3a8a")

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color="#334155", lw=1.2, shrinkA=0, shrinkB=0))

    # Header note
    ax.text(0.2, 6.2,
            f"Boga et al. (IEEE MEMS 2009, Table 2) | m = 0.167 mg | k = 25.36 N/m | b = 0.0027 N·s/m "
            f"(fn = {fn_lit:.2f} Hz, zeta = {zeta_lit:.4f})",
            fontsize=9.5, fontweight="bold", color="#0f172a")
    ax.text(0.2, 5.9,
            "Solver: Fixed-step ode4 (RK4), dt = 1e-6 s | Dual equivalent implementations: Transfer Fcn vs. Two-Integrator ODE",
            fontsize=8.5, color="#475569")

    # Inputs & Switch
    box(0.3, 4.7, 1.3, 0.65, "Sine Wave\n1g sin(2πft)", fc="#fefce8", ec="#a16207")
    box(0.3, 3.8, 1.3, 0.55, "Constant\ninput_mode", fc="#fefce8", ec="#a16207")
    box(0.3, 2.8, 1.3, 0.65, "Step (1g)\nt_step=5 ms", fc="#fefce8", ec="#a16207")
    box(2.1, 3.1, 0.7, 2.0, "Switch\n>= 0.5", fc="#f1f5f9", ec="#334155")

    arrow(1.6, 5.02, 2.1, 4.75)
    arrow(1.6, 4.08, 2.1, 4.08)
    arrow(1.6, 3.12, 2.1, 3.45)

    # Bus line from Switch
    ax.plot([2.8, 3.6], [4.1, 4.1], color="#334155", lw=1.2)
    ax.text(3.2, 4.25, "a [m/s²]", ha="center", fontsize=8.5, color="#0f172a")
    ax.plot([3.6, 3.6], [3.05, 5.0], color="#334155", lw=1.2)
    ax.scatter([3.6], [4.1], color="#334155", s=16, zorder=5)

    # Input Log
    box(3.9, 3.6, 1.35, 0.5, "To Workspace\nout.a_mps2", fc="#f0fdf4", ec="#15803d", fontsize=8)
    arrow(3.6, 3.85, 3.9, 3.85)

    # Branch 1: Transfer Function
    box(4.4, 4.65, 2.3, 0.8, "Transfer Fcn\n1 / (s² + (b/m)s + k/m)", fc="#eef2ff", ec="#3730a3", fontsize=9)
    arrow(3.6, 5.0, 4.4, 5.0)
    ax.plot([6.7, 7.6], [5.05, 5.05], color="#334155", lw=1.2)
    ax.text(7.15, 5.2, "x_TF [m]", ha="center", fontsize=8.5)
    ax.scatter([7.6], [5.05], color="#334155", s=16, zorder=5)

    box(8.1, 5.2, 1.45, 0.5, "To Workspace\nout.x_tf_m", fc="#f0fdf4", ec="#15803d", fontsize=8)
    ax.plot([7.6, 7.6], [4.45, 5.45], color="#334155", lw=1.2)
    arrow(7.6, 5.45, 8.1, 5.45)

    gain_tri(8.1, 4.2, 0.9, 0.55, "1e6", "right")
    arrow(7.6, 4.47, 8.1, 4.47)

    # Branch 2: Two-Integrator ODE (a enters top '+' port)
    sum_c = Circle((4.55, 2.4), 0.28, facecolor="#fff7ed", edgecolor="#c2410c", linewidth=1.3)
    ax.add_patch(sum_c)
    ax.text(4.55, 2.55, "+", ha="center", va="center", fontsize=9, fontweight="bold")
    ax.text(4.38, 2.38, "−", ha="center", va="center", fontsize=9, fontweight="bold")
    ax.text(4.55, 2.22, "−", ha="center", va="center", fontsize=9, fontweight="bold")
    ax.plot([3.6, 4.55], [3.05, 3.05], color="#334155", lw=1.2)
    arrow(4.55, 3.05, 4.55, 2.68)

    box(5.4, 2.1, 0.8, 0.6, "1 / s\nVelocity", fc="#eef2ff", ec="#3730a3", fontsize=8.5)
    box(6.8, 2.1, 0.8, 0.6, "1 / s\nDisp.", fc="#eef2ff", ec="#3730a3", fontsize=8.5)
    arrow(4.83, 2.4, 5.4, 2.4)
    ax.text(5.12, 2.55, "ẍ", ha="center", fontsize=9)
    arrow(6.2, 2.4, 6.8, 2.4)
    ax.text(6.5, 2.55, "ẋ", ha="center", fontsize=9)

    # Feedback Gains
    gain_tri(5.35, 1.15, 0.95, 0.5, "b/m", "left")
    ax.plot([6.5, 6.5], [1.4, 2.4], color="#334155", lw=1.2)
    ax.scatter([6.5], [2.4], color="#334155", s=16, zorder=5)
    arrow(6.5, 1.4, 6.3, 1.4)
    ax.plot([5.35, 4.1], [1.4, 1.4], color="#334155", lw=1.2)
    ax.plot([4.1, 4.1], [1.4, 2.38], color="#334155", lw=1.2)
    arrow(4.1, 2.38, 4.27, 2.38)

    gain_tri(5.95, 0.35, 0.95, 0.5, "k/m", "left")
    ax.plot([7.85, 7.85], [0.6, 2.4], color="#334155", lw=1.2)
    ax.plot([7.6, 7.85], [2.4, 2.4], color="#334155", lw=1.2)
    ax.scatter([7.85], [2.4], color="#334155", s=16, zorder=5)
    arrow(7.85, 0.6, 6.9, 0.6)
    ax.plot([5.95, 4.55], [0.6, 0.6], color="#334155", lw=1.2)
    arrow(4.55, 0.6, 4.55, 2.12)

    # Branch 2 outputs
    ax.text(7.9, 2.55, "x_ODE [m]", ha="left", fontsize=8.5)
    ax.plot([7.85, 7.85], [1.9, 3.45], color="#334155", lw=1.2)
    gain_tri(8.1, 3.18, 0.9, 0.55, "1e6", "right")
    arrow(7.85, 3.45, 8.1, 3.45)

    box(8.1, 1.65, 1.45, 0.5, "To Workspace\nout.x_ode_m", fc="#f0fdf4", ec="#15803d", fontsize=8)
    arrow(7.85, 1.9, 8.1, 1.9)

    # Mux & Scope
    mux = FancyBboxPatch((9.8, 3.25), 0.16, 1.45, boxstyle="square,pad=0", facecolor="#0f172a", edgecolor="#0f172a")
    ax.add_patch(mux)
    ax.text(9.88, 3.0, "Mux", ha="center", fontsize=8.5)
    arrow(9.0, 4.47, 9.8, 4.47)
    arrow(9.0, 3.45, 9.8, 3.45)

    box(10.45, 3.65, 1.2, 0.65, "Scope\nx [um]", fc="#fdf2f8", ec="#9d174d", fontsize=9)
    arrow(9.96, 3.97, 10.45, 3.97)

    plt.tight_layout()
    plt.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close()


def main() -> None:
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 9,
        "grid.alpha": 0.3,
    })

    out_dir = Path(__file__).resolve().parent.parent / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Baseline demonstration parameters (Slide 06)
    m_base = 1e-6
    fn_base = 1000.0
    zeta_base = 0.7
    wn_base = 2.0 * np.pi * fn_base
    k_base = m_base * wn_base**2
    b_base = 2.0 * zeta_base * m_base * wn_base

    # 2. Literature capacitive MEMS accelerometer (Boga et al., IEEE MEMS 2009, Table 2)
    m_lit = 1.67e-7
    k_lit = 25.36
    b_lit = 0.0027
    wn_lit = np.sqrt(k_lit / m_lit)
    fn_lit = wn_lit / (2.0 * np.pi)
    zeta_lit = b_lit / (2.0 * np.sqrt(m_lit * k_lit))

    # Draw Figure 0: System Architecture Schematic
    draw_model_architecture(out_dir / "fig0_model_architecture.png", fn_lit, zeta_lit)

    # Run 1g Step Response on BOTH realizations
    step_time = 0.005
    t_step_end = 0.03
    step_fn = lambda ti: G0 if ti >= step_time else 0.0

    t_b, x_b_ode, _ = rk4_two_integrator(step_fn, m_base, b_base, k_base, t_step_end)
    _, x_b_tf = rk4_transfer_fcn(step_fn, m_base, b_base, k_base, t_step_end)
    base_tf_ode_diff = float(np.max(np.abs(x_b_tf - x_b_ode)))

    t_l, x_l_ode, _ = rk4_two_integrator(step_fn, m_lit, b_lit, k_lit, t_step_end)
    _, x_l_tf = rk4_transfer_fcn(step_fn, m_lit, b_lit, k_lit, t_step_end)
    lit_tf_ode_diff = float(np.max(np.abs(x_l_tf - x_l_ode)))

    metrics_base = step_metrics(t_b, x_b_ode, step_time, G0 * m_base / k_base)
    metrics_lit = step_metrics(t_l, x_l_ode, step_time, G0 * m_lit / k_lit)

    # Sine validation for literature device
    test_freqs = [100.0, 500.0, 1000.0, round(fn_lit, 2), 5000.0]
    sine_results = []
    waveform_cache = {}
    for f in test_freqs:
        sim_res = measure_sine_steady_state(m_lit, b_lit, k_lit, f)
        g_th, p_th = analytic_bode(np.array([f]), m_lit, b_lit, k_lit)
        sine_results.append({
            "freq_hz": f,
            "gain_theory": float(g_th[0]),
            "gain_sim": sim_res["rel_gain"],
            "phase_theory_deg": float(p_th[0]),
            "phase_sim_deg": sim_res["phase_deg"],
            "amp_x_um": sim_res["amp_x_um"],
            "max_tf_ode_diff_m": sim_res["max_tf_ode_diff_m"],
        })
        if f in (100.0, round(fn_lit, 2), 5000.0):
            waveform_cache[f] = sim_res

    # Half-power (-3 dB) & 1% amplitude bandwidth
    f_grid = np.linspace(1.0, 10000.0, 40000)
    g_grid, _ = analytic_bode(f_grid, m_lit, b_lit, k_lit)
    bw_3db_hz = float(f_grid[np.where(g_grid <= 1.0 / np.sqrt(2.0))[0][0]])
    bw_1pct_hz = float(f_grid[np.where(np.abs(g_grid - 1.0) > 0.01)[0][0]])

    summary = {
        "baseline": {
            "m_kg": m_base, "fn_hz": fn_base, "zeta": zeta_base,
            "k_N_per_m": k_base, "b_N_s_per_m": b_base,
            "max_tf_ode_diff_m": base_tf_ode_diff,
            **metrics_base,
        },
        "literature_boga_2009": {
            "m_kg": m_lit, "k_N_per_m": k_lit, "b_N_s_per_m": b_lit,
            "fn_hz": float(fn_lit), "zeta": float(zeta_lit),
            "bw_3db_hz": bw_3db_hz, "bw_1pct_hz": bw_1pct_hz,
            "max_tf_ode_diff_m": lit_tf_ode_diff,
            **metrics_lit,
            "sine_validation": sine_results,
        },
    }
    (out_dir.parent / "python" / "verification_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))

    # --- Plot 1: Dual-branch overlap + Literature vs Baseline ---
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.2))
    idx_zoom = t_l <= 0.012
    ax1.plot(t_l[idx_zoom] * 1e3, x_l_tf[idx_zoom] * 1e6, color="#2563eb", lw=2.4, label="Transfer Fcn (x_TF)")
    ax1.plot(t_l[idx_zoom] * 1e3, x_l_ode[idx_zoom] * 1e6, "--", color="#f97316", lw=1.8, label="Two-Integrator ODE (x_ODE)")
    ax1.axhline(metrics_lit["x_ss_theory_um"], color="gray", ls=":", lw=1.2, label=f"Steady-state = {metrics_lit['x_ss_theory_um']:.6f} um")
    ax1.set_ylabel("Displacement x (um)")
    ax1.set_title(f"Boga (2009) 1g Step: Transfer Fcn vs. Two-Integrator ODE (max diff = {lit_tf_ode_diff:.2e} m)")
    ax1.grid(True)
    ax1.legend(loc="lower right")

    ax2.plot(t_l[idx_zoom] * 1e3, x_l_ode[idx_zoom] * 1e6, color="#2563eb", lw=2.0,
             label=f"Literature (Boga 2009): fn={fn_lit:.1f} Hz, zeta={zeta_lit:.3f}")
    ax2.plot(t_b[idx_zoom] * 1e3, x_b_ode[idx_zoom] * 1e6, "--", color="#dc2626", lw=1.8,
             label=f"Course Baseline: fn={fn_base:.0f} Hz, zeta={zeta_base:.2f}")
    ax2.set_xlabel("Time (ms)")
    ax2.set_ylabel("Displacement x (um)")
    ax2.set_title("1g Step Response Comparison: Literature Device vs. Course Baseline")
    ax2.grid(True)
    ax2.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig(out_dir / "fig1_step_response_comparison.png", dpi=220)
    plt.close()

    # --- Plot 2: Damping comparison (Step) ---
    plt.figure(figsize=(8.2, 4.4))
    for z_val, col, ls in [(0.1, "#dc2626", "-"), (zeta_lit, "#2563eb", "-"), (1.5, "#16a34a", "--")]:
        b_z = 2.0 * z_val * np.sqrt(m_lit * k_lit)
        t_z, x_z, _ = rk4_two_integrator(step_fn, m_lit, b_z, k_lit, 0.015)
        lbl = f"zeta = {z_val:.3f} (Boga 2009 nominal)" if abs(z_val - zeta_lit) < 1e-6 else f"zeta = {z_val:.1f}"
        plt.plot(t_z * 1e3, x_z * 1e6, ls, color=col, label=lbl, lw=1.9)
    plt.xlabel("Time (ms)")
    plt.ylabel("Relative Displacement x (um)")
    plt.title("Damping Comparison: 1g Step Response (Fixed m = 0.167 mg, k = 25.36 N/m)")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_dir / "fig2_damping_comparison_step.png", dpi=220)
    plt.close()

    # --- Plot 3: Damping comparison (Bode Magnitude) ---
    f_bode = np.logspace(1, 4.2, 600)
    plt.figure(figsize=(8.2, 4.4))
    for z_val, col, ls in [(0.1, "#dc2626", "-"), (zeta_lit, "#2563eb", "-"), (1.5, "#16a34a", "--")]:
        b_z = 2.0 * z_val * np.sqrt(m_lit * k_lit)
        g_z, _ = analytic_bode(f_bode, m_lit, b_z, k_lit)
        lbl = f"zeta = {z_val:.3f} (Boga 2009 nominal)" if abs(z_val - zeta_lit) < 1e-6 else f"zeta = {z_val:.1f}"
        plt.semilogx(f_bode, 20.0 * np.log10(g_z), ls, color=col, label=lbl, lw=1.9)
    plt.axhline(-3.0103, color="gray", linestyle=":", label="-3 dB half-power")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Relative Magnitude (dB)")
    plt.title("Damping Comparison: Analytical Frequency Response (Boga 2009)")
    plt.grid(True, which="both")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_dir / "fig3_damping_comparison_bode.png", dpi=220)
    plt.close()

    # --- Plot 4: Last-3-Cycles Sinusoidal Waveforms (100 Hz, fn, 5000 Hz) ---
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 7.2))
    x_stat_um = G0 * m_lit / k_lit * 1e6
    for ax, f in zip(axes, [100.0, round(fn_lit, 2), 5000.0]):
        w_res = waveform_cache[f]
        ax.plot(w_res["tw_ms"], w_res["aw_g"], "--", color="#94a3b8", lw=1.4, label="Input a(t) [g]")
        ax.plot(w_res["tw_ms"], w_res["xw_um"] / x_stat_um, color="#2563eb", lw=2.0,
                label="Normalized Output x(t) / x_static")
        ax.set_ylabel("Normalized Amp.")
        ax.set_title(
            f"{f:.2f} Hz (Last 3 Cycles) | Gain = {w_res['rel_gain']:.5f}, "
            f"Phase = {w_res['phase_deg']:.3f} deg, Amp = {w_res['amp_x_um']*1e3:.2f} nm",
            fontsize=10,
        )
        ax.grid(True)
        ax.legend(loc="upper right")
    axes[-1].set_xlabel("Relative Window Time (ms)")
    plt.tight_layout()
    plt.savefig(out_dir / "fig4_sine_waveforms.png", dpi=220)
    plt.close()

    # --- Plot 5: Bode Magnitude & Phase Validation ---
    g_th_curve, p_th_curve = analytic_bode(f_bode, m_lit, b_lit, k_lit)
    f_pts = [r["freq_hz"] for r in sine_results]
    g_pts = [20.0 * np.log10(r["gain_sim"]) for r in sine_results]
    p_pts = [r["phase_sim_deg"] for r in sine_results]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.0), sharex=True)
    ax1.semilogx(f_bode, 20.0 * np.log10(g_th_curve), color="#2563eb", lw=2.0, label="Analytical Model")
    ax1.scatter(f_pts, g_pts, color="#dc2626", s=45, zorder=5, label="Time-Domain RK4 Sine Runs")
    ax1.axhline(-3.0103, color="gray", ls=":", lw=1.1, label=f"-3 dB BW = {bw_3db_hz:.2f} Hz")
    ax1.set_ylabel("Relative Gain (dB)")
    ax1.set_title("Bode Validation: Analytical Transfer Function vs. Time-Domain Simulation (Boga 2009)")
    ax1.grid(True, which="both")
    ax1.legend()

    ax2.semilogx(f_bode, p_th_curve, color="#2563eb", lw=2.0, label="Analytical Model")
    ax2.scatter(f_pts, p_pts, color="#dc2626", s=45, zorder=5, label="Time-Domain RK4 Sine Runs")
    ax2.axvline(fn_lit, color="gray", ls=":", lw=1.1, label=f"fn = {fn_lit:.2f} Hz (-90 deg)")
    ax2.set_xlabel("Frequency (Hz)")
    ax2.set_ylabel("Phase (deg)")
    ax2.grid(True, which="both")
    ax2.legend()

    plt.tight_layout()
    plt.savefig(out_dir / "fig5_bode_validation.png", dpi=220)
    plt.close()


if __name__ == "__main__":
    main()
