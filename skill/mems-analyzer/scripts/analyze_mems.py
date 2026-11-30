"""CLI tool for the mems-analyzer skill."""

from __future__ import annotations

import argparse
import json
import math
import sys
import numpy as np

G0 = 9.80665


def validate_and_convert(
    m: float | None,
    fn_hz: float | None,
    zeta: float | None,
    k: float | None,
    b: float | None,
) -> dict[str, float]:
    """Validate parameter completeness and physical bounds, returning SI dict."""
    if m is None or m <= 0:
        raise ValueError("Parameter 'm' (kg) is required and must be > 0.")

    has_modal = fn_hz is not None and zeta is not None
    has_phys = k is not None and b is not None

    if not has_modal and not has_phys:
        raise ValueError("Provide either (--fn-hz and --zeta) or (--k and --b).")

    if has_modal:
        if fn_hz <= 0:
            raise ValueError("Parameter 'fn_hz' must be > 0.")
        if zeta < 0:
            raise ValueError("Parameter 'zeta' must be >= 0.")
        wn = 2.0 * math.pi * fn_hz
        k_val = m * wn**2
        b_val = 2.0 * zeta * m * wn
        fn_val = fn_hz
        zeta_val = zeta
    else:
        if k <= 0:
            raise ValueError("Parameter 'k' (N/m) must be > 0.")
        if b < 0:
            raise ValueError("Parameter 'b' (N*s/m) must be >= 0.")
        k_val = k
        b_val = b
        wn = math.sqrt(k_val / m)
        fn_val = wn / (2.0 * math.pi)
        zeta_val = b_val / (2.0 * math.sqrt(m * k_val))

    return {
        "m_kg": float(m),
        "k_N_per_m": float(k_val),
        "b_N_s_per_m": float(b_val),
        "fn_hz": float(fn_val),
        "zeta": float(zeta_val),
    }


def analyze_model(params: dict[str, float], step_time: float = 0.005, dt: float = 1e-6, t_end: float = 0.03) -> dict:
    """Run RK4 1g step simulation and compute transient + frequency-domain metrics."""
    m = params["m_kg"]
    k = params["k_N_per_m"]
    b = params["b_N_s_per_m"]

    n_steps = int(round(t_end / dt))
    t = np.linspace(0.0, n_steps * dt, n_steps + 1)
    x = np.zeros_like(t)
    v = np.zeros_like(t)
    bm, km = b / m, k / m

    for i in range(n_steps):
        ti, xi, vi = t[i], x[i], v[i]
        a1 = G0 if ti >= step_time else 0.0
        a2 = G0 if (ti + 0.5 * dt) >= step_time else 0.0
        a4 = G0 if (ti + dt) >= step_time else 0.0

        k1x, k1v = vi, a1 - bm * vi - km * xi
        k2x, k2v = vi + 0.5 * dt * k1v, a2 - bm * (vi + 0.5 * dt * k1v) - km * (xi + 0.5 * dt * k1x)
        k3x, k3v = vi + 0.5 * dt * k2v, a2 - bm * (vi + 0.5 * dt * k2v) - km * (xi + 0.5 * dt * k2x)
        k4x, k4v = vi + dt * k3v, a4 - bm * (vi + dt * k3v) - km * (xi + dt * k3x)

        x[i + 1] = xi + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        v[i + 1] = vi + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)

    x_ss = G0 * m / k
    mask = t >= step_time
    t_post, x_post = t[mask] - step_time, x[mask]
    overshoot_pct = max(0.0, (float(np.max(x_post)) - x_ss) / x_ss * 100.0)
    outside = np.where(np.abs(x_post - x_ss) > 0.02 * x_ss)[0]
    settling_s = float(t_post[outside[-1] + 1]) if len(outside) > 0 and (outside[-1] + 1) < len(t_post) else 0.0

    f_grid = np.linspace(1.0, max(10000.0, 5.0 * params["fn_hz"]), 40000)
    s = 1j * 2.0 * math.pi * f_grid
    rel_gain = np.abs(1.0 / (s**2 + bm * s + km)) / (m / k)
    hp_idx = np.where(rel_gain <= 1.0 / math.sqrt(2.0))[0]
    err1_idx = np.where(np.abs(rel_gain - 1.0) > 0.01)[0]

    return {
        **params,
        "static_sensitivity_um_per_g": x_ss * 1e6,
        "x_ss_sim_um": float(x_post[-1] * 1e6),
        "overshoot_pct": overshoot_pct,
        "settling_2pct_ms": settling_s * 1e3,
        "bw_3db_hz": float(f_grid[hp_idx[0]]) if len(hp_idx) > 0 else None,
        "bw_1pct_hz": float(f_grid[err1_idx[0]]) if len(err1_idx) > 0 else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="MEMS Accelerometer Parameter & Response Analyzer")
    parser.add_argument("--m", type=float, help="Proof mass in kg")
    parser.add_argument("--fn-hz", type=float, dest="fn_hz", help="Natural frequency in Hz")
    parser.add_argument("--zeta", type=float, help="Damping ratio (dimensionless)")
    parser.add_argument("--k", type=float, help="Stiffness in N/m")
    parser.add_argument("--b", type=float, help="Damping coefficient in N*s/m")
    args = parser.parse_args()

    try:
        params = validate_and_convert(args.m, args.fn_hz, args.zeta, args.k, args.b)
        result = analyze_model(params)
        print(json.dumps(result, indent=2))
        return 0
    except ValueError as exc:
        print(json.dumps({"error": str(exc)}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
