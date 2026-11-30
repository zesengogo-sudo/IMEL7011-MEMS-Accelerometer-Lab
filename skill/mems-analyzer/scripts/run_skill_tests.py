"""Independent test suite for mems-analyzer skill (Basic, Changed Input, Boundary)."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent / "analyze_mems.py"


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


def main() -> None:
    results = []

    # Test 1: Basic task (Course demonstration baseline, Slide 06 & 27)
    r1 = run_cli("--m", "1e-6", "--fn-hz", "1000", "--zeta", "0.7")
    assert r1.returncode == 0
    d1 = json.loads(r1.stdout)
    assert abs(d1["static_sensitivity_um_per_g"] - 0.248405) < 1e-5
    assert abs(d1["overshoot_pct"] - 4.59879) < 1e-3
    assert abs(d1["settling_2pct_ms"] - 0.952) < 1e-2
    results.append({"case": "1_basic_baseline", "passed": True, "output": d1})

    # Test 2: Changed input (Boga et al., IEEE MEMS 2009) + independent analytical check
    r2 = run_cli("--m", "1.67e-7", "--k", "25.36", "--b", "0.0027")
    assert r2.returncode == 0
    d2 = json.loads(r2.stdout)
    zeta_th = 0.0027 / (2.0 * math.sqrt(1.67e-7 * 25.36))
    mp_th = math.exp(-math.pi * zeta_th / math.sqrt(1.0 - zeta_th**2)) * 100.0
    assert abs(d2["zeta"] - zeta_th) < 1e-9
    assert abs(d2["overshoot_pct"] - mp_th) < 1e-3
    results.append({"case": "2_changed_boga2009", "passed": True, "analytical_overshoot_pct": mp_th, "output": d2})

    # Test 3: Boundary cases (missing parameter & negative natural frequency)
    r3a = run_cli("--m", "1e-6", "--k", "25.36")  # missing --b
    r3b = run_cli("--m", "1e-6", "--fn-hz", "-100", "--zeta", "0.7")
    assert r3a.returncode == 2 and "error" in r3a.stderr
    assert r3b.returncode == 2 and "error" in r3b.stderr
    results.append({
        "case": "3_boundary_invalid_inputs",
        "passed": True,
        "missing_b_stderr": json.loads(r3a.stderr),
        "negative_fn_stderr": json.loads(r3b.stderr),
    })

    out_path = Path(__file__).resolve().parent.parent / "test_evidence.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("ALL 3 SKILL TEST CASES PASSED! Evidence saved to:", out_path)


if __name__ == "__main__":
    main()
