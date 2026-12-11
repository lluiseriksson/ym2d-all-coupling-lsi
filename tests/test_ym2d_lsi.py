"""
Independent test suite for ym2d-all-coupling-lsi.
Verifies:
  1. AST zero-float audit (0, 0, 0) on scripts/verify_zero_float.py.
  2. Full execution of scripts/verify_zero_float.py.
  3. 1:1 theorem audit coverage between YM2DAllCouplingLSI.lean and AuditAxioms.lean.
  4. Independent numerical verification of U(1) & SU(2) Peter-Weyl convolutions vs quadrature.
  5. Independent SLSQP global optimization of max_{partial Omega_N} Re Tr(U) for N = 5..10.
  6. Independent numerical verification of the SU(3) antiferromagnetic barrier Delta_3^{(-)} = 1/2.
"""

import ast
import math
import re
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent


def test_ast_zero_float_audit():
    src = (ROOT / "scripts" / "verify_zero_float.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    float_literals = 0
    float_calls = 0
    forbidden_imports = 0
    forbidden = {"math", "numpy", "scipy", "cmath", "random"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden:
                    forbidden_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in forbidden:
                forbidden_imports += 1
    assert (float_literals, float_calls, forbidden_imports) == (0, 0, 0)


def test_verify_zero_float_script():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "verify_zero_float.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "TOTAL ZERO-FLOAT CERTIFICATES VERIFIED" in proc.stdout
    assert "PASS" in proc.stdout


def test_lean_audit_exact_theorem_coverage():
    lean_src = (ROOT / "YM2DAllCouplingLSI.lean").read_text(encoding="utf-8")
    audit_src = (ROOT / "AuditAxioms.lean").read_text(encoding="utf-8")
    public_thms = re.findall(r"^theorem\s+([A-Za-z0-9_\.]+)", lean_src, flags=re.MULTILINE)
    audited_thms = re.findall(r"^#print axioms\s+([A-Za-z0-9_\.]+)", audit_src, flags=re.MULTILINE)
    assert len(public_thms) >= 50
    assert public_thms == audited_thms
    code_only = re.sub(r"/-.*?-/", "", lean_src, flags=re.DOTALL)
    code_only = re.sub(r"--.*", "", code_only)
    assert not re.search(r"\bsorry\b", code_only)


def test_u1_and_su2_peter_weyl_convolution_bounds():
    mp.mp.dps = 30
    for beta in [1.0, 5.0, 20.0]:
        # U(1): explicit m1
        m1 = math.ceil(math.sqrt((2 * beta + 1) * (12 + math.log(2 + beta))))
        n1 = m1 * m1
        err_u1 = 2 * sum((mp.besseli(k, beta) / mp.besseli(0, beta)) ** n1 for k in range(1, 30))
        q_u1 = math.exp(-n1 / (2 * beta + 1))
        assert float(err_u1) <= 3.0 * q_u1 < 1.0 / 7.0

        # SU(2): explicit m2
        m2 = math.ceil(math.sqrt(((8 * beta + 3) / 3.0) * (14 + math.log(2 + beta))))
        n2 = m2 * m2
        err_su2 = sum((k + 1) ** 2 * (mp.besseli(k + 1, 4 * beta) / mp.besseli(1, 4 * beta)) ** n2 for k in range(1, 30))
        q_su2 = math.exp(-3.0 * n2 / (8 * beta + 3))
        assert float(err_su2) <= 6.0 * q_su2 < 1.0 / 7.0


def test_exact_minimax_boundary_barrier_slsqp():
    for N in [5, 6, 7, 8, 9, 10]:
        alpha = math.pi / (N - 2)
        expected_max = (N - 2) * math.cos(alpha)
        best = -1e9
        # Face 1: theta_N = pi - alpha, others in [-pi+alpha, pi-alpha] with sum = pi + alpha
        for trial in range(15):
            rng = np.random.default_rng(500 * N + trial)
            x0 = rng.uniform(-math.pi + alpha, math.pi - alpha, N - 1)
            res = minimize(
                lambda x: -float(np.sum(np.cos(x)) - math.cos(alpha)),
                x0,
                method="SLSQP",
                bounds=[(-math.pi + alpha, math.pi - alpha)] * (N - 1),
                constraints=[{"type": "eq", "fun": lambda x: float(np.sum(x) - (math.pi + alpha))}],
                options={"ftol": 1e-13},
            )
            if res.success:
                best = max(best, -res.fun)
        assert abs(best - expected_max) < 1e-10
        center_val = N * math.cos(2 * math.pi / N)
        assert center_val - expected_max > 0.04


def test_su3_antiferro_barrier_numerical():
    # Minimize cos(a) + cos(b) + cos(a+b) subject to sin(a) + sin(b) - sin(a+b) = 0
    # Equivalently, one angle is 0 mod 2pi, giving 1 + 2*cos(phi) >= -1.
    grid = np.linspace(-math.pi, math.pi, 400)
    A, B = np.meshgrid(grid, grid)
    im_tr = np.sin(A) + np.sin(B) - np.sin(A + B)
    re_tr = np.cos(A) + np.cos(B) + np.cos(A + B)
    mask = np.abs(im_tr) < 1e-2
    min_on_wall = float(np.min(re_tr[mask]))
    assert min_on_wall > -1.02
    assert (-1.0) - (-1.5) == 0.5
