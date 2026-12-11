# All-Coupling Log-Sobolev Inequalities for 2D Lattice Yang–Mills Theory

Machine-checked Lean 4.36.0 formalization (`0 sorryAx`, `0 Classical.choice`, `0 Lean.ofReduceBool`) and AST-audited zero-float Python verification companion to:

> **Lluis Eriksson**, *"All-Coupling Log-Sobolev Inequalities for Two-Dimensional Lattice Yang–Mills Theory: Zero-Ricci Extension, Single-Exponential Heat-Kernel Bounds, and Exact Center-Vacuum Metastability"* (2026).

## Main Results Verified & Formalized

1. **Theorem 1 (Zero-Ricci Extension — Complete Resolution of Piazza–Shen Remark 1.2):** Volume-uniform all-coupling log-Sobolev inequality $C_{\mathrm{LS}}(\mu_{L,G,\Phi}) \le C(G, \Phi)$ for **every** compact connected Lie group $G$ (including abelian $U(1) = SO(2)$ and non-semisimple $U(N)$ where $\mathrm{Ric}_{\min}(G) = 0$) and every smooth class potential $\Phi \in C^\infty(G)$, proved via a self-contained Riemannian Glauber-sweep tensorization criterion requiring zero positive Ricci curvature.
2. **Theorem 2 & Corollary 2.2 (Double-to-Single Exponential Collapse via Global Heat-Kernel Minorization):** Reduces the required block size from exponential $n \sim e^{2N^2|\beta|}$ to polynomial $n = \Theta_G(|\beta|\log(2+|\beta|))$, collapsing the volume-uniform LSI upper bound from double-exponential to single-exponential $\exp(C_G(1 + |\beta|^2\log(2+|\beta|)))$, together with **fully explicit zero-hidden-constant bounds** for $U(1)$ and $SU(2)$ via a 3-line Riccati-ODE proof of the Amos modified-Bessel ratio inequality.
3. **Theorem 3 & Proposition 3.2 (Exact Center-Vacuum Metastability Barrier $\Delta_N^{\mathrm{YM}}$ & $L$-Uniform Exponential Blow-Up):** Proves the exact minimax barrier $\Delta_N^{\mathrm{YM}} = N\cos(2\pi/N) - (N-2)\cos(\pi/(N-2)) > 0$ for all $N \ge 5$ (with sharp threshold $\Delta_4^{\mathrm{YM}} = 0$), establishing $L$-uniform exponential blow-up of **both** the Poincaré and log-Sobolev constants $C_{\mathrm{LS}} \ge C_{\mathrm{P}} \ge c_N \beta^{-(N^2+3)/2} \exp(N\beta\Delta_N^{\mathrm{YM}})$ for all $N \ge 5$ (plus the antiferromagnetic $SU(3)$ double-well barrier $\Delta_3^{(-)} = 1/2$ at $\beta < 0$).
4. **Theorem 4 (Complete Classification Across Classical Compact Matrix Lie Groups):** Proves that among $U(1), U(N), SU(N), SO(N), Sp(N)$, strict single-plaquette local maxima of $\operatorname{Re}\operatorname{Tr}(U)$ other than $I$ exist if and only if $G = SU(N)$ with $N \ge 5$ (at center elements $e^{2\pi i m/N} I_N$, $1 \le |m| < N/4$), with $SU(4)$ sitting at the exact cubic-saddle boundary.

## Verification Artifacts

| Component | Command | Result |
|---|---|---|
| Pure-`Init` Lean 4.36.0 formalization (`52` public theorems) | `lake build YM2DAllCouplingLSI AuditAxioms` | `0 sorryAx`, `0 Classical.choice`, `0 ofReduceBool` |
| Standalone zero-float verifier (`AST_AUDIT = (0, 0, 0)`) | `python scripts/verify_zero_float.py` | Exact `Fraction` + 50-digit `mpmath.iv` outward intervals PASS |
| Independent numerical & structural test suite | `pytest -v -W error` | `6/6` PASS |

## License

Code and Lean formalization: **MIT License** (2026 Lluis Eriksson).
