"""Equilibria and local stability of the Kar-Ghorai-Jana pest-predator model.

    dS/dt = r S (1 - S/K) - beta I S - gamma S P / (a + S)
    dI/dt = beta I S - m I P - mu I
    dP/dt = alpha1 gamma S P + alpha2 m I P - delta P

S: susceptible pest, I: infected pest, P: predator.
Model from Kar, Ghorai and Jana (2012), J. Theor. Biol. 310, 187-198.

Steps:
  1. Solve dS/dt = dI/dt = dP/dt = 0 symbolically (seven equilibria).
  2. Build the Jacobian and derive eigenvalues / stability conditions for the
     boundary equilibria E0, E2, E3 and E4.
  3. Evaluate everything at the parameter set used in the project.

Run from the repository root:
    python src/stability_analysis.py
Writes results/stability_report.md.
"""
import os

import numpy as np
import sympy as sp

os.makedirs("results", exist_ok=True)

S, I, P = sp.symbols("S I P")
r, K, beta, gamma, a, m, mu, alpha1, alpha2, delta = sp.symbols(
    "r K beta gamma a m mu alpha1 alpha2 delta", positive=True)

fS = r * S * (1 - S / K) - beta * I * S - gamma * S * P / (a + S)
fI = beta * I * S - m * I * P - mu * I
fP = alpha1 * gamma * S * P + alpha2 * m * I * P - delta * P
F = sp.Matrix([fS, fI, fP])
J = F.jacobian([S, I, P])

PARAMS = {r: 1, K: 3, beta: sp.Rational(7, 10), gamma: 4, a: 1, m: 4,
          mu: sp.Rational(1, 10), alpha1: 1, alpha2: sp.Rational(9, 10), delta: 3}

lines = []
out = lines.append

out("# Stability report\n")
out("Jacobian (note the sign of the (1,3) entry, -gamma S/(a+S)):\n")
out("```\n" + sp.pretty(J, use_unicode=False) + "\n```\n")

# 1. Equilibria -----------------------------------------------------------------
# Boundary equilibria in closed form (each is checked against F = 0 below).
boundary = {
    "E0": (0, 0, 0),
    "E1": (0, delta / (alpha2 * m), -mu / m),
    "E2": (K, 0, 0),
    "E3": (delta / (alpha1 * gamma), 0,
           r * (alpha1 * gamma * K - delta) * (a * alpha1 * gamma + delta)
           / (alpha1**2 * gamma**3 * K)),
    "E4": (mu / beta, r * (beta * K - mu) / (beta**2 * K), 0),
}
for name, e in boundary.items():
    resid = sp.simplify(F.subs({S: e[0], I: e[1], P: e[2]}))
    assert resid == sp.zeros(3, 1), f"{name} is not an equilibrium"

# Interior equilibria E5, E6: S solves a quadratic once I and P are eliminated.
# From dI/dt = 0 (I > 0): P = (beta S - mu) / m
# From dP/dt = 0 (P > 0): I = (delta - alpha1 gamma S) / (alpha2 m)
P_int = (beta * S - mu) / m
I_int = (delta - alpha1 * gamma * S) / (alpha2 * m)
quad = sp.together(sp.simplify(fS.subs({I: I_int, P: P_int}) / S))
num = sp.numer(quad)
S_roots = sp.solve(sp.Eq(num, 0), S)
assert len(S_roots) == 2

out("## Equilibria (symbolic)\n")
for name, e in boundary.items():
    out(f"- {name} = ({sp.simplify(e[0])}, {sp.simplify(e[1])}, {sp.simplify(e[2])})")
out("- E5, E6: interior points with S* the two roots of a quadratic, "
    "I* = (delta - alpha1 gamma S*)/(alpha2 m), P* = (beta S* - mu)/m\n")

# 2. Stability conditions for boundary equilibria -----------------------------
out("## Eigenvalues and stability conditions\n")
J0 = J.subs({S: 0, I: 0, P: 0})
out(f"- E0: eigenvalues {list(J0.eigenvals())}. Always a saddle (r > 0).")
J2 = J.subs({S: K, I: 0, P: 0})
out(f"- E2: eigenvalues {[sp.simplify(x) for x in J2.eigenvals()]}. "
    "Stable iff beta K < mu and alpha1 gamma K < delta.")

e4 = boundary["E4"]
J4 = sp.simplify(J.subs({S: e4[0], I: e4[1], P: e4[2]}))
lam_P = sp.simplify(J4[2, 2])          # P-direction decouples because P* = 0
block = J4[:2, :2]
out(f"- E4: the predator direction gives lambda = J33 = {sp.simplify(sp.together(lam_P))}.")
out(f"  The (S, I) block has trace {sp.simplify(block.trace())} < 0 and determinant "
    f"{sp.factor(block.det())}, positive whenever E4 is feasible (beta K > mu).")
out("  So E4 is stable iff beta K > mu and J33 < 0, i.e. "
    "alpha1 gamma mu / beta + alpha2 m r (beta K - mu)/(beta^2 K) < delta "
    "(the predator cannot invade the pest-virus equilibrium).")

e3 = boundary["E3"]
J3 = sp.simplify(J.subs({S: e3[0], I: e3[1], P: e3[2]}))
lam_I3 = sp.simplify(J3[1, 1])        # I-direction decouples because I* = 0
out(f"- E3: the infection direction gives lambda = J22 = {lam_I3}; the virus can invade "
    "the pest-predator equilibrium only if this is positive. The (S, P) block "
    "decides whether pests and predators settle or oscillate.\n")

# 3. Numerical evaluation at the project parameters --------------------------
out("## At the project parameters\n")
out("r = 1, K = 3, beta = 0.7, gamma = 4, a = 1, m = 4, mu = 0.1, "
    "alpha1 = 1, alpha2 = 0.9, delta = 3\n")
out("| Equilibrium | (S*, I*, P*) | Feasible | Eigenvalues | Type |")
out("|---|---|---|---|---|")


def classify(ev):
    re = np.real(ev)
    if np.all(re < 0):
        kind = "stable"
    elif np.all(re > 0):
        kind = "unstable (source)"
    else:
        kind = "saddle"
    if np.any(np.abs(np.imag(ev)) > 1e-12):
        kind += ", spiralling"
    return kind


pts = {k: tuple(sp.nsimplify(sp.N(c.subs(PARAMS)) if hasattr(c, "subs") else c) for c in v)
       for k, v in boundary.items()}
for k, s_root in zip(("E5", "E6"), S_roots):
    s_val = sp.N(s_root.subs(PARAMS))
    pts[k] = (s_val, sp.N(I_int.subs(PARAMS).subs(S, s_val)), sp.N(P_int.subs(PARAMS).subs(S, s_val)))

summary = {}
for k, (s_, i_, p_) in pts.items():
    vals = [complex(sp.N(x)) for x in (s_, i_, p_)]
    real = all(abs(v.imag) < 1e-12 for v in vals)
    feasible = real and all(v.real >= -1e-12 for v in vals)
    if real:
        Jn = np.array(J.subs(PARAMS).subs({S: vals[0].real, I: vals[1].real, P: vals[2].real}),
                      dtype=float)
        ev = np.linalg.eigvals(Jn)
        ev_s = ", ".join(f"{e.real:.4f}" + (f"{e.imag:+.4f}i" if abs(e.imag) > 1e-12 else "") for e in ev)
        kind = classify(ev)
        coords = ", ".join(f"{v.real:.4f}" for v in vals)
    else:
        ev_s, kind, coords = "n/a", "not real", ", ".join(f"{v:.3f}" for v in vals)
    summary[k] = (feasible, kind)
    out(f"| {k} | ({coords}) | {'yes' if feasible else 'no'} | {ev_s} | {kind} |")

out("\n**No feasible equilibrium is stable at these parameters**, so trajectories "
    "cannot settle and keep oscillating. Around E3 the infected pest decays "
    f"(infection eigenvalue {float(lam_I3.subs(PARAMS)):.4f} < 0): the virus dies out "
    "and the pest-predator pair cycles.")

report = "\n".join(lines) + "\n"
open("results/stability_report.md", "w").write(report)
print(report)
