"""Numerical simulation of the Kar-Ghorai-Jana pest-predator model.

Saves to figures/:
  time_series.png        S, I, P over t in [0, 100] (the window used in the project)
  long_run.png           the same trajectory to t = 600, to see where it ends up
  phase_portrait_3d.png  trajectory in (S, I, P) space with the feasible equilibria
  phase_plane_sp.png     (S, P) projection: the spiral leaving E3 and its final cycle

Run from the repository root:
    python src/simulate.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

os.makedirs("figures", exist_ok=True)

p = dict(r=1.0, K=3.0, beta=0.7, gamma=4.0, a=1.0, m=4.0, mu=0.1,
         alpha1=1.0, alpha2=0.9, delta=3.0)


def rhs(t, y):
    S, I, P = y
    dS = p["r"] * S * (1 - S / p["K"]) - p["beta"] * I * S - p["gamma"] * S * P / (p["a"] + S)
    dI = p["beta"] * I * S - p["m"] * I * P - p["mu"] * I
    dP = p["alpha1"] * p["gamma"] * S * P + p["alpha2"] * p["m"] * I * P - p["delta"] * P
    return [dS, dI, dP]


E3 = (p["delta"] / (p["alpha1"] * p["gamma"]), 0.0,
      p["r"] * (p["alpha1"] * p["gamma"] * p["K"] - p["delta"])
      * (p["a"] * p["alpha1"] * p["gamma"] + p["delta"])
      / (p["alpha1"] ** 2 * p["gamma"] ** 3 * p["K"]))
EQ = {"E0": (0, 0, 0), "E2": (p["K"], 0, 0), "E3": E3,
      "E4": (p["mu"] / p["beta"], p["r"] * (p["beta"] * p["K"] - p["mu"]) / (p["beta"] ** 2 * p["K"]), 0)}

y0 = [0.7, 0.1, 0.3]
sol = solve_ivp(rhs, (0, 600), y0, method="LSODA", rtol=1e-9, atol=1e-12, dense_output=True)
t = np.linspace(0, 600, 60001)
S, I, P = sol.sol(t)
labels = ["S(t) susceptible pest", "I(t) infected pest", "P(t) predator"]
colors = ["#1f77b4", "#2ca02c", "#ff7f0e"]

# 1. The project's window
w = t <= 100
plt.figure(figsize=(9, 5))
for y, lab, c in zip((S, I, P), labels, colors):
    plt.plot(t[w], y[w], label=lab, color=c)
plt.xlabel("Time"); plt.ylabel("Population")
plt.title("Pest-predator dynamics, t in [0, 100]")
plt.legend(); plt.grid(alpha=0.3); plt.tight_layout()
plt.savefig("figures/time_series.png", dpi=150); plt.close()

# 2. Long run
plt.figure(figsize=(9, 5))
for y, lab, c in zip((S, I, P), labels, colors):
    plt.plot(t, y, label=lab, color=c, lw=0.8)
plt.xlabel("Time"); plt.ylabel("Population")
plt.title("Long run, t in [0, 600]: oscillations settle into a sustained cycle")
plt.legend(); plt.grid(alpha=0.3); plt.tight_layout()
plt.savefig("figures/long_run.png", dpi=150); plt.close()

# 3. 3D phase portrait
fig = plt.figure(figsize=(8, 6.5))
ax = fig.add_subplot(projection="3d")
ax.plot(S, I, P, color="purple", lw=0.6, label="trajectory")
ax.scatter(*y0, color="red", marker="*", s=120, label="initial value")
for name, e in EQ.items():
    ax.scatter(*e, s=40, label=name)
ax.set_xlabel("S (susceptible pest)"); ax.set_ylabel("I (infected pest)"); ax.set_zlabel("P (predator)")
ax.set_title("3D phase portrait (S, I, P)")
ax.legend(loc="upper left", fontsize=8); plt.tight_layout()
plt.savefig("figures/phase_portrait_3d.png", dpi=150); plt.close()

# 4. (S, P) projection
plt.figure(figsize=(7, 6))
plt.plot(S, P, color="purple", lw=0.6)
plt.scatter(E3[0], E3[2], color="green", zorder=3, label="E3 (unstable spiral)")
plt.scatter(y0[0], y0[2], color="red", marker="*", s=120, zorder=3, label="initial value")
plt.xlabel("S (susceptible pest)"); plt.ylabel("P (predator)")
plt.title("(S, P) projection: spiralling out of E3 onto a cycle")
plt.legend(); plt.grid(alpha=0.3); plt.tight_layout()
plt.savefig("figures/phase_plane_sp.png", dpi=150); plt.close()

# Summary of the final cycle
late = t >= 400
peaks = np.where((P[1:-1] > P[:-2]) & (P[1:-1] > P[2:]) & late[1:-1])[0] + 1
period = np.mean(np.diff(t[peaks])) if len(peaks) > 2 else float("nan")
print(f"I(100) = {I[w][-1]:.2e}  (virus dies out)")
print(f"t in [400, 600]: S in [{S[late].min():.3f}, {S[late].max():.3f}], "
      f"P in [{P[late].min():.4f}, {P[late].max():.3f}], period ~ {period:.2f}")
print(f"S amplitude, early (t<20) vs late (t>400): {np.ptp(S[t<20]):.3f} vs {np.ptp(S[late]):.3f}")
