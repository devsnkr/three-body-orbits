"""Рисунки для отчёта: траектории орбит и нетривиальные мультипликаторы на единичной окружности.

Траектории — нестрогий численный счёт (scipy DOP853, rtol = atol = 1e-12) из центров боксов,
для которых существование доказано программами code/capd (results/). Это иллюстрация, не доказательство.
Мультипликаторы берутся из строгих оболочек ρ (results/), λ = e^{±iθ}, cos θ = ρ/2 (эллиптическая
пара) или λ, 1/λ = (ρ ± sqrt(ρ² − 4))/2 (гиперболическая).

    python3 plots.py          # пишет PNG в figures/ рядом с корнем проекта
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

# категориальная палитра (проверена validate_palette.js, светлая тема) + второй признак — тип линии
BODY = [("#2a78d6", "-"), ("#eb6834", "--"), ("#1baf7a", ":")]
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.titlecolor": INK, "figure.facecolor": "white", "axes.facecolor": "white",
})

# центры доказанных боксов (results/*.txt), до 17 значащих цифр
ORBITS = json.loads((ROOT / "results" / "orbits.json").read_text())


def rhs(t, y):
    q = y[:6].reshape(3, 2)
    acc = np.zeros((3, 2))
    for i in range(3):
        for j in range(i + 1, 3):
            d = q[j] - q[i]
            k = d / np.linalg.norm(d) ** 3
            acc[i] += k
            acc[j] -= k
    return np.concatenate([y[6:], acc.ravel()])


def trajectory(a, b, tau, n=6000):
    y0 = np.array([-1, 0, 1, 0, 0, 0, a, b, a, b, -2 * a, -2 * b], float)
    t = np.linspace(0, 2 * tau, n)
    sol = solve_ivp(rhs, (0, 2 * tau), y0, method="DOP853", rtol=1e-12, atol=1e-12, t_eval=t)
    return sol.y[:6].reshape(3, 2, -1), np.abs(sol.y[:, -1] - y0).max()


def orbit_figure():
    fig = plt.figure(figsize=(11, 8.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 0.75])
    axes = {"eight": fig.add_subplot(gs[0, 0]), "mothI": fig.add_subplot(gs[0, 1]),
            "butterflyI": fig.add_subplot(gs[1, :])}
    for key, o in ORBITS.items():
        ax = axes[key]
        q, ret = trajectory(o["a"], o["b"], o["tau"])
        for i, (c, ls) in enumerate(BODY):
            ax.plot(q[i, 0], q[i, 1], color=c, ls=ls, lw=1.6, label=f"тело {i + 1}")
            ax.plot(q[i, 0, 0], q[i, 1, 0], "o", ms=8, color=c, mec="white", mew=2)
            ax.annotate(str(i + 1), (q[i, 0, 0], q[i, 1, 0]), xytext=(6, 6), textcoords="offset points",
                        color=INK, fontsize=9)
        ax.set_aspect("equal")
        note = " — хореография: все тела на одной кривой" if key == "eight" else ""
        ax.set_title(f"{o['title']}, T = {2 * o['tau']:.6f}{note}", fontsize=10)
        ax.grid(color=GRID, lw=0.6)
        ax.set_xlabel("x"); ax.set_ylabel("y")
        print(f"{key}: невязка возврата за период (float64, иллюстрация) = {ret:.1e}")
    axes["mothI"].legend(loc="upper left", frameon=False, fontsize=9)
    fig.suptitle("Периодические орбиты (m = 1, G = 1, L = 0); точки — положения при t = 0", color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "orbits.png", dpi=200)
    plt.close(fig)


def multipliers(rhos):
    lam = []
    for r in rhos:
        if -2 < r < 2:
            th = np.arccos(r / 2)
            lam += [np.exp(1j * th), np.exp(-1j * th)]
        else:
            s = np.sqrt(r * r - 4)
            lam += [(r + s) / 2, (r - s) / 2]
    return np.array(lam)


def multiplier_figure():
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
    th = np.linspace(0, 2 * np.pi, 400)
    for ax, (key, o) in zip(axes, ORBITS.items()):
        ax.plot(np.cos(th), np.sin(th), color=MUTED, lw=1)
        ax.axhline(0, color=GRID, lw=0.6); ax.axvline(0, color=GRID, lw=0.6)
        lam = multipliers(o["rho"])
        ax.plot(lam.real, lam.imag, "o", ms=8, color=BODY[0][0], mec="white", mew=2)
        ax.plot([1], [0], "s", ms=7, color=MUTED, mec="white", mew=1.5)
        ax.annotate("λ = 1 (×8)", (1, 0), xytext=(8, 8), textcoords="offset points",
                    fontsize=8, color=MUTED)
        ax.set_xlim(-2, 2); ax.set_ylim(-1.3, 1.3)
        ax.set_aspect("equal")
        ax.set_title(f"{o['title']}: {o['verdict']}", fontsize=10)
        ax.set_xlabel("Re λ"); ax.set_ylabel("Im λ")
    fig.suptitle("Нетривиальные мультипликаторы Флоке; ■ — восемь тривиальных λ = 1. Строгие оболочки уже маркера", color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "multipliers.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    orbit_figure()
    multiplier_figure()
    print("записано:", *sorted(p.name for p in OUT.glob("*.png")))
