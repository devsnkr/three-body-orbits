#!/usr/bin/env python3
"""Независимая проверка доказательств (этап 10.1 / критерий готовности Г2).

Другой стек, чем code/capd: python-flint (Arb, шаровая арифметика с гарантированными оболочками),
собственный интегратор Тейлора, собственная априорная оболочка шага (оператор Пикара), без алгоритма Лонера.
Общее с CAPD-доказательством — только математика: редукция G(a,b,τ) = 0 (docs/теория.md §3–5),
монодромия M = R A⁻¹ R A и критерий через Q(ρ) (§6). Начальная точка z̄ вычисляется здесь же своим
методом Ньютона из грубого приближения (results/orbits.json, double), а не берётся из логов CAPD.

Интегрирование (для каждого шага [t, t+h], h > 0 — точное двоичное число):
  1. Априорная оболочка E:  x(t) + [0,h]·F(E) ⊂ E  (проверяется включением шаров) ⇒ решение
     существует на [t, t+h] и лежит в E (теорема Пикара–Линделёфа + неподвижная точка Шаудера).
  2. x(t+h) ∈ Σ_{k=0..p} x_k(x(t)) h^k + x_{p+1}(E) h^{p+1}  (остаток Лагранжа покомпонентно:
     (p+1)-й тейлоров коэффициент решения в точке ξ равен коэффициенту, вычисленному в x(ξ) ∈ E).
  Коэффициенты — рекурсией для степеней s^α (s = |q_j − q_i|²), вариационные уравнения A' = Df(x) A
  интегрируются вместе с x. Конечность оболочки s^{-3/2} на E исключает столкновения.

Использование:
  prove_arb.py <орбита> [--prec 256] [--order 40] [--rho 1e-30] [--tol 1e-70]
  орбита: eight | mothI | butterflyI (начальное приближение — results/orbits.json)
Вывод печатает число шагов, ширины оболочек, K − z̄, s, p, Q(±2), ρ₁,₂ и вердикты A (существование) и B.
"""
import argparse, json, math, os, sys, time
from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
PAIRS = [(0, 1), (0, 2), (1, 2)]


def conv(a, b, k):
    s = arb(0)
    for j in range(k + 1):
        s += a[j] * b[k - j]
    return s


def power_coef(s, w, k, alpha):
    """k-й коэффициент w = s^alpha по уже известным w_0..w_{k-1} (k >= 1)."""
    acc = arb(0)
    for j in range(1, k + 1):
        acc += (alpha * j - (k - j)) * s[j] * w[k - j]
    return acc / (k * s[0])


class Series:
    """Тейлоровы коэффициенты решения системы (q, p, Aq, Ap) до порядка n включительно."""

    def __init__(self, q0, p0, Aq0, Ap0, n):
        m = Aq0.ncols() if Aq0 is not None else 0
        q = [list(q0)]; p = [list(p0)]
        Aq = [Aq0]; Ap = [Ap0]
        ser = {pr: {"dx": [], "dy": [], "s": [], "w": [], "v": [], "xx": [], "xy": [], "yy": []} for pr in PAIRS}
        Ks = []
        for k in range(n):
            acc = [arb(0)] * 6
            K = arb_mat(6, 6) if m else None
            for (i, j) in PAIRS:
                S = ser[(i, j)]
                S["dx"].append(q[k][2 * j] - q[k][2 * i])
                S["dy"].append(q[k][2 * j + 1] - q[k][2 * i + 1])
                S["s"].append(conv(S["dx"], S["dx"], k) + conv(S["dy"], S["dy"], k))
                if k == 0:
                    s0 = S["s"][0]
                    if not (s0 > 0):
                        raise ArithmeticError("оболочка |q_i - q_j|^2 содержит 0 (возможное столкновение)")
                    r0 = s0.sqrt()
                    S["w"].append(1 / (s0 * r0))
                    S["v"].append(1 / (s0 * s0 * r0))
                else:
                    S["w"].append(power_coef(S["s"], S["w"], k, arb(-1.5)))
                    S["v"].append(power_coef(S["s"], S["v"], k, arb(-2.5)))
                ax = conv(S["dx"], S["w"], k); ay = conv(S["dy"], S["w"], k)
                acc[2 * i] += ax; acc[2 * i + 1] += ay
                acc[2 * j] -= ax; acc[2 * j + 1] -= ay
                if m:
                    S["xx"].append(conv(S["dx"], S["dx"], k))
                    S["xy"].append(conv(S["dx"], S["dy"], k))
                    S["yy"].append(conv(S["dy"], S["dy"], k))
                    w_k = S["w"][k]
                    bxx = w_k - 3 * conv(S["v"], S["xx"], k)
                    bxy = -3 * conv(S["v"], S["xy"], k)
                    byy = w_k - 3 * conv(S["v"], S["yy"], k)
                    blk = ((bxx, bxy), (bxy, byy))
                    # acc_i = Σ d w: ∂acc_i/∂q_j = blk, ∂acc_i/∂q_i = −blk; acc_j — с обратным знаком
                    for a in range(2):
                        for b in range(2):
                            e = blk[a][b]
                            K[2 * i + a, 2 * j + b] += e; K[2 * i + a, 2 * i + b] -= e
                            K[2 * j + a, 2 * i + b] += e; K[2 * j + a, 2 * j + b] -= e
            kk = arb(k + 1)
            q.append([p[k][c] / kk for c in range(6)])
            p.append([acc[c] / kk for c in range(6)])
            if m:
                Ks.append(K)
                Aq.append(Ap[k] * (1 / kk))
                tot = Ks[0] * Aq[k]
                for jj in range(1, k + 1):
                    tot += Ks[jj] * Aq[k - jj]
                Ap.append(tot * (1 / kk))
        self.q, self.p, self.Aq, self.Ap, self.m = q, p, Aq, Ap, m


def state_vec(q, p, Aq, Ap):
    v = list(q) + list(p)
    if Aq is not None:
        for M in (Aq, Ap):
            v += [M[i, j] for i in range(6) for j in range(M.ncols())]
    return v


def unpack(v, m):
    q = v[:6]; p = v[6:12]
    if not m:
        return q, p, None, None
    Aq = arb_mat(6, m); Ap = arb_mat(6, m)
    o = 12
    for M in (Aq, Ap):
        for i in range(6):
            for j in range(m):
                M[i, j] = v[o]; o += 1
    return q, p, Aq, Ap


def field(v, m):
    q, p, Aq, Ap = unpack(v, m)
    S = Series(q, p, Aq, Ap, 1)
    return state_vec(S.q[1], S.p[1], S.Aq[1] if m else None, S.Ap[1] if m else None)


def coef_vec(S, k):
    return state_vec(S.q[k], S.p[k], S.Aq[k] if S.m else None, S.Ap[k] if S.m else None)


def apriori(v, m, hint):
    """E: v + hint·F(E) ⊂ E, hint — шар-интервал времени ([0,h] или [-ρ,ρ]).
    Если включение выполнено, решение на этом отрезке времени лежит в newE = v + hint·F(E)."""
    try:
        F0 = field(v, m)
    except ArithmeticError:
        return None
    E = [v[i] + hint * F0[i] for i in range(len(v))]
    for it in range(30):
        E = [e + arb(0, 0.1 * float(e.rad()) + 1e-3 * float(hint.rad()) * (abs(float(e.mid())) + 1) + 1e-60) for e in E]
        try:
            FE = field(E, m)
        except ArithmeticError:
            return None
        newE = [v[i] + hint * FE[i] for i in range(len(v))]
        if all(E[i].contains(newE[i]) for i in range(len(v))):
            return newE
        E = newE
    return None


def dyadic(x, bits=40):
    """Округление положительного float вниз до числа вида j·2^-bits (точно представимо в arb)."""
    return math.floor(x * 2 ** bits) / 2 ** bits


def integrate(v, m, T, order, tol, log=None):
    """Интегрирование до точного момента T (arb, rad = 0). Возвращает (оболочку, число шагов)."""
    t = arb(0)
    nsteps = 0
    while True:
        rest = T - t
        if rest.rad() != 0:
            raise RuntimeError("время должно быть точным двоичным")
        if not (rest > 0):
            break
        q, p, _, _ = unpack(v, m)
        S = Series([arb(x.mid()) for x in q], [arb(x.mid()) for x in p], None, None, order)
        # оценка радиуса сходимости по старшим коэффициентам (только выбор шага; на строгость не влияет)
        R = float("inf")
        for k in range(order - 4, order + 1):
            mk = max(abs(float(c.mid())) for c in S.q[k] + S.p[k])
            if mk > 0:
                R = min(R, mk ** (-1.0 / k))
        h = dyadic(R * tol ** (1.0 / order))
        while True:
            hx = rest if h >= float(rest.mid()) else arb(h)
            out = step_exact(v, m, hx, order)
            if out is not None:
                break
            h = dyadic(h / 2)
            if h <= 0:
                raise RuntimeError("шаг обнулился")
        t = t + hx
        v = out
        nsteps += 1
        if log and nsteps % 200 == 0:
            wq = max(float(x.rad()) for x in v[:12])
            log(f"  шаг {nsteps}: t = {float(t.mid()):.6f}, h = {float(hx.mid()):.3e}, max rad(x) = {wq:.2e}")
    return v, nsteps


def step_exact(v, m, hh, order):
    """Шаг с точной длиной hh (arb, rad = 0)."""
    q, p, Aq, Ap = unpack(v, m)
    S = Series(q, p, Aq, Ap, order)
    E = apriori(v, m, hh * arb(0.5, 0.5))
    if E is None:
        return None
    qE, pE, AqE, ApE = unpack(E, m)
    try:
        SE = Series(qE, pE, AqE, ApE, order + 1)
    except ArithmeticError:
        return None
    rem = coef_vec(SE, order + 1)
    cols = [coef_vec(S, k) for k in range(order + 1)]
    out = []
    for i in range(len(v)):
        poly = cols[order][i]
        for k in range(order - 1, -1, -1):
            poly = poly * hh + cols[k][i]
        out.append(poly + rem[i] * hh ** (order + 1))
    return out


def initial(a, b, m):
    q = [arb(-1), arb(0), arb(1), arb(0), arb(0), arb(0)]
    p = [a, b, a, b, -2 * a, -2 * b]
    if not m:
        return state_vec(q, p, None, None)
    Aq = arb_mat(6, 12); Ap = arb_mat(6, 12)
    for i in range(6):
        Aq[i, i] = 1; Ap[i, 6 + i] = 1
    return state_vec(q, p, Aq, Ap)


def full_A(v):
    _, _, Aq, Ap = unpack(v, 12)
    A = arb_mat(12, 12)
    for i in range(6):
        for j in range(12):
            A[i, j] = Aq[i, j]; A[6 + i, j] = Ap[i, j]
    return A


def g_of(x):
    return [x[4], x[5], (x[6] - x[8]) * x[0] + (x[7] - x[9]) * x[1]]


def grad_g(x):
    G = arb_mat(3, 12)
    G[0, 4] = 1; G[1, 5] = 1
    G[2, 0] = x[6] - x[8]; G[2, 1] = x[7] - x[9]
    G[2, 6] = x[0]; G[2, 7] = x[1]; G[2, 8] = -x[0]; G[2, 9] = -x[1]
    return G


def DG_of(x, A, Fx):
    Gx = grad_g(x)
    ea = arb_mat(12, 1); eb = arb_mat(12, 1)
    for i, c in ((6, 1), (8, 1), (10, -2)):
        ea[i, 0] = c
    for i, c in ((7, 1), (9, 1), (11, -2)):
        eb[i, 0] = c
    ca = Gx * (A * ea); cb = Gx * (A * eb)
    f = arb_mat(12, 1)
    for i in range(12):
        f[i, 0] = Fx[i]
    ct = Gx * f
    D = arb_mat(3, 3)
    for i in range(3):
        D[i, 0] = ca[i, 0]; D[i, 1] = cb[i, 0]; D[i, 2] = ct[i, 0]
    return D


def krein_signs(M, J, rh, say=None):
    """Знаки q(u) = uᵀ J M u на эллиптических плоскостях E_1, E_2 (0 — не разрешён). docs/теория.md §6a."""
    I12 = arb_mat(12, 12)
    for i in range(12):
        I12[i, i] = 1
    N = M - J * M.transpose() * J
    JM = J * M
    sgn = [0, 0]
    for j in range(2):
        k = 1 - j
        P = (N - 2 * I12) * (N - rh[k] * I12) * (1 / ((rh[j] - 2) * (rh[j] - rh[k])))
        norms = sorted(((sum(float(P[a, c].mid()) ** 2 for a in range(12)), c) for c in range(12)), reverse=True)
        c1, c2 = norms[0][1], norms[1][1]
        u1 = arb_mat(12, 1, [P[a, c1] for a in range(12)]); u2 = arb_mat(12, 1, [P[a, c2] for a in range(12)])
        w11 = (u1.transpose() * JM * u1)[0, 0]; w22 = (u2.transpose() * JM * u2)[0, 0]
        w12 = ((u1.transpose() * JM * u2)[0, 0] + (u2.transpose() * JM * u1)[0, 0]) / 2
        det = w11 * w22 - w12 * w12
        if det > 0 and w11 > 0:
            sgn[j] = 1
        elif det > 0 and w11 < 0:
            sgn[j] = -1
        if say:
            say(f"  Крейн, пара {j + 1} (столбцы {c1},{c2}): S11 ∈ {w11.str(8)}, det S ∈ {det.str(8)}, знак: "
                + ("НЕ разрешён" if sgn[j] == 0 else ("+" if sgn[j] > 0 else "−")))
    return sgn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--order", type=int, default=40)
    ap.add_argument("--rho", type=float, default=1e-30)
    ap.add_argument("--tol", type=float, default=1e-70)
    ap.add_argument("--newton", type=int, default=6)
    args = ap.parse_args()
    ctx.prec = args.prec
    say = lambda s: print(s, flush=True)
    orb = json.load(open(os.path.join(ROOT, "results", "orbits.json")))[args.orbit]
    say(f"=== {args.orbit}: Arb {args.prec} бит, порядок {args.order}, rho = {args.rho:g}, tol = {args.tol:g}")
    t0 = time.time()

    # --- Ньютон (нестрогий, на серединах) для z̄; z̄ округляется до двоичного с 2^-200
    z = [arb(orb["a"]), arb(orb["b"]), arb(orb["tau"])]
    SC = arb(2) ** 200
    dy = lambda x: (arb(x.mid()) * SC).floor() / SC   # двоичное число с шагом 2^-200 (точно)
    for it in range(args.newton):
        z = [dy(x) for x in z]
        v = initial(z[0], z[1], 12)
        x, n = integrate(v, 12, z[2], args.order, args.tol)
        xs = x[:12]
        D = DG_of(xs, full_A(x), field(xs, 0))
        g = g_of(xs)
        gm = arb_mat(3, 1, [arb(c.mid()) for c in g])
        Dm = arb_mat(3, 3, [arb(D[i, j].mid()) for i in range(3) for j in range(3)])
        dz = Dm.solve(gm)
        z = [z[i] - arb(dz[i, 0].mid()) for i in range(3)]
        say(f"  Ньютон {it}: max|G| = {max(float(abs(c.mid())) for c in g):.3e}, шагов {n}")
    zbar = [dy(c) for c in z]
    if not all(c.rad() == 0 for c in zbar):
        raise RuntimeError("z̄ должно быть точным двоичным")

    # --- (1) G(z̄): точечные начальные данные, только x
    v = initial(zbar[0], zbar[1], 0)
    x, n0 = integrate(v, 0, zbar[2], args.order, args.tol, say)
    Gc = g_of(x)
    say(f"G(z̄) ⊂ {[str(c) for c in Gc]}  (шагов {n0})")

    # --- (2) DG(Z) и A на всём боксе Z = z̄ + [-ρ,ρ]^3
    rho = arb(args.rho).mid()  # двоичное число около args.rho
    rhoI = arb(0, 1) * rho     # шар [-ρ, ρ]
    a = zbar[0] + rhoI; b = zbar[1] + rhoI
    v = initial(a, b, 12)
    xT, n1 = integrate(v, 12, zbar[2], args.order, args.tol, say)
    # переход от момента τ̄ к τ ∈ τ̄ + [-ρ,ρ]
    E2 = apriori(xT, 12, rhoI)
    if E2 is None:
        say("ИТОГ A: НЕ ДОКАЗАНО (не построена оболочка на [τ̄-ρ, τ̄+ρ])"); return 1
    FE2 = field(E2, 12)
    xZ = [xT[i] + rhoI * FE2[i] for i in range(len(xT))]
    xs = xZ[:12]
    A = full_A(xZ)
    DG = DG_of(xs, A, field(xs, 0))
    say(f"шагов (бокс): {n1}; max rad DG(Z) = {max(float(DG[i, j].rad()) for i in range(3) for j in range(3)):.2e}")

    # --- Кравчик
    Dm = arb_mat(3, 3, [arb(DG[i, j].mid()) for i in range(3) for j in range(3)])
    C = Dm.inv()
    C = arb_mat(3, 3, [arb(C[i, j].mid()) for i in range(3) for j in range(3)])
    I3 = arb_mat(3, 3, [1, 0, 0, 0, 1, 0, 0, 0, 1])
    dZ = arb_mat(3, 1, [rhoI] * 3)
    K = -(C * arb_mat(3, 1, Gc)) + (I3 - C * DG) * dZ
    inside = all(K[i, 0].lower() > -rho and K[i, 0].upper() < rho for i in range(3))
    q1nonzero = (xs[0] * xs[0] + xs[1] * xs[1]) > 0   # избыточно (q1 = 0 при нуле G — тройное столкновение), печатается
    say("K − z̄ = " + str([str(K[i, 0]) for i in range(3)]))
    say(f"K ⊂ int Z: {'ДА' if inside else 'нет'},  q1(tau) ≠ 0: {'да' if q1nonzero else 'НЕТ'}")
    if not (inside and q1nonzero):
        say("ИТОГ A: НЕ ДОКАЗАНО"); return 1
    names = ["a", "b", "tau"]
    say("ИТОГ A: в Z существует единственный нуль G; он лежит в z̄ + K:")
    for i in range(3):
        say(f"  {names[i]} ∈ {zbar[i] + K[i, 0]}")

    # --- монодромия и критерий B
    R = arb_mat(12, 12); J = arb_mat(12, 12)
    for k in range(2):
        R[0 + k, 2 + k] = -1; R[2 + k, 0 + k] = -1; R[4 + k, 4 + k] = -1
        R[6 + k, 8 + k] = 1; R[8 + k, 6 + k] = 1; R[10 + k, 10 + k] = 1
    for i in range(6):
        J[i, 6 + i] = 1; J[6 + i, i] = -1
    Ainv = -(J * A.transpose() * J)
    M = R * Ainv * R * A
    M2 = M * M
    tr = sum((M[i, i] for i in range(12)), arb(0)); tr2 = sum((M2[i, i] for i in range(12)), arb(0))
    s = tr - 8
    p = (s * s - (tr2 - 4)) / 2
    disc = s * s - 4 * p
    Q2 = 4 - 2 * s + p; Qm2 = 4 + 2 * s + p
    say(f"  s ∈ {s}\n  p ∈ {p}\n  s²-4p ∈ {disc}\n  Q(2) ∈ {Q2}\n  Q(-2) ∈ {Qm2}")
    if disc > 0:
        sq = disc.sqrt()
        say(f"  rho1 ∈ {(s + sq) / 2}\n  rho2 ∈ {(s - sq) / 2}")
    unstable = (Q2 < 0) or (Qm2 < 0) or (disc < 0)
    stable = (disc > 0) and (Q2 > 0) and (Qm2 > 0) and (s > -4) and (s < 4)
    if unstable:
        say("  ИТОГ B: доказана спектральная НЕУСТОЙЧИВОСТЬ (B-)")
    elif stable:
        say("  ИТОГ B: доказана ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)")
    else:
        say("  ИТОГ B: не разрешено")
    # --- сигнатуры Крейна эллиптических пар (docs/теория.md §6a): P_j = (N − 2I)(N − ρ_k I)/((ρ_j − 2)(ρ_j − ρ_k)),
    # N = M − J Mᵀ J; на E_j форма q(u) = uᵀ J M u знакоопределена; два столбца P_j, S — симметричная часть (ω(u_a, M u_b)),
    # det S > 0 ⇒ столбцы порождают E_j, знак = знак S_11. Применимо только при B+.
    if stable:
        sq = disc.sqrt()
        rh = [(s + sq) / 2, (s - sq) / 2]
        sgn = krein_signs(M, J, rh, say)
        if sgn[0] and sgn[1]:
            say("  ИТОГ Крейн: " + ("пары одного знака — Крейн-ОПРЕДЕЛЁННЫЙ блок" if sgn[0] == sgn[1]
                                   else "пары разных знаков — Крейн-неопределённый блок"))
    say(f"время: {time.time() - t0:.0f} с")
    return 0


if __name__ == "__main__":
    sys.exit(main())
