// Компьютерное доказательство (Кравчик, одиночная стрельба на полупериоде) в арифметике
// MPFR-интервалов CAPD — для орбит с тесными сближениями, где double-интервалы
// разваливаются (см. docs/журнал вычислений). Теория — docs/теория.md.
//
// Использование:
//   prove_mp <имя> <a> <b> <tau> <бит> <порядок Тейлора> <r> [--shift da]
// r — полуширина бокса Z = zbar + [-r, r]^3 (десятичная строка, напр. 1e-30).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <string>
#include "capd/capdlib.h"
#include "capd/mpcapdlib.h"
#include "curve_guard.h"

using namespace capd;
using capd::autodiff::Node;

void nbody(Node, Node in[], int, Node out[], int, Node[], int) {
  for (int i = 0; i < 6; ++i) out[i] = in[6 + i];
  for (int i = 6; i < 12; ++i) out[i] = 0. * in[0];
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j) {
      Node dx = in[2 * j] - in[2 * i];
      Node dy = in[2 * j + 1] - in[2 * i + 1];
      Node k = ((dx * dx + dy * dy) ^ (-1.5));
      out[6 + 2 * i]     = out[6 + 2 * i] + dx * k;
      out[6 + 2 * i + 1] = out[6 + 2 * i + 1] + dy * k;
      out[6 + 2 * j]     = out[6 + 2 * j] - dx * k;
      out[6 + 2 * j + 1] = out[6 + 2 * j + 1] - dy * k;
    }
}

template <class V, class S> V initial(const S& a, const S& b) {
  V x(12);
  x[0] = S(-1.); x[1] = S(0.); x[2] = S(1.); x[3] = S(0.); x[4] = S(0.); x[5] = S(0.);
  x[6] = a; x[7] = b; x[8] = a; x[9] = b; x[10] = S(-2.) * a; x[11] = S(-2.) * b;
  return x;
}
template <class V, class S> V gfun(const V& x) {
  V g(3);
  g[0] = x[4]; g[1] = x[5];
  g[2] = (x[6] - x[8]) * x[0] + (x[7] - x[9]) * x[1];
  return g;
}
template <class M, class V, class S> M grad_g(const V& x) {
  M D(3, 12);
  D[0][4] = S(1.); D[1][5] = S(1.);
  D[2][0] = x[6] - x[8]; D[2][1] = x[7] - x[9];
  D[2][6] = x[0]; D[2][7] = x[1]; D[2][8] = -x[0]; D[2][9] = -x[1];
  return D;
}
template <class M, class S> M Emat() {
  M E(12, 2);
  E[6][0] = S(1.); E[8][0] = S(1.); E[10][0] = S(-2.);
  E[7][1] = S(1.); E[9][1] = S(1.); E[11][1] = S(-2.);
  return E;
}

typedef capd::rounding::DoubleRounding Rnd;
static double toD(const MpFloat& x) { return toDouble(x); }

int main(int argc, char** argv) {
  if (argc < 8) { std::fprintf(stderr, "usage: prove_mp name a b tau bits order r [--shift da]\n"); return 2; }
  Rnd::roundNearest();
  std::string name = argv[1];
  double a0 = std::atof(argv[2]), b0 = std::atof(argv[3]), t0 = std::atof(argv[4]);
  int bits = std::atoi(argv[5]), order = std::atoi(argv[6]);
  std::string rstr = argv[7];
  double shift = 0.;
  for (int i = 8; i < argc; ++i)
    if (!std::strcmp(argv[i], "--shift") && i + 1 < argc) shift = std::atof(argv[++i]);

  MpFloat::setDefaultPrecision(bits);
  MpFloat::setDefaultRndMode(MpFloat::RoundNearest);
  std::cout << std::setprecision(45);
  std::cout << "=== " << name << "  (MPFR " << bits << " бит, порядок " << order << ", r = " << rstr << ")\n";

  // ---- 1. уточнение в double (Ньютон) — даёт zbar с точностью ~1e-13 и якобиан DGd ----
  DMap df(nbody, 12, 12, 0, 1);
  DOdeSolver dsolver(df, 20);
  DTimeMap dtm(dsolver);
  DMatrix Ed = Emat<DMatrix, double>();
  DMatrix DGd(3, 3);
  double a = a0, b = b0, tau = t0;
  for (int it = 0; it < 30; ++it) {
    Rnd::roundNearest();
    DVector x = initial<DVector, double>(a, b);
    DMatrix A(12, 12);
    DVector xt = dtm(tau, x, A);
    DVector g = gfun<DVector, double>(xt);
    DMatrix Gx = grad_g<DMatrix, DVector, double>(xt);
    DMatrix GA = Gx * A * Ed;
    DVector Gt = Gx * df(xt);
    for (int i = 0; i < 3; ++i) { DGd[i][0] = GA[i][0]; DGd[i][1] = GA[i][1]; DGd[i][2] = Gt[i]; }
    DVector dz = capd::matrixAlgorithms::gauss(DGd, g);
    a -= dz[0]; b -= dz[1]; tau -= dz[2];
  }
  Rnd::roundNearest();
  DMatrix Cd = capd::matrixAlgorithms::inverseMatrix(DGd);

  // ---- 2. уточнение в MPFR: квази-Ньютон с якобианом из double (нестрого) ----
  MpMap mf(nbody, 12, 12, 0, 1);
  MpOdeSolver msolver(mf, order);
  MpTimeMap mtm(msolver);
  MpFloat ma(a), mb(b), mt(tau);
  MpFloat gres(1.);
  for (int it = 0; it < 8; ++it) {
    MpVector x = initial<MpVector, MpFloat>(ma, mb);
    MpVector xt = mtm(mt, x);
    MpVector g = gfun<MpVector, MpFloat>(xt);
    gres = MpFloat(0.);
    for (int i = 0; i < 3; ++i) if (abs(g[i]) > gres) gres = abs(g[i]);
    std::cout << "  mp-уточнение, итерация " << it << ": max|G| = " << toD(gres) << "\n";
    if (toD(gres) < std::ldexp(1.0, -bits + 16)) break;
    MpFloat d[3];
    for (int i = 0; i < 3; ++i) {
      d[i] = MpFloat(0.);
      for (int j = 0; j < 3; ++j) d[i] += MpFloat(Cd[i][j]) * g[j];
    }
    ma -= d[0]; mb -= d[1]; mt -= d[2];
  }
  if (shift != 0.) { ma += MpFloat(shift); std::cout << "ОТРИЦАТЕЛЬНЫЙ КОНТРОЛЬ: a сдвинуто на " << shift << "\n"; }
  std::cout << "r (двоичное) = " << MpFloat(MpInterval(rstr.c_str()).leftBound()) << "\n";
  std::cout << "zbar: a = " << ma << "\n      b = " << mb << "\n    tau = " << mt << "\n";

  // ---- 3. строгая часть ----
  MpIMap f(nbody, 12, 12, 0, 1);
  MpInterval r(rstr.c_str());          // r — двоичное число, ближайшее к десятичной строке;
  r = MpInterval(r.leftBound());        // бокс строится именно по нему (точное значение печатается ниже)
  MpInterval dZ(-r.rightBound(), r.rightBound());
  MpInterval A_(ma), B_(mb), T_(mt);

  MpIVector Gc;
  {
    MpIOdeSolver solver(f, order);
    MpITimeMap tm(solver);
    MpIVector x = initial<MpIVector, MpInterval>(A_, B_);
    MpC0Rect2Set s(x);
    MpIVector xt = tm(T_, s);
    Gc = gfun<MpIVector, MpInterval>(xt);
  }
  std::cout << "G(zbar) ⊂ " << Gc << "\n";

  MpIVector Xt; MpIMatrix A;
  {
    MpIOdeSolver solver(f, order);
    MpITimeMap tm(solver);
    MpIVector x = initial<MpIVector, MpInterval>(A_ + dZ, B_ + dZ);
    MpC1Rect2Set s(x);
    GuardedCurve<MpITimeMap::SolutionCurve> sol(MpInterval(0.));
    MpInterval Tbox = T_ + dZ;
    tm(MpInterval(Tbox.rightBound()) + MpInterval(1e-3), s, sol);
    // запас по времени delta = r (см. curve_guard.h); программа проверяет delta > 10·ширины оболочек моментов
    checkDelta(sol, r.rightBound());
    MpInterval Tw = widenRight(Tbox, r.rightBound());
    Xt = sol(Tw);
    A = sol.derivative(Tw);
  }
  MpIMatrix Gx = grad_g<MpIMatrix, MpIVector, MpInterval>(Xt);
  MpIMatrix GA = Gx * A * Emat<MpIMatrix, MpInterval>();
  MpIVector Gt = Gx * f(Xt);
  MpIMatrix DG(3, 3);
  for (int i = 0; i < 3; ++i) { DG[i][0] = GA[i][0]; DG[i][1] = GA[i][1]; DG[i][2] = Gt[i]; }

  MpIMatrix C(3, 3);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[i][j] = MpInterval(Cd[i][j]);
  MpIMatrix Id = MpIMatrix::Identity(3);
  MpIVector dZv(3); for (int i = 0; i < 3; ++i) dZv[i] = dZ;
  MpIVector K = -(C * Gc) + (Id - C * DG) * dZv;
  bool inside = true;
  for (int i = 0; i < 3; ++i)
    if (!(K[i].leftBound() > dZ.leftBound() && K[i].rightBound() < dZ.rightBound())) inside = false;
  bool q1nonzero = !(Xt[0].contains(MpFloat(0.)) && Xt[1].contains(MpFloat(0.)));
  std::cout << "K - zbar = " << K << "\n";
  std::cout << "K ⊂ int Z: " << (inside ? "ДА" : "нет") << ",  q1(tau) ≠ 0: " << (q1nonzero ? "да" : "НЕТ") << "\n";
  if (!(inside && q1nonzero)) { std::cout << "ИТОГ A: НЕ ДОКАЗАНО\n"; return 1; }

  std::cout << "ИТОГ A: в Z = zbar + [-r, r]^3 существует единственный нуль G; он лежит в zbar + K:\n";
  const char* nm[3] = {"a  ", "b  ", "tau"};
  MpInterval zc[3] = {A_, B_, T_};
  for (int i = 0; i < 3; ++i) std::cout << "  " << nm[i] << " ∈ " << (zc[i] + K[i]) << "\n";
  std::cout << "  период T = 2 tau\n";

  // ---- 4. устойчивость: A — оболочка Dphi_tau по всему боксу Z (содержит A(z*)) ----
  MpIMatrix R(12, 12), J(12, 12);
  for (int k = 0; k < 2; ++k) {
    R[0 + k][2 + k] = -1.; R[2 + k][0 + k] = -1.; R[4 + k][4 + k] = -1.;
    R[6 + k][8 + k] = 1.;  R[8 + k][6 + k] = 1.;  R[10 + k][10 + k] = 1.;
  }
  for (int i = 0; i < 6; ++i) { J[i][6 + i] = 1.; J[6 + i][i] = -1.; }
  MpIMatrix Ainv = -(J * Transpose(A) * J);
  MpIMatrix M = R * Ainv * R * A;
  MpInterval tr(0.), tr2(0.);
  MpIMatrix M2 = M * M;
  for (int i = 0; i < 12; ++i) { tr += M[i][i]; tr2 += M2[i][i]; }
  MpInterval s = tr - MpInterval(8.);
  MpInterval p = (s * s - (tr2 - MpInterval(4.))) / MpInterval(2.);
  MpInterval disc = s * s - MpInterval(4.) * p;
  MpInterval Q2 = MpInterval(4.) - MpInterval(2.) * s + p, Qm2 = MpInterval(4.) + MpInterval(2.) * s + p;
  std::cout << std::setprecision(20);
  std::cout << "  s = tr M - 8 ∈ " << s << "\n  p ∈ " << p << "\n  s²-4p ∈ " << disc
            << "\n  Q(2) ∈ " << Q2 << "\n  Q(-2) ∈ " << Qm2 << "\n";
  bool unstable = Q2.rightBound() < 0 || Qm2.rightBound() < 0 || disc.rightBound() < 0;
  bool stable = disc.leftBound() > 0 && Q2.leftBound() > 0 && Qm2.leftBound() > 0 &&
                s.leftBound() > -4 && s.rightBound() < 4;
  MpInterval rho[2];
  if (disc.leftBound() > 0) {
    MpInterval sq = sqrt(disc);
    rho[0] = (s + sq) / MpInterval(2.); rho[1] = (s - sq) / MpInterval(2.);
    std::cout << "  rho1 ∈ " << rho[0] << "\n  rho2 ∈ " << rho[1] << "\n";
  }
  if (unstable) std::cout << "  ИТОГ B: доказана спектральная НЕУСТОЙЧИВОСТЬ (B-)\n";
  else if (stable) std::cout << "  ИТОГ B: доказана ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)\n";
  else std::cout << "  ИТОГ B: не разрешено (оболочка пересекает границу)\n";

  // ---- 5. Сигнатуры Крейна эллиптических пар (docs/теория.md §6a) ----
  // N = M + M^{-1} = M - J Mᵀ J. На тривиальном блоке N = 2I (жордановы блоки 2×2), на E_j N = rho_j I,
  // поэтому P_j = (N - 2I)(N - rho_k I) / ((rho_j - 2)(rho_j - rho_k)) — спектральный проектор на E_j.
  // На эллиптической плоскости E_j форма q(u) = ω(u, M u) = uᵀ J M u знакоопределена; её знак — знак Крейна.
  // Строго: берём два столбца P_j, S = симметричная часть матрицы ω(u_a, M u_b); det S > 0 ⇒ столбцы
  // независимы (span = E_j) и q определена, знак = знак S_11.
  if (disc.leftBound() > 0) {
    MpIMatrix N = M - J * Transpose(M) * J;
    MpIMatrix I12 = MpIMatrix::Identity(12);
    int sgn[2] = {0, 0};
    for (int j = 0; j < 2; ++j) {
      int k = 1 - j;
      bool elliptic = rho[j].leftBound() > -2 && rho[j].rightBound() < 2;
      if (!elliptic) { std::cout << "  Крейн, пара " << j + 1 << ": не эллиптическая — неприменимо\n"; continue; }
      MpIMatrix P = (N - MpInterval(2.) * I12) * (N - rho[k] * I12);
      MpInterval den = (rho[j] - MpInterval(2.)) * (rho[j] - rho[k]);
      for (int a = 0; a < 12; ++a) for (int b = 0; b < 12; ++b) P[a][b] = P[a][b] / den;
      // два столбца с наибольшими нормами середин
      int c1 = 0, c2 = 1; double n1 = -1, n2 = -1;
      for (int c = 0; c < 12; ++c) {
        double nn = 0;
        for (int a = 0; a < 12; ++a) { double v = toD(P[a][c].mid().leftBound()); nn += v * v; }
        if (nn > n1) { n2 = n1; c2 = c1; n1 = nn; c1 = c; } else if (nn > n2) { n2 = nn; c2 = c; }
      }
      MpIVector u1(12), u2(12);
      for (int a = 0; a < 12; ++a) { u1[a] = P[a][c1]; u2[a] = P[a][c2]; }
      MpIMatrix JM = J * M;
      MpInterval w11 = u1 * (JM * u1), w22 = u2 * (JM * u2);
      MpInterval w12 = (u1 * (JM * u2) + u2 * (JM * u1)) / MpInterval(2.);
      MpInterval det = w11 * w22 - w12 * w12;
      std::cout << std::setprecision(8) << "  Крейн, пара " << j + 1 << " (столбцы " << c1 << "," << c2 << "): S11 ∈ " << w11
                << ", det S ∈ " << det << "\n";
      if (det.leftBound() > 0 && w11.leftBound() > 0) sgn[j] = +1;
      else if (det.leftBound() > 0 && w11.rightBound() < 0) sgn[j] = -1;
      std::cout << "    знак ω(u, Mu) на E_" << j + 1 << ": " << (sgn[j] == 0 ? "НЕ разрешён" : (sgn[j] > 0 ? "+" : "−")) << "\n";
    }
    if (sgn[0] != 0 && sgn[1] != 0)
      std::cout << "  ИТОГ Крейн: " << (sgn[0] == sgn[1] ? "пары одного знака — Крейн-ОПРЕДЕЛЁННЫЙ блок"
                                                      : "пары разных знаков — Крейн-неопределённый блок") << "\n";
  }
  return 0;
}
