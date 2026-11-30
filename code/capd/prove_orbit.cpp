// Компьютерное доказательство существования (Кравчик) и строгие оценки устойчивости
// для симметричных периодических орбит плоской задачи трёх тел (m = 1, G = 1).
// Теория — docs/теория.md (§2–§7).
//
// Переменные (12): x1,y1,x2,y2,x3,y3,u1,v1,u2,v2,u3,v3  (u,v — импульсы = скорости).
// Начальные данные Шувакова–Дмитрашиновича: q1=(-1,0), q2=(1,0), q3=0, p1=p2=(a,b), p3=-2(a,b).
// Неизвестные z = (a, b, tau), G(z) = (x3(tau), y3(tau), (p1-p2)·q1 (tau)).
//
// Использование:
//   prove_orbit <имя> <a> <b> <tau> [r_min r_max] [--shift da]
// --shift da: отрицательный контроль — центр бокса сдвигается на da по a ПОСЛЕ уточнения
//             (бокс не должен содержать нуль G, и проверка обязана провалиться).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include "capd/capdlib.h"
#include "curve_guard.h"

using namespace capd;
using capd::autodiff::Node;

// ---------- векторное поле ----------
void nbody(Node, Node in[], int, Node out[], int, Node[], int) {
  for (int i = 0; i < 6; ++i) out[i] = in[6 + i];          // q' = p
  for (int i = 6; i < 12; ++i) out[i] = 0. * in[0];
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j) {
      Node dx = in[2 * j] - in[2 * i];
      Node dy = in[2 * j + 1] - in[2 * i + 1];
      Node k = ((dx * dx + dy * dy) ^ (-1.5));               // |qj-qi|^{-3}
      out[6 + 2 * i]     = out[6 + 2 * i] + dx * k;
      out[6 + 2 * i + 1] = out[6 + 2 * i + 1] + dy * k;
      out[6 + 2 * j]     = out[6 + 2 * j] - dx * k;
      out[6 + 2 * j + 1] = out[6 + 2 * j + 1] - dy * k;
    }
}

const int ORDER = 20;
const double DELTA_T = 1e-12;   // запас по времени, см. curve_guard.h

// ---------- общее (шаблоны для double и interval) ----------
template <class V, class S>
V initial(const S& a, const S& b) {
  V x(12);
  x[0] = S(-1.); x[1] = S(0.); x[2] = S(1.); x[3] = S(0.); x[4] = S(0.); x[5] = S(0.);
  x[6] = a; x[7] = b; x[8] = a; x[9] = b; x[10] = S(-2.) * a; x[11] = S(-2.) * b;
  return x;
}

template <class V, class S>
V gfun(const V& x) {
  V g(3);
  g[0] = x[4];
  g[1] = x[5];
  g[2] = (x[6] - x[8]) * x[0] + (x[7] - x[9]) * x[1];
  return g;
}

template <class M, class V, class S>
M grad_g(const V& x) {  // 3 x 12
  M D(3, 12);
  D[0][4] = S(1.);
  D[1][5] = S(1.);
  D[2][0] = x[6] - x[8];  D[2][1] = x[7] - x[9];
  D[2][6] = x[0];         D[2][7] = x[1];
  D[2][8] = -x[0];        D[2][9] = -x[1];
  return D;
}

template <class M, class S>
M Emat() {  // dx0/d(a,b), 12 x 2
  M E(12, 2);
  E[6][0] = S(1.);  E[8][0] = S(1.);  E[10][0] = S(-2.);
  E[7][1] = S(1.);  E[9][1] = S(1.);  E[11][1] = S(-2.);
  return E;
}

// ---------- нестрогая часть: уточнение Ньютоном ----------
struct Refined { double a, b, tau, res; int it; };

Refined refine(DMap& f, double a, double b, double tau) {
  DOdeSolver solver(f, ORDER);
  DTimeMap tm(solver);
  DMatrix E = Emat<DMatrix, double>();
  double res = 1e9; int it = 0;
  for (; it < 30; ++it) {
    DVector x = initial<DVector, double>(a, b);
    DMatrix A(12, 12);
    DVector xt = tm(tau, x, A);
    DVector g = gfun<DVector, double>(xt);
    res = std::max(std::fabs(g[0]), std::max(std::fabs(g[1]), std::fabs(g[2])));
    DMatrix Gx = grad_g<DMatrix, DVector, double>(xt);
    DMatrix GA = Gx * A * E;          // 3 x 2
    DVector Gt = Gx * f(xt);          // 3
    DMatrix J(3, 3);
    for (int i = 0; i < 3; ++i) { J[i][0] = GA[i][0]; J[i][1] = GA[i][1]; J[i][2] = Gt[i]; }
    DVector dz = capd::matrixAlgorithms::gauss(J, g);
    a -= dz[0]; b -= dz[1]; tau -= dz[2];
    double step = std::max(std::fabs(dz[0]), std::max(std::fabs(dz[1]), std::fabs(dz[2])));
    if (step < 1e-15 && res < 1e-13) { ++it; break; }
  }
  // невязка в итоговой точке
  DVector x = initial<DVector, double>(a, b);
  DVector xt = tm(tau, x);
  DVector g = gfun<DVector, double>(xt);
  res = std::max(std::fabs(g[0]), std::max(std::fabs(g[1]), std::fabs(g[2])));
  return {a, b, tau, res, it};
}

// ---------- строгая часть ----------
struct Enclosure { IVector Gc; IMatrix DG; IVector Xt; IMatrix A; bool ok; };

// G(zbar) с точечными данными и оболочки по всему боксу Z = zbar + [-r,r]^3
Enclosure enclose(IMap& f, double a, double b, double tau, double r) {
  Enclosure e; e.ok = false;
  IOdeSolver solver(f, ORDER);
  ITimeMap tm(solver);
  // 1) центр
  {
    IVector x = initial<IVector, interval>(interval(a), interval(b));
    C0Rect2Set s(x);
    IVector xt = tm(interval(tau), s);
    e.Gc = gfun<IVector, interval>(xt);
  }
  // 2) бокс
  interval A_ = interval(a) + interval(-r, r);
  interval B_ = interval(b) + interval(-r, r);
  interval T_ = interval(tau) + interval(-r, r);
  IVector x = initial<IVector, interval>(A_, B_);
  C1Rect2Set s(x);
  GuardedCurve<ITimeMap::SolutionCurve> sol(interval(0.));
  tm(interval(T_.rightBound()) + interval(1e-3), s, sol);
  checkDelta(sol, DELTA_T);
  interval Tw = widenRight(T_, DELTA_T);
  e.Xt = sol(Tw);
  e.A = sol.derivative(Tw);
  IMatrix Gx = grad_g<IMatrix, IVector, interval>(e.Xt);
  IMatrix GA = Gx * e.A * Emat<IMatrix, interval>();
  IVector Gt = Gx * f(e.Xt);
  e.DG = IMatrix(3, 3);
  for (int i = 0; i < 3; ++i) { e.DG[i][0] = GA[i][0]; e.DG[i][1] = GA[i][1]; e.DG[i][2] = Gt[i]; }
  e.ok = true;
  return e;
}

// Кравчик: K = zbar - C*G(zbar) + (I - C*DG(Z))*(Z - zbar),  проверка K ⊂ int Z.
bool krawczyk(const Enclosure& e, double r, IVector& K) {
  DMatrix mid(3, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) mid[i][j] = e.DG[i][j].mid().leftBound();
  DMatrix Cd = capd::matrixAlgorithms::inverseMatrix(mid);
  IMatrix C(3, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) C[i][j] = interval(Cd[i][j]);
  IMatrix Id = IMatrix::Identity(3);
  IVector dZ(3);
  for (int i = 0; i < 3; ++i) dZ[i] = interval(-r, r);
  K = -(C * e.Gc) + (Id - C * e.DG) * dZ;      // K - zbar
  bool inside = true;
  for (int i = 0; i < 3; ++i)
    if (!(K[i].leftBound() > -r && K[i].rightBound() < r)) inside = false;
  return inside;
}

IMatrix Rmat() {
  IMatrix R(12, 12);
  // q1' = -q2, q2' = -q1, q3' = -q3, p1' = p2, p2' = p1, p3' = p3
  for (int k = 0; k < 2; ++k) {
    R[0 + k][2 + k] = -1.; R[2 + k][0 + k] = -1.; R[4 + k][4 + k] = -1.;
    R[6 + k][8 + k] = 1.;  R[8 + k][6 + k] = 1.;  R[10 + k][10 + k] = 1.;
  }
  return R;
}

IMatrix Jmat() {  // J = [[0, I],[-I, 0]] в упорядочении (q, p)
  IMatrix J(12, 12);
  for (int i = 0; i < 6; ++i) { J[i][6 + i] = 1.; J[6 + i][i] = -1.; }
  return J;
}

interval trace(const IMatrix& M) {
  interval t(0.);
  for (int i = 0; i < 12; ++i) t += M[i][i];
  return t;
}

// Оболочка A(z*) = Dphi_tau(x0(a,b)) для всех z* из бокса zbar + [-rr, rr] формой среднего
// значения: A(z*) ∈ A(zbar) + dA/da(Z)·Δa + dA/db(Z)·Δb + dA/dtau(Z)·Δtau, где
// dA/d(a,b) — гессиан потока (C2-алгоритм Лонера) по E, dA/dtau = Df(x(tau))·A(tau).
IMatrix encloseA(IMap& f2, double a, double b, double tau, const double rr[3]) {
  IOdeSolver solver1(f2, ORDER);
  ITimeMap tm1(solver1);
  IMatrix A0(12, 12);
  {
    IVector x = initial<IVector, interval>(interval(a), interval(b));
    C1Rect2Set s(x);
    GuardedCurve<ITimeMap::SolutionCurve> sol(interval(0.));
    tm1(interval(tau) + interval(1e-3), s, sol);
    checkDelta(sol, DELTA_T);
    A0 = sol.derivative(widenRight(interval(tau), DELTA_T));
  }
  interval dA_ = interval(-rr[0], rr[0]), dB_ = interval(-rr[1], rr[1]), dT_ = interval(-rr[2], rr[2]);
  IVector x = initial<IVector, interval>(interval(a) + dA_, interval(b) + dB_);
  interval T_ = interval(tau) + dT_;
  IC2OdeSolver solver2(f2, ORDER);
  IC2TimeMap tm2(solver2);
  C2Rect2Set s(x);
  GuardedCurve<IC2TimeMap::SolutionCurve> sol(interval(0.));
  tm2(interval(T_.rightBound()) + interval(1e-3), s, sol);
  checkDelta(sol, DELTA_T);
  interval Tw = widenRight(T_, DELTA_T);
  IVector X = sol(Tw);
  IMatrix AZ = sol.derivative(Tw);
  IHessian H = sol.hessian(Tw);
  IMatrix dAda(12, 12), dAdb(12, 12);
  IMatrix E = Emat<IMatrix, interval>();
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j)
      for (int k = 0; k < 12; ++k) {
        // CAPD хранит коэффициенты Тейлора: H(i,j,j) = ½ d²phi_i/dx_j², H(i,j,k) = d²phi_i/dx_j dx_k (j<k);
        // проверено конечными разностями (diag3.cpp): отношение 2.0000 на диагонали, 1.0000 вне её.
        interval h = (j == k) ? interval(2.) * H(i, j, k) : H(i, j, k);
        dAda[i][j] += h * E[k][0];
        dAdb[i][j] += h * E[k][1];
      }
  IMatrix dAdt = f2[X] * AZ;   // Df(X) * A
  // A0 взята при времени из [tau, tau+DELTA_T], поэтому приращение по времени — из Tw - [tau, tau+DELTA_T]
  interval dTw = Tw - widenRight(interval(tau), DELTA_T);
  return A0 + dAda * dA_ + dAdb * dB_ + dAdt * dTw;
}

void stability(const IMatrix& A) {
  IMatrix R = Rmat(), J = Jmat();
  IMatrix Ainv = -(J * Transpose(A) * J);
  IMatrix M = R * Ainv * R * A;
  interval s = trace(M) - 8.;
  interval t2 = trace(M * M);
  interval p = (s * s - (t2 - 4.)) / 2.;
  interval disc = s * s - 4. * p;
  interval Q2 = 4. - 2. * s + p, Qm2 = 4. + 2. * s + p;
  capd::rounding::DoubleRounding::roundNearest();
  std::printf("  tr M - 8 = s  ∈ [%.17g, %.17g]\n", s.leftBound(), s.rightBound());
  std::printf("  p             ∈ [%.17g, %.17g]\n", p.leftBound(), p.rightBound());
  std::printf("  disc = s²-4p  ∈ [%.17g, %.17g]\n", disc.leftBound(), disc.rightBound());
  std::printf("  Q(2)          ∈ [%.17g, %.17g]\n", Q2.leftBound(), Q2.rightBound());
  std::printf("  Q(-2)         ∈ [%.17g, %.17g]\n", Qm2.leftBound(), Qm2.rightBound());
  if (disc.leftBound() > 0) {
    interval sq = sqrt(disc);
    interval r1 = (s + sq) / 2., r2 = (s - sq) / 2.;
    std::printf("  rho1          ∈ [%.17g, %.17g]\n", r1.leftBound(), r1.rightBound());
    std::printf("  rho2          ∈ [%.17g, %.17g]\n", r2.leftBound(), r2.rightBound());
  }
  bool unstable = Q2.rightBound() < 0 || Qm2.rightBound() < 0 || disc.rightBound() < 0;
  bool stable = disc.leftBound() > 0 && Q2.leftBound() > 0 && Qm2.leftBound() > 0 &&
                s.leftBound() > -4 && s.rightBound() < 4;
  if (unstable) std::printf("  ИТОГ B: доказана спектральная НЕУСТОЙЧИВОСТЬ (B-)\n");
  else if (stable) std::printf("  ИТОГ B: доказана ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)\n");
  else std::printf("  ИТОГ B: не разрешено (оболочка пересекает границу)\n");
}

int main(int argc, char** argv) {
  if (argc < 5) { std::fprintf(stderr, "usage: prove_orbit name a b tau [rmin rmax] [--shift da]\n"); return 2; }
  std::string name = argv[1];
  double a = std::atof(argv[2]), b = std::atof(argv[3]), tau = std::atof(argv[4]);
  double rmin = 1e-12, rmax = 1e-6, shift = 0.;
  int pos = 0;
  for (int i = 5; i < argc; ++i) {
    if (!std::strcmp(argv[i], "--shift") && i + 1 < argc) { shift = std::atof(argv[++i]); continue; }
    if (pos == 0) rmin = std::atof(argv[i]); else rmax = std::atof(argv[i]);
    ++pos;
  }

  DMap df(nbody, 12, 12, 0, 1);
  IMap f(nbody, 12, 12, 0, 1);
  IMap f2(nbody, 12, 12, 0, 2);

  std::printf("=== %s\n", name.c_str());
  Refined z = refine(df, a, b, tau);
  std::printf("уточнение (нестрого): a=%.17g b=%.17g tau=%.17g |G|=%.2e итераций=%d\n",
              z.a, z.b, z.tau, z.res, z.it);
  if (shift != 0.) {
    z.a += shift;
    std::printf("ОТРИЦАТЕЛЬНЫЙ КОНТРОЛЬ: центр сдвинут на da=%g\n", shift);
  }

  int tried = 0;
  double rs[16]; int nr = 0;
  for (double r = rmin; r <= rmax * 1.0001 && nr < 16; r *= 10.) rs[nr++] = r;
  for (int ir = 0; ir < nr; ++ir) {
    const double r = rs[ir];
    ++tried;
    Enclosure e;
    try { e = enclose(f, z.a, z.b, z.tau, r); }
    catch (std::exception& ex) { std::printf("r=%.0e: интегратор отказал: %s\n", r, ex.what()); continue; }
    IVector K(3);
    bool ok = krawczyk(e, r, K);
    capd::rounding::DoubleRounding::roundNearest();
    bool q1nonzero = !(e.Xt[0].contains(0.) && e.Xt[1].contains(0.));
    std::printf("r=%.0e: K-zbar = (%.3e..%.3e, %.3e..%.3e, %.3e..%.3e)  K⊂intZ: %s  q1≠0: %s\n",
                r, K[0].leftBound(), K[0].rightBound(), K[1].leftBound(), K[1].rightBound(),
                K[2].leftBound(), K[2].rightBound(), ok ? "ДА" : "нет", q1nonzero ? "да" : "НЕТ");
    if (ok && q1nonzero) {
      std::printf("ИТОГ A: существует единственный нуль G в Z = zbar + [-%.1e, %.1e]^3,\n", r, r);
      std::printf("        и он лежит в zbar + K (точные границы — hex):\n");
      const char* nm[3] = {"a  ", "b  ", "tau"};
      double zc[3] = {z.a, z.b, z.tau};
      double rr[3];
      for (int i = 0; i < 3; ++i) {
        interval zi = interval(zc[i]) + K[i];
        capd::rounding::DoubleRounding::roundNearest();
        rr[i] = std::max(-K[i].leftBound(), K[i].rightBound());
        std::printf("  %s ∈ [%a, %a] ≈ [%.15g, %.15g]\n", nm[i], zi.leftBound(), zi.rightBound(),
                    zi.leftBound(), zi.rightBound());
      }
      std::printf("  период T = 2 tau\n");
      for (int i = 0; i < 3; ++i)
        std::printf("  G_%d(zbar) ∈ [%.3e, %.3e]\n", i, e.Gc[i].leftBound(), e.Gc[i].rightBound());
      IMatrix A = encloseA(f2, z.a, z.b, z.tau, rr);
      double wA = 0;
      for (int i = 0; i < 12; ++i) for (int j = 0; j < 12; ++j)
        wA = std::max(wA, A[i][j].rightBound() - A[i][j].leftBound());
      capd::rounding::DoubleRounding::roundNearest();
      std::printf("  макс. ширина оболочки A = Dphi_tau(x0(z*)): %.3e\n", wA);
      stability(A);
      capd::rounding::DoubleRounding::roundNearest();
      std::printf("проверено боксов: %d\n", tried);
      return 0;
    }
  }
  std::printf("ИТОГ A: НЕ ДОКАЗАНО (проверено боксов: %d)\n", tried);
  return 1;
}
