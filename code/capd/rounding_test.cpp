// Тест направленного округления интервалов CAPD (тип NATIVE) на этой машине.
// Для N случайных пар (a, b) печатает в hex-формате a, b и границы интервалов
// a+b, a-b, a*b, a/b, sqrt(|a|), |a|^(-3/2) (последнее — через IMap, как в
// правой части задачи трёх тел). Проверка включения точного значения —
// в code/python/check_rounding.py (рациональная арифметика, без float).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include "capd/capdlib.h"

using capd::interval;

static void out(const char* tag, const interval& x) {
  std::printf(" %s %a %a", tag, x.leftBound(), x.rightBound());
}

int main(int argc, char** argv) {
  const long N = (argc > 1) ? std::atol(argv[1]) : 100000;
  std::mt19937_64 rng(20261004);
  std::uniform_real_distribution<double> mant(-1.0, 1.0);
  std::uniform_int_distribution<int> ex(-20, 20);
  capd::IMap pw("var:x;fun:x^(-1.5);");

  std::printf("N %ld\n", N);
  for (long i = 0; i < N; ++i) {
    double a = std::ldexp(mant(rng), ex(rng));
    double b = std::ldexp(mant(rng), ex(rng));
    if (b == 0.0 || a == 0.0) { --i; continue; }
    interval A(a), B(b), Aabs(std::fabs(a));
    std::printf("%a %a", a, b);
    out("add", A + B);
    out("sub", A - B);
    out("mul", A * B);
    out("div", A / B);
    out("sqrt", sqrt(Aabs));
    capd::IVector v(1); v[0] = Aabs;
    out("pw", pw(v)[0]);
    std::printf("\n");
  }
  return 0;
}
