// Защита от «дыры по времени» в CAPD SolutionCurve (найдена рефьютером кода,
// campaign/workspace/refuter-code.md): при вычислении на интервале времени T кривая
// не охватывает кусок [T_k, right] длиной ≤ ширины оболочки момента начала шага T_k,
// если эта оболочка содержит правый конец T. Лечение: вычислять на T, продлённом
// вправо на delta, и проверять, что delta > 10 · (макс. ширина оболочек моментов шагов).
#pragma once
#include <stdexcept>
#include <string>

template <class SC>
struct GuardedCurve : public SC {
  using SC::SC;
  // максимальная ширина интервальных оболочек моментов начала шагов
  template <class R> R maxDomainWidth() const {
    R w(0);
    for (const auto& d : this->domain) { R wi = d.rightBound() - d.leftBound(); if (wi > w) w = wi; }
    return w;
  }
};

// T ∪ [T.right, T.right + delta]
template <class S, class R>
S widenRight(const S& T, const R& delta) { return S(T.leftBound(), (S(T.rightBound()) + S(delta)).rightBound()); }

template <class Curve, class R>
void checkDelta(const Curve& c, const R& delta) {
  if (!(c.template maxDomainWidth<R>() * R(10) < delta))
    throw std::runtime_error("curve_guard: delta не превосходит 10 * ширину оболочек моментов шагов");
}
