"""Проверка вывода rounding_test: точное значение каждой операции лежит в интервале.

Вся проверка — в рациональных числах (fractions.Fraction), float не используется.
Печатает число проверенных операций; 0 проверенных считается провалом.

    ./rounding_test 100000 | python3 check_rounding.py
"""
import sys
from fractions import Fraction as F


def fx(h):
    return F(float.fromhex(h))


def main():
    first = sys.stdin.readline().split()
    assert first[0] == "N", "нет заголовка N"
    expected_rows = int(first[1])
    rows = checked = bad = 0
    widths = {}
    for line in sys.stdin:
        t = line.split()
        a, b = fx(t[0]), fx(t[1])
        ops = {t[i]: (fx(t[i + 1]), fx(t[i + 2])) for i in range(2, len(t), 3)}
        rows += 1
        aa = abs(a)

        def check(name, ok):
            nonlocal checked, bad
            checked += 1
            lo, hi = ops[name]
            if not (lo <= hi and ok(lo, hi)):
                bad += 1
                if bad <= 10:
                    print("НАРУШЕНИЕ", name, t[0], t[1], file=sys.stderr)
            if lo != 0 or hi != 0:
                rel = (hi - lo) / max(abs(lo), abs(hi))
                widths[name] = max(widths.get(name, 0), rel)

        check("add", lambda lo, hi: lo <= a + b <= hi)
        check("sub", lambda lo, hi: lo <= a - b <= hi)
        check("mul", lambda lo, hi: lo <= a * b <= hi)
        check("div", lambda lo, hi: lo <= a / b <= hi)
        # sqrt: lo <= sqrt(|a|) <= hi  <=>  lo^2 <= |a| <= hi^2 (lo >= 0)
        check("sqrt", lambda lo, hi: (lo <= 0 or lo * lo <= aa) and aa <= hi * hi)
        # |a|^(-3/2): lo <= y <= hi  <=>  lo^2 |a|^3 <= 1 <= hi^2 |a|^3 (lo >= 0)
        check("pw", lambda lo, hi: (lo <= 0 or lo * lo * aa**3 <= 1) and 1 <= hi * hi * aa**3)

    print(f"строк: {rows} (ожидалось {expected_rows}); проверено операций: {checked}; нарушений: {bad}")
    for k, w in widths.items():
        print(f"  макс. относительная ширина {k}: {float(w):.3e}")
    if rows != expected_rows or checked == 0:
        print("ПРОВАЛ: проверено не то число объектов")
        sys.exit(2)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
