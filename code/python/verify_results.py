"""Сверка данных перед отправкой: согласованность всех логов доказательств между собой и с отчётом.

Проверки (каждая печатает PASS/FAIL; итог — число проверок, 0 проверок = провал):
 1. маркеры успеха в каждом логе доказательства;
 2. вложенность оболочек (a, b, tau, rho) между прогонами разной точности одной орбиты — непересечение
    означало бы ошибку (разные прогоны обязаны содержать одну и ту же истинную величину);
 3. независимые 100-значные данные каталога Hristov et al. (arXiv:2510.22802) для восьмёрки и моли I лежат
    в наших доказанных боксах по (a, b) и T/2;
 4. report/generated/values.tex совпадает с тем, что генерирует make_values.py из логов;
Все сравнения — в Decimal (без float).

    python3 code/python/verify_results.py
"""
import pathlib
import re
import subprocess
import sys
from decimal import Decimal, getcontext

getcontext().prec = 120
ROOT = pathlib.Path(__file__).resolve().parents[1].parent
RES = ROOT / "results"
NUM = r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?"
passed = failed = 0


def report(ok, name):
    global passed, failed
    print(("PASS  " if ok else "FAIL  ") + name)
    if ok: passed += 1
    else: failed += 1


def text(name):
    return (RES / name).read_text(encoding="utf-8")


def iv(t, label):
    m = re.search(re.escape(label) + r"\s*∈\s*\[\s*(" + NUM + r")\s*,\s*(" + NUM + r")\s*\]", t)
    if not m:
        return None
    return Decimal(m.group(1)), Decimal(m.group(2))


def overlap(x, y):
    return x[0] <= y[1] and y[0] <= x[1]


def inside(x, y):
    return y[0] <= x[0] and x[1] <= y[1]


# 1. маркеры
markers = {
    "mp_eight_80.txt": ["K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)", "Крейн-неопределённый"],
    "mp_eight_negctl.txt": ["ИТОГ A: НЕ ДОКАЗАНО"],
    "double_eight.txt": ["K⊂intZ: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)"],
    "mp_mothI_128.txt": ["K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)"],
    "mp_mothI_160.txt": ["K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)"],
    "mp_mothI_128_krein.txt": ["K ⊂ int Z: ДА", "Крейн-ОПРЕДЕЛЁННЫЙ"],
    "mp_mothI_160_krein.txt": ["K ⊂ int Z: ДА"],
    "mp_butterflyI_200_r30.txt": ["K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)"],
    "mp_butterflyI_200_r34.txt": ["K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)"],
    "mp_butterflyI_240_r30.txt": ["K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)"],
}
for f, ms in markers.items():
    try:
        t = text(f)
        report(all(m in t for m in ms), f"маркеры: {f}")
    except FileNotFoundError:
        report(False, f"нет файла {f}")

# 2. вложенность / пересечение оболочек
groups = {
    "моль I": ["mp_mothI_128.txt", "mp_mothI_160.txt", "mp_mothI_128_krein.txt", "mp_mothI_160_krein.txt"],
    "бабочка I": ["mp_butterflyI_200_r30.txt", "mp_butterflyI_200_r34.txt", "mp_butterflyI_240_r30.txt"],
}
for orb, files in groups.items():
    for lab in ["  a  ", "  b  ", "  tau", "rho1", "rho2"]:
        ivs = [(f, iv(text(f), lab)) for f in files]
        ivs = [(f, x) for f, x in ivs if x is not None]
        ok = len(ivs) >= 2 and all(overlap(x, y) for _, x in ivs for _, y in ivs)
        report(ok, f"{orb}: оболочки «{lab.strip()}» попарно пересекаются ({len(ivs)} прогонов)")
# восьмёрка: MPFR ⊂ double для rho
e_mp, e_d = text("mp_eight_80.txt"), text("double_eight.txt")
for lab in ["rho1", "rho2"]:
    a, b = iv(e_mp, lab), iv(e_d, lab)
    report(a is not None and b is not None and inside(a, b), f"восьмёрка: {lab} (MPFR) ⊂ {lab} (double)")

# 2b. независимый стек (python-flint/Arb, code/arb/prove_arb.py): маркеры и согласие с CAPD
def ball(t, label):
    m = re.search(r"^\s*" + re.escape(label) + r"\s*∈\s*\[\s*(" + NUM + r")\s*\+/-\s*(" + NUM + r")\s*\]", t, re.M)
    if not m:
        return None
    c, r = Decimal(m.group(1)), Decimal(m.group(2))
    return c - r, c + r


arb_pairs = {"arb_eight.txt": "mp_eight_80.txt", "arb_mothI.txt": "mp_mothI_128.txt", "arb_butterflyI.txt": "mp_butterflyI_200_r34.txt"}
for fa, fc in arb_pairs.items():
    try:
        ta = text(fa)
    except FileNotFoundError:
        report(False, f"нет файла {fa}"); continue
    if "butterfly" in fa:
        need = ["K ⊂ int Z: ДА", "q1(tau) ≠ 0: да", "НЕУСТОЙЧИВОСТЬ (B-)"]
    else:
        need = ["K ⊂ int Z: ДА", "q1(tau) ≠ 0: да", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)",
                "Крейн-неопределённый" if "eight" in fa else "Крейн-ОПРЕДЕЛЁННЫЙ"]
    report(all(m in ta for m in need), f"маркеры: {fa}")
    tc = text(fc)
    n = 0; ok = True
    for la, lc in [("a", "  a  "), ("b", "  b  "), ("tau", "  tau"), ("rho1", "rho1"), ("rho2", "rho2")]:
        x, y = ball(ta, la), iv(tc, lc)
        if x is None or y is None:
            ok = False; continue
        n += 1; ok = ok and overlap(x, y)
    report(ok and n == 5, f"{fa}: оболочки a, b, tau, rho1, rho2 пересекаются с CAPD ({fc}), сравнено {n}")

# 3. внешние 100-значные данные (Hristov et al.)
H = ROOT / "data" / "hristov-eight-mothI.txt"
rows = [l.split() for l in H.read_text().splitlines() if l.strip()]
ext = {"восьмёрка": (rows[0], "mp_eight_80.txt"), "моль I": (rows[1], "mp_mothI_128.txt")}
for orb, (r, f) in ext.items():
    a_e, b_e, T_e = Decimal(r[0]), Decimal(r[1]), Decimal(r[2])
    t = text(f)
    A, B, Tau = iv(t, "  a  "), iv(t, "  b  "), iv(t, "  tau")
    ok = A[0] <= a_e <= A[1] and B[0] <= b_e <= B[1] and Tau[0] <= T_e / 2 <= Tau[1]
    report(ok, f"{orb}: данные Hristov et al. (100 знаков) внутри доказанного бокса (a, b, T/2)")
# те же данные — внутри бокса Arb (радиус ~1e-72 для моли I: проверка на 70 знаков)
for orb, (r, f) in {"восьмёрка": (rows[0], "arb_eight.txt"), "моль I": (rows[1], "arb_mothI.txt")}.items():
    a_e, b_e, T_e = Decimal(r[0]), Decimal(r[1]), Decimal(r[2])
    t = text(f)
    A, B, Tau = ball(t, "a"), ball(t, "b"), ball(t, "tau")
    ok = A is not None and A[0] <= a_e <= A[1] and B[0] <= b_e <= B[1] and Tau[0] <= T_e / 2 <= Tau[1]
    report(ok, f"{orb}: данные Hristov et al. внутри бокса Arb (радиус {float((A[1]-A[0])/2) if A else 0:.0e})")

# 4. values.tex = генерация из логов
vt = ROOT / "report" / "generated" / "values.tex"
before = vt.read_text(encoding="utf-8")
r = subprocess.run([sys.executable, str(ROOT / "code" / "python" / "make_values.py")], capture_output=True, text=True)
report(r.returncode == 0 and vt.read_text(encoding="utf-8") == before, "числа отчёта совпадают с логами (make_values.py)")

print(f"ИТОГО проверок: {passed + failed}, PASS {passed}, FAIL {failed}")
sys.exit(0 if failed == 0 and passed > 0 else 1)
