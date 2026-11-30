"""Числа для отчёта: читает логи доказательств из results/ и пишет report/generated/values.tex.

Ни одно число теорем в report/main.tex не вписывается вручную — только через макросы отсюда.
Интервалы печатаются ОКРУГЛЁННЫМИ НАРУЖУ до заданного числа значащих цифр (Decimal, без float),
так что напечатанный интервал содержит строгую оболочку из лога.

    python3 code/python/make_values.py
"""
import pathlib
import re
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING, getcontext

getcontext().prec = 80
ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = ROOT / "report" / "generated"
OUT.mkdir(parents=True, exist_ok=True)

NUM = r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?"


def interval(text, label):
    """Первая строка вида '<label> ∈ [lo ,hi ]' или '<label> ∈ [lo, hi]'."""
    m = re.search(re.escape(label) + r"\s*∈\s*\[\s*(" + NUM + r")\s*,\s*(" + NUM + r")\s*\]", text)
    if not m:
        raise SystemExit(f"не найдено '{label}'")
    return Decimal(m.group(1)), Decimal(m.group(2))


def outward(lo, hi, digits):
    """Округлить интервал наружу до `digits` знаков после запятой."""
    q = Decimal(1).scaleb(-digits)
    return lo.quantize(q, rounding=ROUND_FLOOR), hi.quantize(q, rounding=ROUND_CEILING)


def tex_num(d):
    s = format(d, "f")
    return s.replace(".", "{,}")


def macro(name, lo, hi, digits):
    a, b = outward(lo, hi, digits)
    return f"\\newcommand{{\\{name}}}{{[{tex_num(a)};\\ {tex_num(b)}]}}\n"


def need(path, *markers):
    t = (RES / path).read_text(encoding="utf-8")
    for mk in markers:
        if mk not in t:
            raise SystemExit(f"{path}: нет строки '{mk}' — результат не доказан, отчёт не собирается")
    return t


out = ["% Сгенерировано code/python/make_values.py — не редактировать вручную.\n"]
checked = 0

# Моль I, 128 бит (существование + B+), 160 бит (контроль)
moth = need("mp_mothI_128.txt", "K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)")
moth160 = need("mp_mothI_160.txt", "K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)")
krein = need("mp_mothI_128_krein.txt", "Крейн-ОПРЕДЕЛЁННЫЙ")
for nm, lab, dg in [("mothA", "a  ", 22), ("mothB", "b  ", 22), ("mothTau", "tau", 21)]:
    out.append(macro(nm, *interval(moth, lab), dg)); checked += 1
out.append(macro("mothRhoOne", *interval(moth160, "rho1"), 8)); checked += 1
out.append(macro("mothRhoTwo", *interval(moth160, "rho2"), 8)); checked += 1
out.append(macro("mothQm", *interval(moth160, "Q(-2)"), 7)); checked += 1

# Бабочка I, 200 бит, r = 1e-34
bf = need("mp_butterflyI_200_r34.txt", "K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)")
need("mp_butterflyI_200_r30.txt", "K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)")
need("mp_butterflyI_240_r30.txt", "K ⊂ int Z: ДА", "НЕУСТОЙЧИВОСТЬ (B-)")
for nm, lab, dg in [("bfA", "a  ", 33), ("bfB", "b  ", 33), ("bfTau", "tau", 32)]:
    out.append(macro(nm, *interval(bf, lab), dg)); checked += 1
out.append(macro("bfRhoOne", *interval(bf, "rho1"), 5)); checked += 1
out.append(macro("bfQtwo", *interval(bf, "Q(2)"), 5)); checked += 1

# Восьмёрка (калибровка), MPFR 80 бит
e8 = need("mp_eight_80.txt", "K ⊂ int Z: ДА", "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)", "Крейн-неопределённый")
out.append(macro("eightRhoOne", *interval(e8, "rho1"), 7)); checked += 1
out.append(macro("eightRhoTwo", *interval(e8, "rho2"), 7)); checked += 1
need("mp_eight_negctl.txt", "НЕ ДОКАЗАНО")

if checked == 0:
    raise SystemExit("ничего не извлечено")
(OUT / "values.tex").write_text("".join(out), encoding="utf-8")
print(f"извлечено величин: {checked}; записано {OUT / 'values.tex'}")
