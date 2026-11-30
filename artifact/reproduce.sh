#!/usr/bin/env bash
# Воспроизведение доказательств и сверка с эталонными логами results/.
# Режимы: quick (~30–40 мин: округление, восьмёрка (CAPD и Arb), контроль, моль I 128 бит)
#         full  (+ моль I 160 бит, бабочка I 200 бит, моль и бабочка I на Arb — несколько часов)
# Каждый шаг печатает PASS/FAIL по наличию строк-маркеров в выводе; итог — число PASS/FAIL (0 шагов = провал).
set -u
HERE="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$HERE/code/capd"
OUT="$HERE/repro_out"; mkdir -p "$OUT"
MODE="${1:-quick}"
case "$MODE" in
  quick|full) ;;
  *) echo "Режимы: quick, full" >&2; exit 2 ;;
esac
pass=0; fail=0
echo "== среда: $(uname -sm); $( (g++ --version || clang++ --version) 2>/dev/null | head -1)"
echo "== MPFR: $(dpkg -s libmpfr-dev 2>/dev/null | grep '^Version' || brew list --versions mpfr 2>/dev/null)"
check() {  # имя, файл, маркеры...
  local name="$1" file="$2"; shift 2; local ok=1
  for m in "$@"; do grep -qF -- "$m" "$file" || ok=0; done
  if [ $ok = 1 ]; then echo "PASS  $name"; pass=$((pass+1)); else echo "FAIL  $name  (см. $file)"; fail=$((fail+1)); fi
}
run() { local name="$1"; shift; echo "...   $name"; ( "$@" ) > "$OUT/$name.txt" 2>&1; }

run rounding bash -c "'$BIN/rounding_test' 100000 | python3 '$HERE/code/python/check_rounding.py'"
check rounding "$OUT/rounding.txt" "нарушений: 0" "проверено операций: 600000"

run eight_mp "$BIN/prove_mp" eight 0.347111 0.532728 3.16295 80 25 1e-17
check eight_mp "$OUT/eight_mp.txt" "K ⊂ int Z: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)" "Крейн-неопределённый"

run eight_negctl "$BIN/prove_mp" eight-negctl 0.347111 0.532728 3.16295 80 25 1e-17 --shift 1e-15
check eight_negctl "$OUT/eight_negctl.txt" "ИТОГ A: НЕ ДОКАЗАНО"

run eight_double "$BIN/prove_orbit" eight 0.347111 0.532728 3.16295 1e-10 1e-6
check eight_double "$OUT/eight_double.txt" "K⊂intZ: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)"


run mothI_128 "$BIN/prove_mp" moth-I 0.46444 0.39606 7.44697 128 30 1e-20
check mothI_128 "$OUT/mothI_128.txt" "K ⊂ int Z: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)" "Крейн-ОПРЕДЕЛЁННЫЙ"

# независимый стек (python-flint/Arb), без CAPD
run eight_arb python3 "$HERE/code/arb/prove_arb.py" eight --prec 256 --order 40 --rho 1e-30 --tol 1e-70 --newton 4
check eight_arb "$OUT/eight_arb.txt" "K ⊂ int Z: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)" "Крейн-неопределённый"

if [ "$MODE" = full ]; then
  run mothI_arb python3 "$HERE/code/arb/prove_arb.py" mothI --prec 420 --order 60 --rho 1e-60 --tol 1e-110 --newton 5
  check mothI_arb "$OUT/mothI_arb.txt" "K ⊂ int Z: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)" "Крейн-ОПРЕДЕЛЁННЫЙ"
  run butterflyI_arb python3 "$HERE/code/arb/prove_arb.py" butterflyI --prec 640 --order 70 --rho 1e-55 --tol 1e-160 --newton 3
  check butterflyI_arb "$OUT/butterflyI_arb.txt" "K ⊂ int Z: ДА" "НЕУСТОЙЧИВОСТЬ (B-)"
  run mothI_160 "$BIN/prove_mp" moth-I 0.46444 0.39606 7.44697 160 35 1e-26
  check mothI_160 "$OUT/mothI_160.txt" "K ⊂ int Z: ДА" "ЛИНЕЙНАЯ УСТОЙЧИВОСТЬ (B+)"
  run butterflyI_200 "$BIN/prove_mp" butterfly-I 0.30689 0.12551 3.1178 200 40 1e-34
  check butterflyI_200 "$OUT/butterflyI_200.txt" "K ⊂ int Z: ДА" "НЕУСТОЙЧИВОСТЬ (B-)"
fi
echo "ИТОГО: PASS $pass, FAIL $fail (режим $MODE)"
[ $((pass+fail)) -gt 0 ] && [ $fail = 0 ]
