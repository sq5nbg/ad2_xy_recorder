#!/usr/bin/env python3
"""
filter_xy.py — Naukowa filtracja i estymacja funkcji y(x) z pomiarów X-Y (CSV).

Funkcje:
  1. Wczytuje pliki CSV zarówno 3-kolumnowe (t, x, y) jak i 2-kolumnowe (x, y),
     automatycznie ignorując komentarze (#) oraz wiersze nagłówkowe.
  2. Automatycznie wykrywa i wycina właściwy, monotoniczny odcinek skanu
     (odrzuca postój przed startem, powrót flyback oraz postój po powrocie).
  3. Rekonstruuje gładką, ściśle monotoniczną oś X (regresja liniowa x(t),
     gdy rampa jest liniowa z dokładnością do kwantyzacji ADC, lub Savitzky-Golay).
  4. Wyznacza dwie komplementarne estymacje y(x):
       - filtr Savitzky'ego-Golaya (zachowuje wysokość, szerokość FWHM i pole pików),
       - binowanie po osi X z estymacją niepewności SEM = std / sqrt(n).
  5. Przeprowadza diagnostykę zniekształceń (porównanie pozycji, wysokości, FWHM
     głównego piku, całki oraz rozkładu reszt).
  6. Generuje skrypt gnuplot (i opcjonalnie PNG) z 4-panelowym porównaniem.

Nie wymaga żadnych zewnętrznych bibliotek Pythona (tylko biblioteka standardowa).
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import statistics
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# Pomocnicze funkcje matematyczne (czysta biblioteka standardowa)
# ---------------------------------------------------------------------------

def solve_linear_system(matrix: List[List[float]], rhs: List[float]) -> List[float]:
    """Rozwiązuje układ równań liniowych A*x = b eliminacją Gaussa z wyborem elementu głównego."""
    n = len(rhs)
    a = [row[:] + [rhs[i]] for i, row in enumerate(matrix)]

    for col in range(n):
        pivot_row = max(range(col, n), key=lambda r: abs(a[r][col]))
        if abs(a[pivot_row][col]) < 1e-15:
            raise ValueError("Osobliwa macierz w układzie równań normalnych.")
        a[col], a[pivot_row] = a[pivot_row], a[col]

        pivot = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= pivot

        for r in range(n):
            if r == col:
                continue
            factor = a[r][col]
            if factor != 0.0:
                for j in range(col, n + 1):
                    a[r][j] -= factor * a[col][j]

    return [a[i][n] for i in range(n)]


def savgol_weights(window: int, polyorder: int) -> List[float]:
    """Wyznacza wagi splotowe filtra Savitzky'ego-Golaya dla punktu środkowego."""
    if window < 3 or window % 2 == 0:
        raise ValueError("Szerokość okna Savitzky'ego-Golaya musi być nieparzysta i >= 3.")
    if polyorder < 0 or polyorder >= window:
        raise ValueError("Stopień wielomianu musi spełniać 0 <= polyorder < window.")

    half = window // 2
    # Skalowanie do [-1, 1] zapewnia doskonałe uwarunkowanie numeryczne
    u = [k / half for k in range(-half, half + 1)]
    p = polyorder + 1

    ata = [[0.0] * p for _ in range(p)]
    for ui in u:
        powers = [ui ** c for c in range(2 * polyorder + 1)]
        for r in range(p):
            for c in range(p):
                ata[r][c] += powers[r + c]

    e0 = [1.0] + [0.0] * (p - 1)
    coeff = solve_linear_system(ata, e0)

    weights = []
    for ui in u:
        val = 0.0
        p_val = 1.0
        for c in range(p):
            val += coeff[c] * p_val
            p_val *= ui
        weights.append(val)
    return weights


def fit_poly_values(y_seg: Sequence[float], polyorder: int) -> List[float]:
    """Dopasowuje wielomian stopnia polyorder na segmencie y_seg (u w [-1, 1]) i zwraca wartości."""
    w = len(y_seg)
    half = (w - 1) / 2.0
    u = [(i - half) / half for i in range(w)]
    p = polyorder + 1

    ata = [[0.0] * p for _ in range(p)]
    aty = [0.0] * p
    for ui, yi in zip(u, y_seg):
        powers = [ui ** c for c in range(2 * polyorder + 1)]
        for r in range(p):
            aty[r] += yi * powers[r]
            for c in range(p):
                ata[r][c] += powers[r + c]

    coeff = solve_linear_system(ata, aty)
    out = []
    for ui in u:
        val = 0.0
        p_val = 1.0
        for c in range(p):
            val += coeff[c] * p_val
            p_val *= ui
        out.append(val)
    return out


def savgol_filter(y: Sequence[float], window: int, polyorder: int) -> List[float]:
    """
    Filtr Savitzky'ego-Golaya z brzegową interpolacją wielomianową (odpowiednik
    scipy.signal.savgol_filter(..., mode='interp')).
    """
    n = len(y)
    if window > n:
        window = n if n % 2 == 1 else n - 1
    if window <= polyorder:
        return list(y)

    half = window // 2
    weights = savgol_weights(window, polyorder)
    out = [0.0] * n

    # Punkty wewnętrzne
    for i in range(half, n - half):
        acc = 0.0
        base = i - half
        for j, w in enumerate(weights):
            acc += w * y[base + j]
        out[i] = acc

    # Lewy i prawy brzeg (dopasowanie wielomianu na skrajnym oknie)
    left_fit = fit_poly_values(y[:window], polyorder)
    for i in range(half):
        out[i] = left_fit[i]

    right_fit = fit_poly_values(y[n - window:], polyorder)
    for i in range(half):
        out[n - half + i] = right_fit[window - half + i]

    return out


def linear_regression(t: Sequence[float], x: Sequence[float]) -> Tuple[float, float, float, float]:
    """
    Dopasowanie x = a + b*t metodą najmniejszych kwadratów.
    Zwraca (a, b, r2, resid_std).
    """
    n = len(t)
    t_mean = sum(t) / n
    x_mean = sum(x) / n
    s_tt = sum((ti - t_mean) ** 2 for ti in t)
    s_tx = sum((ti - t_mean) * (xi - x_mean) for ti, xi in zip(t, x))
    b = s_tx / s_tt if s_tt > 0 else 0.0
    a = x_mean - b * t_mean

    resid = [xi - (a + b * ti) for ti, xi in zip(t, x)]
    ss_res = sum(r * r for r in resid)
    ss_tot = sum((xi - x_mean) ** 2 for xi in x)
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0
    resid_std = math.sqrt(ss_res / max(1, n - 2))
    return a, b, r2, resid_std


def estimate_quantization_step(values: Sequence[float]) -> float:
    """Szacuje krok kwantyzacji ADC (LSB) z unikalnych wartości."""
    uniq = sorted(set(values))
    if len(uniq) < 2:
        return 0.0
    diffs = [uniq[i + 1] - uniq[i] for i in range(len(uniq) - 1)]
    diffs = [d for d in diffs if d > 1e-12]
    return statistics.median(diffs) if diffs else 0.0


def moving_average(values: Sequence[float], half_win: int) -> List[float]:
    """Szybka średnia krocząca O(N) za pomocą sum prefiksowych."""
    n = len(values)
    prefix = [0.0] * (n + 1)
    for i, v in enumerate(values):
        prefix[i + 1] = prefix[i] + v
    out = [0.0] * n
    for i in range(n):
        lo = max(0, i - half_win)
        hi = min(n, i + half_win + 1)
        out[i] = (prefix[hi] - prefix[lo]) / (hi - lo)
    return out


# ---------------------------------------------------------------------------
# Wczytywanie CSV i automatyczne wykrywanie odcinka skanu
# ---------------------------------------------------------------------------

def load_csv(path: Path) -> Tuple[List[float], List[float], List[float], bool]:
    """
    Wczytuje plik CSV.
    Zwraca (t, x, y, has_time).
    Dla plików 3-kolumnowych: col0=t, col1=x, col2=y.
    Dla plików 2-kolumnowych: t=indeks próbki, col0=x, col1=y.
    """
    rows: List[List[float]] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        for raw in reader:
            if not raw:
                continue
            first = raw[0].strip()
            if not first or first.startswith("#"):
                continue
            try:
                vals = [float(v.strip()) for v in raw if v.strip() != ""]
            except ValueError:
                continue
            if len(vals) >= 2:
                rows.append(vals)

    if not rows:
        raise ValueError(f"Brak poprawnych wierszy liczbowych w pliku: {path}")

    ncols = len(rows[0])
    if ncols >= 3:
        t = [r[0] for r in rows]
        x = [r[1] for r in rows]
        y = [r[2] for r in rows]
        return t, x, y, True
    else:
        t = [float(i) for i in range(len(rows))]
        x = [r[0] for r in rows]
        y = [r[1] for r in rows]
        return t, x, y, False


def detect_active_scan(
    t: Sequence[float],
    x: Sequence[float],
    q_x: float,
) -> Tuple[int, int, int]:
    """
    Automatycznie znajduje indeksy [i_start, i_end] głównego, monotonicznego skanu X(t),
    odrzucając postój na starcie, szybki powrót (flyback) oraz postój na końcu.
    Zwraca (i_start, i_end, direction), gdzie direction = +1 (rosnący) lub -1 (malejący).
    """
    n = len(x)
    if n < 50:
        direction = 1 if x[-1] >= x[0] else -1
        return 0, n - 1, direction

    # Wygładzamy x(t) oknem ~15-35 próbek, aby usunąć szum +/-1 LSB przy liczeniu nachylenia
    half_win = max(7, min(25, n // 400))
    xs = moving_average(x, half_win)

    step = max(5, min(20, n // 500))
    slopes = [0.0] * n
    for i in range(step, n - step):
        dt = t[i + step] - t[i - step]
        if dt > 0:
            slopes[i] = (xs[i + step] - xs[i - step]) / dt

    # Szukamy dominującego kierunku ruchu (największy skumulowany przyrost |dx| w ciągłym odcinku)
    # Próg nachylenia: 15% z 90. percentyla |slope| na odcinkach aktywnych
    abs_slopes = sorted(abs(s) for s in slopes if abs(s) > 0)
    if not abs_slopes:
        return 0, n - 1, 1

    # Mediana górnej części niezerowych nachyleń reprezentuje prędkość rampy
    # (odrzucamy ekstremalnie duże nachylenia z powrotu flyback biorąc 75-85 percentyl lub medianę)
    x_span = max(x) - min(x)
    total_dt = t[-1] - t[0] if t[-1] > t[0] else float(n)
    min_ramp_slope = 0.05 * (x_span / total_dt)

    best_span = -1.0
    best_seg = (0, n - 1, 1)

    for direction in (+1, -1):
        # Zbierz dodatnie/ujemne nachylenia przekraczające szum
        dir_slopes = sorted(direction * s for s in slopes if direction * s > min_ramp_slope)
        if not dir_slopes:
            continue
        # Mediana prędkości skanu (odporna na krótkie impulsy powrotu)
        med_slope = dir_slopes[len(dir_slopes) // 2]
        low_thr = 0.25 * med_slope
        high_thr = 4.0 * med_slope

        in_seg = False
        seg_start = 0
        # Pozwól na krótkie lokalne fluktuacje (do ~2*step próbek)
        gap = 0
        max_gap = max(15, 2 * step)
        last_good = 0

        for i in range(n):
            ds = direction * slopes[i]
            ok = low_thr <= ds <= high_thr
            if ok:
                if not in_seg:
                    in_seg = True
                    seg_start = i
                last_good = i
                gap = 0
            elif in_seg:
                gap += 1
                if gap > max_gap:
                    span = abs(xs[last_good] - xs[seg_start])
                    if span > best_span:
                        best_span = span
                        best_seg = (seg_start, last_good, direction)
                    in_seg = False
        if in_seg:
            span = abs(xs[last_good] - xs[seg_start])
            if span > best_span:
                best_span = span
                best_seg = (seg_start, last_good, direction)

    i_start, i_end, direction = best_seg

    # Precyzyjne dociągnięcie granic na surowym x:
    # 1) Początek: cofnij się aż x wejdzie w poziom bazowy (pierwsze wyjście ponad baseline)
    base_margin = max(1.5 * q_x, 0.002 * x_span)
    x_start_ref = min(x[max(0, i_start - 50):i_start + 1]) if direction == 1 else max(x[max(0, i_start - 50):i_start + 1])
    while i_start > 0 and direction * (x[i_start] - x_start_ref) > base_margin:
        i_start -= 1
    # Zatrzymaj się na ostatnim punkcie tuż przed wzrostem (lub pierwszym kroku wyżej)
    while i_start < i_end and direction * (x[i_start] - x_start_ref) <= 0.5 * q_x:
        i_start += 1

    # 2) Koniec: idź do przodu aż do osiągnięcia ekstremum przed gwałtownym powrotem (flyback)
    search_hi = min(n - 1, i_end + max(60, 4 * step))
    if direction == 1:
        peak_val = max(x[i_end:search_hi + 1])
        # Pierwsze osiągnięcie maksimum (albo ostatnie przed spadkiem o > 3*q_x)
        i_peak = i_end
        for i in range(i_end, search_hi + 1):
            if x[i] >= peak_val - 0.5 * q_x:
                i_peak = i
            elif peak_val - x[i] > max(4.0 * q_x, 0.02 * x_span):
                break
        i_end = i_peak
    else:
        trough_val = min(x[i_end:search_hi + 1])
        i_trough = i_end
        for i in range(i_end, search_hi + 1):
            if x[i] <= trough_val + 0.5 * q_x:
                i_trough = i
            elif x[i] - trough_val > max(4.0 * q_x, 0.02 * x_span):
                break
        i_end = i_trough

    return i_start, i_end, direction


# ---------------------------------------------------------------------------
# Binowanie z niepewnością SEM oraz diagnostyka pików
# ---------------------------------------------------------------------------

def bin_xy(
    x: Sequence[float],
    y: Sequence[float],
    bin_width: float,
) -> List[Tuple[float, float, float, float, float, int]]:
    """
    Grupuje dane (x, y) w równe przedziały o szerokości bin_width.
    Zwraca listę krotek: (x_mean, y_mean, y_sem, y_std, y_median, n).
    """
    x_min = min(x)
    buckets: dict[int, Tuple[List[float], List[float]]] = {}
    for xi, yi in zip(x, y):
        idx = int(math.floor((xi - x_min) / bin_width))
        if idx not in buckets:
            buckets[idx] = ([], [])
        buckets[idx][0].append(xi)
        buckets[idx][1].append(yi)

    result = []
    for idx in sorted(buckets.keys()):
        xs, ys = buckets[idx]
        cnt = len(ys)
        xm = sum(xs) / cnt
        ym = sum(ys) / cnt
        ymed = statistics.median(ys)
        if cnt >= 2:
            ystd = statistics.stdev(ys)
            ysem = ystd / math.sqrt(cnt)
        else:
            ystd = 0.0
            ysem = 0.0
        result.append((xm, ym, ysem, ystd, ymed, cnt))
    return result


def trapz_integral(x: Sequence[float], y: Sequence[float]) -> float:
    """Całka numeryczna metodą trapezów (zakłada posortowane x)."""
    area = 0.0
    for i in range(len(x) - 1):
        area += 0.5 * (y[i] + y[i + 1]) * (x[i + 1] - x[i])
    return area


def measure_main_peak(
    x: Sequence[float],
    y: Sequence[float],
) -> Tuple[float, float, float, float, float]:
    """
    Wyznacza parametry najsilniejszego piku (zakłada x posortowane rosnąco):
    (x_peak, y_peak, fwhm, x_left_hm, x_right_hm).
    """
    n = len(y)
    # Tło szacowane jako mediana całego sygnału
    baseline = statistics.median(y)
    i_max = max(range(n), key=lambda i: y[i])
    x_peak = x[i_max]
    y_peak = y[i_max]
    half_level = baseline + 0.5 * (y_peak - baseline)

    # Lewe przekroczenie poziomu połówkowego (z interpolacją liniową)
    x_left = x[0]
    for i in range(i_max, 0, -1):
        if y[i - 1] <= half_level <= y[i]:
            dy = y[i] - y[i - 1]
            frac = (half_level - y[i - 1]) / dy if dy != 0 else 0.5
            x_left = x[i - 1] + frac * (x[i] - x[i - 1])
            break

    # Prawe przekroczenie poziomu połówkowego
    x_right = x[-1]
    for i in range(i_max, n - 1):
        if y[i] >= half_level >= y[i + 1]:
            dy = y[i] - y[i + 1]
            frac = (y[i] - half_level) / dy if dy != 0 else 0.5
            x_right = x[i] + frac * (x[i + 1] - x[i])
            break

    fwhm = max(0.0, x_right - x_left)
    return x_peak, y_peak, fwhm, x_left, x_right


def estimate_hf_noise(y: Sequence[float]) -> float:
    """
    Estymacja szumu wysokoczęstotliwościowego z drugich różnic:
    std(y[i+1] - 2*y[i] + y[i-1]) / sqrt(6) — eliminuje wpływ lokalnego nachylenia sygnału.
    """
    if len(y) < 4:
        return 0.0
    d2 = [y[i + 1] - 2.0 * y[i] + y[i - 1] for i in range(1, len(y) - 1)]
    return statistics.stdev(d2) / math.sqrt(6.0)


# ---------------------------------------------------------------------------
# Generowanie skryptu gnuplot
# ---------------------------------------------------------------------------

def write_gnuplot_script(
    gp_path: Path,
    png_path: Path,
    raw_path: Path,
    savgol_path: Path,
    binned_path: Path,
    title_base: str,
    peak_x: float,
    peak_fwhm: float,
    x_min: float,
    x_max: float,
    flat_x0: float,
    flat_x1: float,
    window: int,
    polyorder: int,
    bin_width: float,
) -> None:
    """Tworzy 4-panelowy skrypt porównawczy gnuplot."""
    zoom_half = max(3.5 * peak_fwhm, 0.04 * (x_max - x_min))
    px0 = max(x_min, peak_x - zoom_half)
    px1 = min(x_max, peak_x + zoom_half)

    script = f"""# Skrypt porównawczy wygenerowany automatycznie przez filter_xy.py
set terminal pngcairo noenhanced font "Sans,11" size 1600,1100
set output "{png_path.name}"

set datafile separator ","
set grid lc rgb "#dddddd"
set key top right box opaque

set multiplot layout 2,2 title "{title_base} — Porównanie filtracji y(x)" font "Sans,14"

# --- Panel 1: Pełny zakres skanu ---
set title "1. Pełny zakres skanu (surowe vs Savitzky-Golay vs binowanie)"
set xlabel "X [V]"
set ylabel "Y [V]"
set xrange [{x_min:.6f}:{x_max:.6f}]
set autoscale y
plot "{raw_path.name}" skip 1 using 2:3 with lines lc rgb "#b0b0b0" lw 1 title "Surowe (po wycięciu powrotu)", \\
     "{savgol_path.name}" skip 1 using 1:2 with lines lc rgb "#d62728" lw 2 title "Savitzky-Golay (W={window}, p={polyorder})", \\
     "{binned_path.name}" skip 1 using 1:2 with points pt 7 ps 0.4 lc rgb "#1f77b4" title "Binowane (dX={bin_width*1000:.2f} mV)"

# --- Panel 2: Powiększenie głównego piku ---
set title "2. Zbliżenie na główny pik (test zniekształceń i słupki błędów SEM)"
set xlabel "X [V]"
set ylabel "Y [V]"
set xrange [{px0:.6f}:{px1:.6f}]
set autoscale y
plot "{raw_path.name}" skip 1 using 2:3 with lines lc rgb "#b8b8b8" lw 1 title "Surowe (zygzak ADC)", \\
     "{binned_path.name}" skip 1 using 1:2:3 with yerrorbars pt 7 ps 0.5 lc rgb "#1f77b4" lw 1.2 title "Binowane ± SEM", \\
     "{savgol_path.name}" skip 1 using 1:2 with lines lc rgb "#d62728" lw 2 title "Savitzky-Golay"

# --- Panel 3: Powiększenie fragmentu bazowego (likwidacja schodkowania) ---
set title "3. Zbliżenie na obszar tła (eliminacja oscylacji X-Y)"
set xlabel "X [V]"
set ylabel "Y [V]"
set xrange [{flat_x0:.6f}:{flat_x1:.6f}]
set autoscale y
plot "{raw_path.name}" skip 1 using 2:3 with lines lc rgb "#b8b8b8" lw 1 title "Surowe (zygzak ADC)", \\
     "{binned_path.name}" skip 1 using 1:2:3 with yerrorbars pt 7 ps 0.5 lc rgb "#1f77b4" lw 1.2 title "Binowane ± SEM", \\
     "{savgol_path.name}" skip 1 using 1:2 with lines lc rgb "#d62728" lw 2 title "Savitzky-Golay"

# --- Panel 4: Reszty (y_raw - y_savgol) ---
set title "4. Reszty (Y_surowe - Y_Savitzky-Golay) — test braku biasu"
set xlabel "X [V]"
set ylabel "Reszta dY [V]"
set xrange [{x_min:.6f}:{x_max:.6f}]
set autoscale y
plot 0 with lines lc rgb "#444444" dt 2 notitle, \\
     "{savgol_path.name}" skip 1 using 1:4 with points pt 7 ps 0.25 lc rgb "#2ca02c" title "Reszty dY"

unset multiplot
"""
    gp_path.write_text(script, encoding="utf-8")


# ---------------------------------------------------------------------------
# Główny przebieg programu
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(
        description="Naukowa filtracja pomiarów X-Y (Savitzky-Golay + binowanie z SEM) i porównanie w gnuplot."
    )
    parser.add_argument("input_csv", help="Ścieżka do pliku wejściowego CSV (np. skan2.csv)")
    parser.add_argument(
        "--window", type=int, default=31,
        help="Szerokość okna Savitzky'ego-Golaya (liczba nieparzysta próbek, domyślnie: 31)",
    )
    parser.add_argument(
        "--polyorder", type=int, default=3,
        help="Stopień wielomianu Savitzky'ego-Golaya (domyślnie: 3)",
    )
    parser.add_argument(
        "--bin-width", type=float, default=None,
        help="Szerokość binu osi X [V] (domyślnie: automatycznie ~1.5 * LSB)",
    )
    parser.add_argument(
        "--x-mode", choices=["auto", "linear", "savgol", "raw"], default="auto",
        help="Sposób rekonstrukcji osi X (domyślnie: auto)",
    )
    parser.add_argument("--t-min", type=float, default=None, help="Ręczny początek skanu (kolumna t)")
    parser.add_argument("--t-max", type=float, default=None, help="Ręczny koniec skanu (kolumna t)")
    parser.add_argument("--out-dir", type=str, default=None, help="Katalog wyjściowy (domyślnie obok pliku)")
    parser.add_argument("--gnuplot-bin", type=str, default=None, help="Ścieżka do pliku binarnego gnuplot")
    parser.add_argument("--no-plot", action="store_true", help="Nie uruchamiaj gnuplot (zapisz tylko .gp)")

    args = parser.parse_args()

    in_path = Path(args.input_csv).resolve()
    if not in_path.exists():
        print(f"BŁĄD: Plik nie istnieje: {in_path}", file=sys.stderr)
        return 1

    if args.window % 2 == 0 or args.window < 3:
        print("BŁĄD: --window musi być liczbą nieparzystą >= 3.", file=sys.stderr)
        return 1

    out_dir = Path(args.out_dir).resolve() if args.out_dir else in_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = in_path.stem

    # 1. Wczytanie danych
    t_all, x_all, y_all, has_time = load_csv(in_path)
    q_x = estimate_quantization_step(x_all)
    q_y = estimate_quantization_step(y_all)

    # 2. Wycięcie właściwego skanu
    if args.t_min is not None or args.t_max is not None:
        t_lo = args.t_min if args.t_min is not None else t_all[0]
        t_hi = args.t_max if args.t_max is not None else t_all[-1]
        indices = [i for i, ti in enumerate(t_all) if t_lo <= ti <= t_hi]
        if len(indices) < 10:
            print("BŁĄD: Za mało punktów w podanym zakresie --t-min / --t-max.", file=sys.stderr)
            return 1
        i_start, i_end = indices[0], indices[-1]
        direction = 1 if x_all[i_end] >= x_all[i_start] else -1
    else:
        i_start, i_end, direction = detect_active_scan(t_all, x_all, q_x)

    t = t_all[i_start:i_end + 1]
    x_raw = x_all[i_start:i_end + 1]
    y_raw = y_all[i_start:i_end + 1]

    # Jeśli skan był malejący, odwracamy kolejność, aby x rosło monotonicznie (funkcja y(x))
    if direction == -1:
        t = list(reversed(t))
        x_raw = list(reversed(x_raw))
        y_raw = list(reversed(y_raw))

    # 3. Rekonstrukcja osi X
    a_lin, b_lin, r2_lin, resid_x_std = linear_regression(t, x_raw)
    x_mode_used = args.x_mode
    if x_mode_used == "auto":
        # Jeśli rampa x(t) jest liniowa z błędem porównywalnym z szumem kwantyzacji
        if r2_lin >= 0.9999 and (q_x == 0 or resid_x_std <= 2.0 * q_x):
            x_mode_used = "linear"
        else:
            x_mode_used = "savgol"

    if x_mode_used == "linear":
        x_est = [a_lin + b_lin * ti for ti in t]
    elif x_mode_used == "savgol":
        x_win = min(len(x_raw) if len(x_raw) % 2 == 1 else len(x_raw) - 1, max(51, args.window * 3))
        if x_win % 2 == 0:
            x_win -= 1
        x_est = savgol_filter(x_raw, x_win, polyorder=2)
    else:
        x_est = list(x_raw)

    # Zapewnienie rosnącej kolejności po x_est (gwarancja jednoznacznej funkcji y(x))
    order = sorted(range(len(x_est)), key=lambda i: x_est[i])
    t = [t[i] for i in order]
    x_raw = [x_raw[i] for i in order]
    x_est = [x_est[i] for i in order]
    y_raw = [y_raw[i] for i in order]

    # 4. Filtracja Savitzky'ego-Golaya na Y
    y_sg = savgol_filter(y_raw, args.window, args.polyorder)
    residuals = [yr - ys for yr, ys in zip(y_raw, y_sg)]

    # 5. Binowanie po osi X z niepewnością SEM
    if args.bin_width is not None:
        bin_width = args.bin_width
    else:
        # Domyślnie ~1.5 * LSB (albo ~1/400 zakresu, jeśli brak kwantyzacji)
        x_span = x_est[-1] - x_est[0]
        bin_width = max(1.5 * q_x, x_span / 600.0) if q_x > 0 else x_span / 400.0

    binned = bin_xy(x_est, y_raw, bin_width)
    xb = [row[0] for row in binned]
    yb = [row[1] for row in binned]

    # 6. Zapis plików wyjściowych
    raw_out = out_dir / f"{stem}_raw_trimmed.csv"
    sg_out = out_dir / f"{stem}_savgol.csv"
    bin_out = out_dir / f"{stem}_binned.csv"
    gp_out = out_dir / f"{stem}_compare.gp"
    png_out = out_dir / f"{stem}_compare.png"

    with raw_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t", "x_raw", "y_raw"])
        for ti, xr, yr in zip(t, x_raw, y_raw):
            w.writerow([f"{ti:.6f}", f"{xr:.6f}", f"{yr:.6f}"])

    with sg_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_est", "y_savgol", "y_raw", "residual", "t"])
        for xe, ys, yr, res, ti in zip(x_est, y_sg, y_raw, residuals, t):
            w.writerow([f"{xe:.6f}", f"{ys:.6f}", f"{yr:.6f}", f"{res:.6f}", f"{ti:.6f}"])

    with bin_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_mean", "y_mean", "y_sem", "y_std", "y_median", "n_samples"])
        for xm, ym, ysem, ystd, ymed, cnt in binned:
            w.writerow([f"{xm:.6f}", f"{ym:.6f}", f"{ysem:.6f}", f"{ystd:.6f}", f"{ymed:.6f}", cnt])

    # 7. Diagnostyka naukowa
    pk_raw = measure_main_peak(x_est, y_raw)
    pk_sg = measure_main_peak(x_est, y_sg)
    pk_bin = measure_main_peak(xb, yb)

    area_raw = trapz_integral(x_est, y_raw)
    area_sg = trapz_integral(x_est, y_sg)
    area_bin = trapz_integral(xb, yb)

    res_mean = statistics.mean(residuals)
    res_std = statistics.stdev(residuals)
    res_max = max(abs(r) for r in residuals)
    hf_raw = estimate_hf_noise(y_raw)
    hf_sg = estimate_hf_noise(y_sg)

    # Znajdź spokojny fragment (o najmniejszej zmienności) do Panelu 3
    x_min, x_max = x_est[0], x_est[-1]
    flat_width = 0.08 * (x_max - x_min)
    best_flat_var = float("inf")
    flat_x0 = x_min + 0.65 * (x_max - x_min)
    for frac in [0.25, 0.45, 0.60, 0.72, 0.82]:
        c0 = x_min + frac * (x_max - x_min)
        c1 = c0 + flat_width
        seg = [yi for xi, yi in zip(x_est, y_raw) if c0 <= xi <= c1]
        if len(seg) >= 50:
            v = statistics.stdev(seg)
            if v < best_flat_var:
                best_flat_var = v
                flat_x0 = c0
    flat_x1 = min(x_max, flat_x0 + flat_width)

    write_gnuplot_script(
        gp_path=gp_out,
        png_path=png_out,
        raw_path=raw_out,
        savgol_path=sg_out,
        binned_path=bin_out,
        title_base=in_path.name,
        peak_x=pk_sg[0],
        peak_fwhm=pk_sg[2],
        x_min=x_min,
        x_max=x_max,
        flat_x0=flat_x0,
        flat_x1=flat_x1,
        window=args.window,
        polyorder=args.polyorder,
        bin_width=bin_width,
    )

    # 8. Raport tekstowy
    print("=" * 72)
    print(f"RAPORT FILTRACJI: {in_path.name}")
    print("=" * 72)
    print(f"Wczytano próbek:        {len(x_all)} (krok ADC: dX={q_x*1000:.3f} mV, dY={q_y*1000:.3f} mV)")
    print(f"Aktywny skan:           indeksy [{i_start}..{i_end}] ({len(x_raw)} próbek, odrzucono {len(x_all)-len(x_raw)})")
    if has_time:
        print(f"Zakres czasu skanu:     t = {min(t):.2f} s .. {max(t):.2f} s")
    print(f"Zakres osi X:           {x_min:.5f} V .. {x_max:.5f} V")
    print(f"Liniowość rampy x(t):   R^2 = {r2_lin:.7f}, sigma_reszt = {resid_x_std*1000:.3f} mV")
    print(f"Rekonstrukcja osi X:    tryb '{x_mode_used}'")
    print("-" * 72)
    print("PORÓWNANIE GŁÓWNEGO PIKU I CAŁKI (kontrola braku zniekształceń):")
    print(f"  {'Metoda':<22} {'x_max [V]':>10} {'y_max [V]':>10} {'FWHM [mV]':>11} {'Całka [V^2]':>12}")
    print(f"  {'Surowe (wycięte)':<22} {pk_raw[0]:>10.5f} {pk_raw[1]:>10.4f} {pk_raw[2]*1000:>11.2f} {area_raw:>12.5f}")
    print(f"  {'Savitzky-Golay':<22} {pk_sg[0]:>10.5f} {pk_sg[1]:>10.4f} {pk_sg[2]*1000:>11.2f} {area_sg:>12.5f}")
    print(f"  {'Binowane (SEM)':<22} {pk_bin[0]:>10.5f} {pk_bin[1]:>10.4f} {pk_bin[2]*1000:>11.2f} {area_bin:>12.5f}")
    peak_diff_pct = 100.0 * (pk_sg[1] - pk_raw[1]) / pk_raw[1] if pk_raw[1] else 0.0
    area_diff_pct = 100.0 * (area_sg - area_raw) / area_raw if area_raw else 0.0
    print(f"  Zmiana wysokości piku (SavGol vs surowe): {peak_diff_pct:+.3f}% | zmiana całki: {area_diff_pct:+.4f}%")
    if abs(peak_diff_pct) > 1.5:
        print("  [UWAGA] Wysokość piku zmieniła się o >1.5% — rozważ zmniejszenie --window.")
    print("-" * 72)
    print("STATYSTYKA SZUMU I RESZT (y_raw - y_savgol):")
    print(f"  Średnia reszt (bias):   {res_mean*1000:+.4f} mV (powinno być ~0)")
    print(f"  Std reszt (sigma):      {res_std*1000:.3f} mV | max |reszta|: {res_max*1000:.3f} mV")
    print(f"  Szum HF (d2/sqrt6):     surowe = {hf_raw*1000:.3f} mV -> SavGol = {hf_sg*1000:.4f} mV")
    print(f"  Binowanie:              {len(binned)} binów (dX = {bin_width*1000:.3f} mV, mediana próbek/bin = {statistics.median([r[5] for r in binned]):.0f})")
    print("-" * 72)
    print("ZAPISANE PLIKI:")
    print(f"  Savitzky-Golay CSV:     {sg_out}")
    print(f"  Binowane (SEM) CSV:     {bin_out}")
    print(f"  Surowe (wycięte) CSV:   {raw_out}")
    print(f"  Skrypt gnuplot:         {gp_out}")

    # 9. Opcjonalne uruchomienie gnuplot
    if not args.no_plot:
        gp_bin = args.gnuplot_bin or shutil.which("gnuplot")
        if gp_bin:
            res = subprocess.run([gp_bin, gp_out.name], cwd=str(out_dir), capture_output=True, text=True)
            if res.returncode == 0:
                print(f"  Wykres PNG:             {png_out}")
            else:
                print(f"  [BŁĄD gnuplot]: {res.stderr.strip()}", file=sys.stderr)
        else:
            print("  (gnuplot nie znaleziony w PATH — wygeneruj wykres poleceniem:)")
            print(f'    gnuplot "{gp_out.name}"')
            print(f'    # albo na NixOS: nix-shell -p gnuplot --run "gnuplot {gp_out.name}"')
    print("=" * 72)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
