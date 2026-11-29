# Filtracja wyników pomiarowych do gładkiej funkcji $y(x)$

Analiza pliku `skan2.csv` wykazała dwie przyczyny oscylacji:

1. **Kwantyzacja ADC + szum $\pm 1\text{ LSB}$:**
   Kanały X i Y mają dyskretny skok ok. **$3{,}75\text{ mV}$** (zakres `50 V` w Analog Discovery 2), a próbkowanie to $100\text{ Hz}$. Na jeden poziom kwantowy osi X przypada mediana **22 próbek**, a na granicy poziomów wartość X przeskakuje w przód i w tył (`dx > 0`: 1501 razy, `dx < 0`: 791 razy). Łączenie próbek linią rysuje więc gęste zygzaki w lewo i w prawo.
2. **Postój przed startem i powrót (flyback) na końcu:**
   * $t = 0\text{–}2{,}84\text{ s}$: $x$ stoi w miejscu ($\approx 0{,}003\text{ V}$).
   * $t = 2{,}85\text{–}163{,}03\text{ s}$: **właściwy skan** ($x$ rośnie z $0{,}003\text{ V}$ do $2{,}678\text{ V}$).
   * $t > 163{,}03\text{ s}$: gwałtowny powrót do zera (w ~30 ms) i prawie **10 900 próbek** postoju przy $x \approx 0$, co rysuje linię powrotną przez cały wykres i pionowy słupek przy zerze.

#### Jak to poprawnie opracować naukowo (bez fałszowania pików)?

W `skan2.csv` są wyraźne piki (np. przy $x \approx 0{,}918\text{ V}$ o $\text{FWHM} \approx 0{,}030\text{ V}$, czyli ~180 próbek), więc **należy unikać zwykłej średniej kroczącej o dużym oknie oraz agresywnych splajnów**, bo obniżają i poszerzają piki.

##### 1. Najprościej — w samym `gnuplot` (`smooth unique`)
`smooth unique` sortuje punkty po $x$ i **uśrednia wszystkie $y$ o dokładnie tej samej wartości $x$**. Zamienia to dane w jednoznaczną funkcję $y(x)$ i zmniejsza szum o czynnik $\sim\sqrt{22} \approx 4{,}7\times$, **nie rozmywając sąsiednich kanałów X**:

```gnuplot
set datafile separator ","
set grid
set xlabel "X [V]"
set ylabel "Y [V]"

# Wycinamy tylko właściwy skan (kolumna 1 to czas t w sekundach)
plot "skan2.csv" using ($1>=2.85 && $1<=163.03 ? $2 : 1/0):3 smooth unique with lines title "y(x) uśrednione po X"
```

##### 2. Najdokładniejsze estymatory naukowe (w Pythonie)

W kolumnie 1 zapisany jest **czas $t$**, a w trakcie właściwego skanu rampa $x(t)$ w `skan2.csv` jest znakomicie liniowa:
$$x(t) \approx -0{,}0415 + 0{,}01667 \cdot t \quad (\text{odchylenie reszt } \sigma \approx 1{,}7\text{ mV}, \text{ czyli na poziomie kwantyzacji})$$

Daje to trzy naukowo poprawne metody (można je łączyć):

1. **Rekonstrukcja monotonicznej osi $\hat{x}(t)$:**
   * Gdy skan $x(t)$ jest fizycznie liniowy → zastąpienie skwantowanego $x$ dopasowaniem liniowym $\hat{x}(t) = a + b t$ daje **sub-kwantową rozdzielczość X** i gwarantuje ścisłą monotoniczność.
   * Gdy skan może być lekko nieliniowy → wygładzenie $x(t)$ **filtrem Savitzky'ego–Golaya** (wielomian 1. lub 2. stopnia, szerokie okno).
2. **Filtr Savitzky'ego–Golaya na $y(t)$ (złoty standard w spektroskopii):**
   * Lokalnie dopasowuje wielomian (np. 3. stopnia) w oknie o szerokości wyraźnie mniejszej niż FWHM najwęższego piku.
   * Zachowuje wysokość piku, szerokość (FWHM), pole powierzchni i pozycję maksimum (z zerowym przesunięciem fazowym).
3. **Binowanie po $x$ z estymacją niepewności (do dopasowań / publikacji):**
   * Podział osi $x$ na równe przedziały $\Delta x$ i wyznaczenie dla każdego binu średniej $\bar{y}_i$ (oraz mediany) i błędu standardowego średniej $\text{SEM}_i = s_i / \sqrt{n_i}$.
   * Taki plik `(x, y_mean, y_sem)` można rysować w `gnuplot` ze słupkami błędów (`with yerrorbars`) i używać w dopasowaniach ważonych ($1/\sigma_i^2$).

##### Wskazówka pomiarowa na przyszłość (Analog Discovery 2)

W plikach `scan_xy_*.csv` widać `Range=50.0V`, podczas gdy sygnał X mieści się w $0\text{–}2{,}7\text{ V}$. Analog Discovery 2 ma drugi sprzętowy zakres wejściowy **±2,5 V (5 Vpp)** — przełączenie kanału X na niski zakres (o ile nie przekracza 2,5 V lub przy lekkim stłumieniu) zwiększa rozdzielczość ADC **ok. 10-krotnie** (krok $\approx 0{,}32\text{ mV}$ zamiast $3{,}75\text{ mV}$).

---

# Przygotowanie skryptu filtrującego i wykonanie porównania

Przygotowano skrypt [`filter_xy.py`](filter_xy.py) (czysta biblioteka standardowa Pythona, bez zewnętrznych zależności) i uruchomiono go na `skan2.csv`.

#### Funkcjonalność [`filter_xy.py`](filter_xy.py)

1. **Wczytuje dowolny CSV** (3-kolumnowe `t,x,y` oraz 2-kolumnowe `x,y`, ignoruje komentarze `#` i nagłówki).
2. **Automatycznie wycina aktywny skan** (`detect_active_scan`) — odrzuca postój przed startem, szybki powrót (flyback) oraz postój na końcu.
3. **Rekonstruuje ściśle monotoniczną oś $\hat{x}$:** w trybie `auto` sprawdza liniowość $x(t)$ (dla `skan2.csv`: $R^2 = 0{,}9999951$, $\sigma_{\text{reszt}} = 1{,}71\text{ mV}$) i stosuje regresję liniową; dla nieliniowych skanów automatycznie przełącza się na wygładzanie Savitzky'ego–Golaya.
4. **Liczy dwie komplementarne estymacje $y(x)$:**
   * **Savitzky–Golay** (`W=31`, wielomian st. `3`) → `skan2_savgol.csv` (`x_est, y_savgol, y_raw, residual, t`)
   * **Binowanie po osi X z niepewnością SEM** ($\Delta x \approx 1{,}5\text{ LSB} = 5{,}63\text{ mV}$) → `skan2_binned.csv` (`x_mean, y_mean, y_sem, y_std, y_median, n_samples`)
5. **Generuje 4-panelowe porównanie w gnuplot:** `skan2_compare.gp` oraz `skan2_compare.png` (pełny zakres, zbliżenie na główny pik z błędami $\pm\text{SEM}$, zbliżenie na tło i wykres reszt `Y_surowe - Y_Savitzky-Golay`).

#### Wyniki porównania dla `skan2.csv`

* **Wycięty skan:** $t = 2{,}62\text{–}163{,}03\text{ s}$ (zachowano $16\,042$ z $27\,187$ próbek).
* **Kontrola braku zniekształceń głównego piku i całki:**

| Metoda | $x_{\max}$ [V] | $y_{\max}$ [V] | FWHM [mV] | Całka $\int y\,dx$ [$\text{V}^2$] |
| :--- | :---: | :---: | :---: | :---: |
| Surowe (wycięte) | `0.92111` | `5.5488` | `30.06` | `3.32083` |
| **Savitzky–Golay (`W=31, p=3`)** | **`0.92111`** | **`5.4873`** | **`30.25`** | **`3.32083`** |
| Binowane ($\Delta x = 5{,}63\text{ mV}$) | `0.92253` | `5.3453` | `30.99` | `3.31638` |

* **Szum HF ($\Delta^2 y / \sqrt{6}$):** spadek z `1.792 mV` do `0.238 mV` (~$7{,}5\times$ mniej szumu), **brak przesunięcia pozycji piku** i **zerowy bias reszt** (`+0.0008 mV`, zmiana całki `-0.0001%`).

![Porównanie filtracji skan2.csv](skan2_compare.png)

#### Przykłady użycia

```bash
# Domyślne uruchomienie (z gnuplot dostępnym w PATH, np. w nix-shell -p gnuplot)
python3 filter_xy.py inny_plik.csv

# Większe wygładzenie (szersze okno Savitzky-Golay i szersze biny)
python3 filter_xy.py skan2.csv --window 51 --bin-width 0.0075

# Gdy rampa x(t) w innym pomiarze nie jest liniowa:
python3 filter_xy.py inny_plik.csv --x-mode savgol

# Rysowanie samego czystego wykresu y(x) w gnuplot z wygenerowanego CSV:
gnuplot -p -e 'set datafile separator ","; set grid; plot "skan2_savgol.csv" skip 1 using 1:2 with lines title "y(x)"'

# Wygenerowanie wykresu PNG na NixOS (gdy gnuplot nie jest w domyślnym PATH):
nix-shell -p gnuplot --run "gnuplot skan2_compare.gp"
```
