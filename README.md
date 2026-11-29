# ad2_xy_recorder
Analog Discovery 2 used to create X-Y recorder 0-10 V in both channels. Developed in Python and QT6 with Gemini help.

# Rejestrator X-Y dla Analog Discovery 2 w Pythonie (PyQt6 + PyQtGraph + WaveForms SDK)

## Parametry akwizycji dla Analog Discovery 2 (0–10 V, 1 Hz – 1 kHz)

W metodzie `AD2AcquisitionWorker._configure_ad2` zastosowano optymalną konfigurację sprzętową przetworników AD2:

1. **Filtr uśredniający (`filterAverage` zamiast `filterDecimate`)**:
   Przetwornik ADC w Analog Discovery 2 pracuje zawsze z zegarem **100 MS/s (14 bitów)**. Przy częstotliwości próbkowania $f_s \in [1\text{ Hz}, 1\text{ kHz}]$ włączenie `filterAverage` sprawia, że układ FPGA w AD2 uśrednia od **100 000 do 100 000 000 próbek sprzętowych** na każdy pojedynczy punkt pomiarowy. Daje to:
   - całkowite wyeliminowanie szumu wysokoczęstotliwościowego oraz aliasingu (filtr *sinc*),
   - podniesienie efektywnej rozdzielczości (ENOB) powyżej nominalnych 14 bitów.
2. **Zakres napięciowy `50 V pk-pk` (niski zysk) i sprzężenie `DC`**:
   AD2 posiada dwa sprzętowe zakresy wejściowe: $\pm 2{,}5\text{ V}$ (`5 V pk-pk`) oraz $\pm 25\text{ V}$ (`50 V pk-pk`). Ponieważ spodziewane napięcie dochodzi do **10 V** (czyli ma rozpiętość $10\text{ V pk-pk} > 5\text{ V pk-pk}$), konieczne jest przełączenie tłumika na zakres `50 V`, aby uniknąć obcięcia sygnału powyżej $5\text{ V}$.
3. **Tryb `acqmodeRecord` (ciągłe strumieniowanie FIFO przez USB)**:
   Zamiast pojedynczych zrzutów bufora (`acqmodeSingle`), dane są przesyłane strumieniowo bez martwych przerw czasowych i na bieżąco zapisywane na dysk oraz rysowane na wykresie.

---

## Funkcje panelu graficznego (`XYRecorderWindow`)
- **Główny wykres X-Y** (CH2 w funkcji CH1) z zaznaczonym oknem `0 – 10 V` oraz wyróżnionym kursorem bieżącej pozycji („pióro” rejestratora).
- **Dolny wykres czasowy $X(t), Y(t)$** do jednoczesnej kontroli obu kanałów w funkcji czasu.
- **Nastawa częstotliwości od 1 Hz do 1000 Hz** (z dokładnym polem numerycznym oraz szybkimi przyciskami `1 Hz`, `10 Hz`, `100 Hz`, `1 kHz`).
- **Zapis danych do pliku CSV**:
  - automatyczny strumieniowy zapis na żywo w trakcie pomiaru (`scan_xy_YYYYMMDD_HHMMSS.csv`),
  - ręczny przycisk eksportu aktualnego wykresu do wskazanego pliku CSV.
- **Tryb symulacji**: jeśli na komputerze nie ma jeszcze zainstalowanego sterownika `libdwf.so` lub AD2 nie jest podłączone do USB, program automatycznie przełącza się w tryb symulacji (generuje przebieg Lissajous w zakresie 0–10 V), dzięki czemu od razu można przetestować działanie GUI.

---

## Instrukcja uruchomienia pod Linuksem

1. **Zainstaluj biblioteki Pythona** (najlepiej w wirtualnym środowisku `venv`):
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   pip install -r requirements.txt
   ```
2. **Upewnij się, że masz zainstalowane sterowniki Digilent** (dla komunikacji ze sprzętem AD2):
   - Pakiety **Digilent Adept Runtime** (`digilent.adept.runtime`) oraz **Digilent WaveForms** (`digilent.waveforms`), które instalują w systemie bibliotekę `/usr/lib/libdwf.so`.
3. **Uruchom program**:
   ```bash
   python3 ad2_xy_recorder.py
   ```
