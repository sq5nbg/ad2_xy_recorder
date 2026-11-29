#!/usr/bin/env python3
"""
Rejestrator X-Y dla Digilent Analog Discovery 2 (Linux / Windows)
-----------------------------------------------------------------
Parametry pomiarowe zoptymalizowane dla sygnałów 0 - 10 V oraz pasma 1 Hz - 1 kHz:
- Tryb akwizycji: Record (strumieniowanie ciągłe przez USB bez luk)
- Filtr próbkowania: FilterAverage (nadpróbkowanie uśredniające z 100 MHz ADC -> eliminacja szumu i aliasingu, wzrost ENOB z 14 do ~16 bitów)
- Zakres wejściowy: 50 V pk-pk (niski zysk wzmacniacza wejściowego dla napięć > 5 V)
  * Uwaga sprzętowa AD2: Przy niskim zysku (Range > 5 V) sprzętowe przesunięcie offsetu
    w AD2 ma ograniczony zakres, dlatego używamy natywnego zakresu 50V, który bezpiecznie
    obejmuje przedział 0 - 10 V bez przesterowania.
- Sprzężenie: DC (FDwfAnalogInChannelCouplingSet -> DwfAnalogCouplingDC)
"""

import sys
import os
import time
import csv
import math
import ctypes
from datetime import datetime
from typing import Optional, Tuple

import numpy as np
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QFont, QAction
from PyQt6.QtWidgets import (
    QApplication,
    QMainWindow,
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QFormLayout,
    QGroupBox,
    QPushButton,
    QDoubleSpinBox,
    QSpinBox,
    QComboBox,
    QCheckBox,
    QLabel,
    QFileDialog,
    QMessageBox,
    QStatusBar,
    QSplitter,
)
import pyqtgraph as pg
from PyQt6.QtGui import QIcon

import filter_xy

# ============================================================================
# Stałe z Digilent WaveForms SDK (dwf.h)
# ============================================================================
DwfStateReady = ctypes.c_ubyte(0)
DwfStateConfig = ctypes.c_ubyte(4)
DwfStatePrefill = ctypes.c_ubyte(5)
DwfStateArmed = ctypes.c_ubyte(1)
DwfStateWait = ctypes.c_ubyte(7)
DwfStateTriggered = ctypes.c_ubyte(3)
DwfStateRunning = ctypes.c_ubyte(3)
DwfStateDone = ctypes.c_ubyte(2)

acqmodeSingle = ctypes.c_int(0)
acqmodeScanShift = ctypes.c_int(1)
acqmodeScanScreen = ctypes.c_int(2)
acqmodeRecord = ctypes.c_int(3)

filterDecimate = ctypes.c_int(0)
filterAverage = ctypes.c_int(1)
filterMinMax = ctypes.c_int(2)

DwfAnalogCouplingDC = ctypes.c_int(0)
DwfAnalogCouplingAC = ctypes.c_int(1)

trigsrcNone = ctypes.c_ubyte(0)


def load_dwf_library():
    """Ładuje bibliotekę libdwf.so (Linux/NixOS) lub dwf.dll (Windows)."""
    if sys.platform.startswith("win"):
        return ctypes.cdll.dwf
    elif sys.platform.startswith("darwin"):
        return ctypes.cdll.LoadLibrary("/Library/Frameworks/dwf.framework/dwf")
    else:
        # 1. Sprawdź zmienną środowiskową LIBDWF_PATH (ustawianą np. w flake.nix)
        env_path = os.environ.get("LIBDWF_PATH")
        if env_path and os.path.exists(env_path):
            return ctypes.cdll.LoadLibrary(env_path)

        # 2. Sprawdź standardowe ścieżki NixOS oraz FHS Linux
        user = os.environ.get("USER", "")
        candidate_paths = [
            "libdwf.so",
            "/run/current-system/sw/lib/libdwf.so",
            os.path.expanduser("~/.nix-profile/lib/libdwf.so"),
            f"/etc/profiles/per-user/{user}/lib/libdwf.so",
            "/usr/lib/libdwf.so",
            "/usr/local/lib/libdwf.so",
        ]
        last_err = None
        for path in candidate_paths:
            try:
                return ctypes.cdll.LoadLibrary(path)
            except OSError as err:
                last_err = err
        raise last_err if last_err else OSError("Nie znaleziono biblioteki libdwf.so")


# ============================================================================
# Detektor końca skanu rampy X – detekcja gwałtownego spadku (urwiska / cliff drop)
# ============================================================================
class RampEndDetector:
    """
    Zoptymalizowany detektor końca skanu na podstawie analizy rzeczywistych przebiegów
    (np. scan_xy_20261120_100737.csv, scan_xy_20261120_100622.csv, scan_xy_20261120_094428.csv):

    Charakterystyka rzeczywistego skanu:
    - Podczas właściwego pomiaru napięcie X narasta powoli (rampa od ~0 V do dowolnego X_max,
      np. 0.8 V, 2.68 V, 8 V itp.), a szum próbka-do-próbki wynosi zaledwie ~3.75 mV.
    - Na końcu skanu następuje GWAŁTOWNY SPADEK napięcia X do ~0 V w ciągu 1–2 próbek (10–20 ms),
      np. w scan_xy_20261120_100737.csv:
        [16304] t=163.04s: X = 2.67446 V
        [16305] t=163.05s: X = 1.04211 V  (dX = -1.632 V w 10 ms!)
        [16306] t=163.06s: X = 0.00265 V  (dX = -1.039 V w 10 ms!)

    Działanie algorytmu z buforem podglądu (Lookahead Buffer):
    1. Próbki przechodzą przez krótki bufor opóźniający (`lookahead_size`), dzięki czemu
       w momencie wykrycia i potwierdzenia gwałtownego spadku program UCINA dane dokładnie
       na ostatniej próbce przed rozpoczęciem spadku (na szczycie rampy).
       Dzięki temu na wykresie X-Y oraz w pliku CSV nie zapisuje się pionowa/skośna kreska
       powrotu do (0, Y) ani tysiące próbek "martwego ogona" przy X = 0 V!
    2. Odporność na pojedyncze szpilki zakłóceń (glitches):
       Spadek musi utrzymać się przez `confirm_samples` kolejnych próbek – pojedyncza
       zakłócona próbka, po której sygnał wraca na rampę, jest ignorowana.
    3. Niezależność od napięcia końcowego skanu:
       Kryterium spadku jest adaptacyjne (spadek o >= 45% osiągniętego maksimum `peak_x`
       LUB gwałtowny skok ujemny o `min_drop_v` z powrotem w pobliże `zero_threshold_v`).
    """

    def __init__(
        self,
        sample_rate_hz: float,
        min_peak_v: float = 0.30,
        zero_threshold_v: float = 0.15,
        drop_ratio: float = 0.45,
    ):
        self.sample_rate_hz = sample_rate_hz
        self.min_peak_v = max(0.08, min_peak_v)
        self.zero_threshold_v = max(0.02, zero_threshold_v)
        self.drop_ratio = float(np.clip(drop_ratio, 0.20, 0.85))

        # Krótkie okno medianowe (3 lub 5 próbek) do śledzenia prawdziwego szczytu bez szpilek
        self.med_win = 5 if sample_rate_hz >= 20.0 else 3
        # Liczba kolejnych próbek potwierdzających, że gwałtowny spadek to koniec skanu, a nie 1-próbkowy glitch
        self.confirm_samples = int(np.clip(round(0.04 * sample_rate_hz), 2, 12))

        self._med_buf = []
        # Bufor wstrzymanych próbek (t, x, y) czekających na potwierdzenie, że nie są częścią spadku końcowego
        self._pending_samples = []

        self.armed = False
        self.peak_x = -math.inf
        self._falling_count = 0

    def process_samples(
        self, arr_t: np.ndarray, arr_x: np.ndarray, arr_y: np.ndarray
    ) -> Tuple[bool, np.ndarray, np.ndarray, np.ndarray, str]:
        """
        Przetwarza paczkę próbek (t, x, y).
        Zwraca: (czy_koniec_skanu, zatwierdzone_t, zatwierdzone_x, zatwierdzone_y, komunikat).
        Gdy wykryty zostanie gwałtowny spadek końcowy, próbki należące do samego spadku
        są odrzucane, tak aby skan kończył się czysto na szczycie X_max.
        """
        safe_t = []
        safe_x = []
        safe_y = []

        for t_val, x_val, y_val in zip(arr_t, arr_x, arr_y):
            xf = float(x_val)
            self._med_buf.append(xf)
            if len(self._med_buf) > self.med_win:
                self._med_buf.pop(0)

            x_smooth = float(np.median(self._med_buf))

            # Uzbrojenie detektora po osiągnięciu minimalnego napięcia skanu (domyślnie 0.30 V)
            if not self.armed:
                if x_smooth > self.peak_x:
                    self.peak_x = x_smooth
                if self.peak_x >= self.min_peak_v:
                    self.armed = True
                safe_t.append(float(t_val))
                safe_x.append(xf)
                safe_y.append(float(y_val))
                continue

            # Sprawdzenie czy bieżąca próbka zaczęła gwałtowny spadek (urwisko) poniżej szczytu peak_x:
            # 1) Próbkę uznajemy za "podejrzaną o spadek" (wstrzymaną w _pending_samples), gdy spadnie
            #    o co najmniej max(0.08 V, 10% peak_x) poniżej osiągniętego szczytu.
            #    (Podczas normalnego wzrostu rampy w AD2 maksymalny szum w dół to zaledwie ~0.004 - 0.015 V).
            # 2) Koniec skanu potwierdzamy, gdy spadek przekroczy 45% peak_x (lub zejdzie do <= zero_threshold_v)
            #    i utrzyma się przez confirm_samples próbek.
            drop_from_peak = self.peak_x - xf
            is_beginning_drop = drop_from_peak >= max(0.08, self.peak_x * 0.10)
            is_deep_cliff = (drop_from_peak >= max(0.15, self.peak_x * self.drop_ratio)) or (
                (xf <= self.zero_threshold_v) and (drop_from_peak >= 0.12)
            )

            if is_beginning_drop:
                # Wstrzymaj próbkę w buforze _pending_samples (nie rysuj i nie zapisuj jej jeszcze do CSV)
                self._pending_samples.append((float(t_val), xf, float(y_val)))
                if is_deep_cliff:
                    self._falling_count += 1

                if self._falling_count >= self.confirm_samples:
                    # Potwierdzono gwałtowny spadek końcowy!
                    # Odrzucamy wszystkie wstrzymane próbki zbocza opadającego (_pending_samples),
                    # dzięki czemu ostatnim punktem skanu jest czysty szczyt tuż przed załamaniem napięcia X.
                    self._pending_samples.clear()
                    reason = (
                        f"Wykryto gwałtowny spadek X na końcu skanu: "
                        f"X_max = {self.peak_x:.4f} V -> spadek do {xf:.4f} V (ucięto zbocze powrotne)."
                    )
                    return (
                        True,
                        np.array(safe_t, dtype=np.float64),
                        np.array(safe_x, dtype=np.float64),
                        np.array(safe_y, dtype=np.float64),
                        reason,
                    )
            else:
                # Brak spadku (normalny wzrost rampy) lub powrót po 1-próbkowym zakłóceniu
                if self._pending_samples:
                    for pt_t, pt_x, pt_y in self._pending_samples:
                        safe_t.append(pt_t)
                        safe_x.append(pt_x)
                        safe_y.append(pt_y)
                    self._pending_samples.clear()
                self._falling_count = 0

                if x_smooth > self.peak_x:
                    self.peak_x = x_smooth

                safe_t.append(float(t_val))
                safe_x.append(xf)
                safe_y.append(float(y_val))

        return (
            False,
            np.array(safe_t, dtype=np.float64),
            np.array(safe_x, dtype=np.float64),
            np.array(safe_y, dtype=np.float64),
            "",
        )


def trim_completed_scan_arrays(
    arr_t: np.ndarray, arr_x: np.ndarray, arr_y: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[str]]:
    """
    Funkcja pomocnicza do oczyszczania wcześniej zapisanych plików CSV (np. scan_xy_20261120_100737.csv),
    które były nagrane bez automatycznego zatrzymania i zawierają na końcu gwałtowny spadek X do ~0 V
    oraz długi ogon przy X ~ 0 V.
    Znajduje moment gwałtownego spadku po osiągnięciu maksimum X i ucina ogon po spadku.
    """
    if len(arr_x) < 10:
        return arr_t, arr_x, arr_y, None

    x_max = float(np.max(arr_x))
    if x_max < 0.15:
        return arr_t, arr_x, arr_y, None

    # Szukamy gwałtownego spadku (urwiska), gdzie napięcie X po przekroczeniu przynajmniej 35% X_max
    # spada gwałtownie poniżej 30% swojego dotychczasowego maksimum i nie wraca już wyżej.
    idx_max = int(np.argmax(arr_x))

    # Sprawdź, czy po idx_max następuje spadek w okolice 0 V
    post_max_min = float(np.min(arr_x[idx_max:]))
    if (x_max - post_max_min) < max(0.15, 0.45 * x_max):
        # Brak gwałtownego spadku po szczycie (plik był już wcześniej ucięty na szczycie)
        return arr_t, arr_x, arr_y, None

    # Znajdź dokładną próbkę tuż przed gwałtownym załamaniem napięcia X (krok po kroku od idx_max)
    cutoff_idx = idx_max
    drop_floor = x_max - max(0.08, 0.10 * x_max)
    for i in range(idx_max, len(arr_x)):
        if float(arr_x[i]) < drop_floor:
            cutoff_idx = max(1, i)
            break

    trimmed_count = len(arr_x) - cutoff_idx
    if trimmed_count <= 0:
        return arr_t, arr_x, arr_y, None

    info = (
        f"Wykryto gwałtowny spadek końca skanu w t={arr_t[cutoff_idx-1]:.2f} s "
        f"(X_max={x_max:.3f} V -> 0 V). Odrzucono {trimmed_count} próbek ogona po spadku."
    )
    return arr_t[:cutoff_idx], arr_x[:cutoff_idx], arr_y[:cutoff_idx], info


# ============================================================================
# Wątek akwizycji danych (DAQ Worker)
# ============================================================================
class AD2AcquisitionWorker(QThread):
    """
    Wątek obsługujący komunikację z Analog Discovery 2 (lub symulator)
    w trybie ciągłego strumieniowania (acqmodeRecord).
    """
    # Sygnał przekazujący paczkę nowych próbek: (tablica_t, tablica_x, tablica_y)
    data_ready = pyqtSignal(np.ndarray, np.ndarray, np.ndarray)
    status_message = pyqtSignal(str)
    error_occurred = pyqtSignal(str)
    acquisition_finished = pyqtSignal()

    def __init__(
        self,
        sample_rate_hz: float = 100.0,
        input_range_v: float = 50.0,
        duration_s: float = 0.0,
        auto_stop_on_x_return: bool = True,
        min_peak_x_v: float = 0.30,
        zero_thresh_x_v: float = 0.15,
        simulate: bool = False,
        csv_filepath: Optional[str] = None,
    ):
        super().__init__()
        self.sample_rate_hz = float(np.clip(sample_rate_hz, 1.0, 10000.0))
        self.input_range_v = input_range_v
        self.duration_s = duration_s  # 0 = brak limitu czasu
        self.auto_stop_on_x_return = auto_stop_on_x_return
        self.min_peak_x_v = min_peak_x_v
        self.zero_thresh_x_v = zero_thresh_x_v
        self.simulate = simulate
        self.csv_filepath = csv_filepath
        self._running = False
        self.hdwf = ctypes.c_int(0)
        self.dwf = None
        self.ramp_detector: Optional[RampEndDetector] = None
        if self.auto_stop_on_x_return:
            self.ramp_detector = RampEndDetector(
                sample_rate_hz=self.sample_rate_hz,
                min_peak_v=self.min_peak_x_v,
                zero_threshold_v=self.zero_thresh_x_v,
                drop_ratio=0.45,
            )

    def stop(self):
        """Bezpieczne zatrzymanie pętli pomiarowej."""
        self._running = False

    def _check_dwf_error(self, result: int, context: str = "") -> bool:
        if result == 0 and self.dwf is not None:
            sz_err = ctypes.create_string_buffer(512)
            self.dwf.FDwfGetLastErrorMsg(sz_err)
            err_msg = sz_err.value.decode("utf-8", errors="ignore").strip()
            self.error_occurred.emit(f"Błąd WaveForms SDK ({context}): {err_msg}")
            return False
        return True

    def _configure_ad2(self) -> bool:
        """Konfiguruje wejścia analogowe Analog Discovery 2 pod zakres 0-10V i 1Hz-10kHz."""
        try:
            self.dwf = load_dwf_library()
        except OSError as e:
            self.error_occurred.emit(
                f"Nie znaleziono biblioteki libdwf.so (Digilent WaveForms SDK).\n"
                f"Szczegóły: {e}\n\n"
                f"Zainstaluj pakiety Digilent Adept Runtime oraz Digilent WaveForms "
                f"lub włącz 'Tryb symulacji' w panelu bocznym."
            )
            return False

        # Otwarcie pierwszego dostępnego urządzenia AD2
        self.status_message.emit("Łączenie z Analog Discovery 2...")
        if not self._check_dwf_error(
            self.dwf.FDwfDeviceOpen(ctypes.c_int(-1), ctypes.byref(self.hdwf)),
            "FDwfDeviceOpen",
        ):
            return False

        if self.hdwf.value == 0:
            sz_err = ctypes.create_string_buffer(512)
            self.dwf.FDwfGetLastErrorMsg(sz_err)
            self.error_occurred.emit(
                f"Nie wykryto urządzenia Analog Discovery 2.\n"
                f"Komunikat SDK: {sz_err.value.decode('utf-8', errors='ignore')}"
            )
            return False

        # Wyłącz autokonfigurację, aby zaaplikować wszystkie ustawienia naraz
        self.dwf.FDwfDeviceAutoConfigureSet(self.hdwf, ctypes.c_int(0))

        # Reset modułu AnalogIn
        self.dwf.FDwfAnalogInReset(self.hdwf)

        # Konfiguracja obu kanałów: CH1 (indeks 0 -> X) oraz CH2 (indeks 1 -> Y)
        for ch in (0, 1):
            # Włącz kanał
            self.dwf.FDwfAnalogInChannelEnableSet(
                self.hdwf, ctypes.c_int(ch), ctypes.c_int(1)
            )
            # Sprzężenie DC (wymagane dla napięć stałych i wolnozmiennych 0-10V)
            self.dwf.FDwfAnalogInChannelCouplingSet(
                self.hdwf, ctypes.c_int(ch), DwfAnalogCouplingDC
            )
            # Zakres napięciowy: dla sygnałów 0-10V AD2 przełącza tłumik na wysoki zakres (50V pk-pk).
            # Offset ustawiamy na 0V, co daje symetryczne okno [-25V, +25V] z zapasem dla 0-10V.
            self.dwf.FDwfAnalogInChannelRangeSet(
                self.hdwf, ctypes.c_int(ch), ctypes.c_double(self.input_range_v)
            )
            self.dwf.FDwfAnalogInChannelOffsetSet(
                self.hdwf, ctypes.c_int(ch), ctypes.c_double(0.0)
            )
            # KLUCZOWE: FilterAverage – uśrednianie próbek z 100 MHz ADC!
            # Przy fs <= 10 kHz uśrednianych jest >= 10 000 próbek na każdy punkt pomiarowy,
            # co drastycznie redukuje szum kwantyzacji i eliminuje aliasing.
            self.dwf.FDwfAnalogInChannelFilterSet(
                self.hdwf, ctypes.c_int(ch), filterAverage
            )

        # Ustawienie częstotliwości próbkowania (1 Hz - 10 kHz)
        self.dwf.FDwfAnalogInFrequencySet(
            self.hdwf, ctypes.c_double(self.sample_rate_hz)
        )

        # Tryb akwizycji: Record (ciągłe strumieniowanie danych przez bufor FIFO)
        self.dwf.FDwfAnalogInAcquisitionModeSet(self.hdwf, acqmodeRecord)

        # Czas nagrania: 0.0 oznacza nieskończone strumieniowanie w trybie Record
        self.dwf.FDwfAnalogInRecordLengthSet(
            self.hdwf, ctypes.c_double(self.duration_s if self.duration_s > 0 else 0.0)
        )

        # Brak wyzwalacza (natychmiastowy start po uzbrojeniu)
        self.dwf.FDwfAnalogInTriggerSourceSet(self.hdwf, trigsrcNone)

        # Zastosuj konfigurację i odczekaj na ustabilizowanie przekaźników/offsetu analogowego
        if not self._check_dwf_error(
            self.dwf.FDwfAnalogInConfigure(
                self.hdwf, ctypes.c_int(1), ctypes.c_int(0)
            ),
            "FDwfAnalogInConfigure(reconfigure)",
        ):
            return False

        time.sleep(0.15)  # Czas na ustabilizowanie toru wejściowego DC

        # Rozpocznij właściwą akwizycję
        if not self._check_dwf_error(
            self.dwf.FDwfAnalogInConfigure(
                self.hdwf, ctypes.c_int(0), ctypes.c_int(1)
            ),
            "FDwfAnalogInConfigure(start)",
        ):
            return False

        return True

    def run(self):
        self._running = True
        csv_file = None
        csv_writer = None

        try:
            # Przygotowanie pliku CSV, jeśli włączono automatyczny zapis
            if self.csv_filepath:
                csv_file = open(self.csv_filepath, mode="w", newline="", encoding="utf-8")
                csv_writer = csv.writer(csv_file)
                csv_writer.writerow(
                    [
                        f"# Rejestrator X-Y Analog Discovery 2 | Data: {datetime.now().isoformat()}",
                        f"Fs={self.sample_rate_hz}Hz",
                        f"Range={self.input_range_v}V",
                        f"Mode={'SIMULATION' if self.simulate else 'AD2_HARDWARE'}",
                        f"AutoStopOnXReturn={self.auto_stop_on_x_return}",
                    ]
                )
                csv_writer.writerow(["Time_s", "Channel1_X_V", "Channel2_Y_V"])

            if self.simulate:
                self._run_simulation(csv_writer, csv_file)
            else:
                if self._configure_ad2():
                    self._run_hardware_acquisition(csv_writer, csv_file)

        except Exception as exc:
            self.error_occurred.emit(f"Wyjątek w wątku pomiarowym: {exc}")
        finally:
            if not self.simulate and self.dwf is not None and self.hdwf.value != 0:
                self.dwf.FDwfAnalogInConfigure(
                    self.hdwf, ctypes.c_int(0), ctypes.c_int(0)
                )
                self.dwf.FDwfDeviceClose(self.hdwf)
                self.hdwf = ctypes.c_int(0)

            if csv_file is not None:
                csv_file.flush()
                csv_file.close()

            self._running = False
            self.acquisition_finished.emit()

    def _run_hardware_acquisition(self, csv_writer, csv_file):
        """Pętla odczytu FIFO z Analog Discovery 2 w trybie Record."""
        mode_desc = "Auto-Stop: gwałtowny spadek X" if self.auto_stop_on_x_return else "Ciągły"
        self.status_message.emit(
            f"Akwizycja z AD2 aktywna (Fs = {self.sample_rate_hz:.1f} Hz | Tryb: {mode_desc})"
        )

        sts = ctypes.c_ubyte()
        c_available = ctypes.c_int()
        c_lost = ctypes.c_int()
        c_corrupted = ctypes.c_int()

        raw_samples = 0
        dt = 1.0 / self.sample_rate_hz
        poll_interval = max(0.005, min(0.04, 0.25 / self.sample_rate_hz))

        while self._running:
            if not self._check_dwf_error(
                self.dwf.FDwfAnalogInStatus(
                    self.hdwf, ctypes.c_int(1), ctypes.byref(sts)
                ),
                "FDwfAnalogInStatus",
            ):
                break

            if sts.value in (
                DwfStateConfig.value,
                DwfStatePrefill.value,
                DwfStateArmed.value,
            ):
                time.sleep(poll_interval)
                continue

            self.dwf.FDwfAnalogInStatusRecord(
                self.hdwf,
                ctypes.byref(c_available),
                ctypes.byref(c_lost),
                ctypes.byref(c_corrupted),
            )

            if c_lost.value > 0 or c_corrupted.value > 0:
                self.status_message.emit(
                    f"Uwaga: Utracono ({c_lost.value}) lub uszkodzono ({c_corrupted.value}) próbki bufora USB!"
                )

            n_avail = c_available.value
            if n_avail > 0:
                buf_x = (ctypes.c_double * n_avail)()
                buf_y = (ctypes.c_double * n_avail)()

                self.dwf.FDwfAnalogInStatusData(
                    self.hdwf, ctypes.c_int(0), buf_x, ctypes.c_int(n_avail)
                )
                self.dwf.FDwfAnalogInStatusData(
                    self.hdwf, ctypes.c_int(1), buf_y, ctypes.c_int(n_avail)
                )

                arr_x = np.frombuffer(buf_x, dtype=np.float64).copy()
                arr_y = np.frombuffer(buf_y, dtype=np.float64).copy()
                arr_t = (np.arange(raw_samples, raw_samples + n_avail, dtype=np.float64)) * dt
                raw_samples += n_avail

                ramp_ended = False
                end_msg = ""
                if self.ramp_detector is not None:
                    ramp_ended, arr_t, arr_x, arr_y, end_msg = self.ramp_detector.process_samples(
                        arr_t, arr_x, arr_y
                    )

                if len(arr_x) > 0:
                    if csv_writer is not None:
                        rows = zip(
                            np.round(arr_t, 6),
                            np.round(arr_x, 6),
                            np.round(arr_y, 6),
                        )
                        csv_writer.writerows(rows)
                        csv_file.flush()

                    self.data_ready.emit(arr_t, arr_x, arr_y)

                if ramp_ended:
                    self.status_message.emit(end_msg)
                    break

            if sts.value == DwfStateDone.value:
                self.status_message.emit("Zakończono zadany czas skanu.")
                break

            if self.duration_s > 0 and (raw_samples * dt) >= self.duration_s:
                self.status_message.emit("Osiągnięto zadany czas rejestracji.")
                break

            time.sleep(poll_interval)

    def _run_simulation(self, csv_writer, csv_file):
        """
        Tryb symulacji odtwarzający profil rzeczywistego skanu (jak w scan_xy_20261120_100737.csv):
        narastanie rampy X od ~0 V do ~2.68 V z lokalnymi szumami, a na końcu gwałtowny spadek
        w ciągu 2 próbek do ~0.0026 V.
        """
        mode_desc = "Auto-Stop: gwałtowny spadek X" if self.auto_stop_on_x_return else "Ciągły"
        self.status_message.emit(
            f"Symulacja aktywna (Fs = {self.sample_rate_hz:.1f} Hz | Tryb: {mode_desc})"
        )
        dt = 1.0 / self.sample_rate_hz
        raw_samples = 0
        ui_interval = max(0.025, min(0.2, dt))
        last_time = time.perf_counter()

        rng = np.random.default_rng()
        ramp_up_time = 6.0
        cliff_drop_time = 0.02  # Gwałtowny spadek w ~20 ms (2 próbki przy 100 Hz)
        cycle_period = ramp_up_time + cliff_drop_time + 2.0

        while self._running:
            now = time.perf_counter()
            elapsed = now - last_time
            n_new = int(elapsed * self.sample_rate_hz)

            if n_new < 1:
                time.sleep(min(0.01, ui_interval / 2.0))
                continue

            last_time += n_new * dt
            arr_t = np.arange(raw_samples, raw_samples + n_new, dtype=np.float64) * dt
            raw_samples += n_new

            t_mod = np.mod(arr_t, cycle_period)
            arr_x = np.where(
                t_mod <= ramp_up_time,
                2.68 * (t_mod / ramp_up_time),
                np.where(
                    t_mod <= (ramp_up_time + cliff_drop_time),
                    2.68 * (1.0 - (t_mod - ramp_up_time) / cliff_drop_time),
                    0.00265,
                ),
            )
            arr_x = np.clip(arr_x + rng.normal(0, 0.003, n_new), -0.005, 10.0)

            arr_y = np.clip(
                1.3 + 2.5 * np.sin(1.8 * arr_x) * np.exp(-0.2 * arr_x) + rng.normal(0, 0.01, n_new),
                0.0,
                10.0,
            )

            ramp_ended = False
            end_msg = ""
            if self.ramp_detector is not None:
                ramp_ended, arr_t, arr_x, arr_y, end_msg = self.ramp_detector.process_samples(
                    arr_t, arr_x, arr_y
                )

            if len(arr_x) > 0:
                if csv_writer is not None:
                    rows = zip(
                        np.round(arr_t, 6),
                        np.round(arr_x, 6),
                        np.round(arr_y, 6),
                    )
                    csv_writer.writerows(rows)
                    csv_file.flush()

                self.data_ready.emit(arr_t, arr_x, arr_y)

            if ramp_ended:
                self.status_message.emit(end_msg)
                break

            if self.duration_s > 0 and (raw_samples * dt) >= self.duration_s:
                self.status_message.emit("Zakończono zadany czas symulowanego skanu.")
                break


# ============================================================================
# Główne okno aplikacji GUI (PyQt6 + PyQtGraph)
# ============================================================================
class XYRecorderWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Analog Discovery 2 – Rejestrator X-Y (0-10V | 1 Hz - 10 kHz)")
        self.resize(1360, 740)

        # Bufory danych w pamięci
        self.data_t = np.empty(0, dtype=np.float64)
        self.data_x = np.empty(0, dtype=np.float64)
        self.data_y = np.empty(0, dtype=np.float64)

        # Kopia zapasowa surowych danych przed filtracją (do przywrócenia i rysowania tła porównawczego)
        self._raw_backup_t: Optional[np.ndarray] = None
        self._raw_backup_x: Optional[np.ndarray] = None
        self._raw_backup_y: Optional[np.ndarray] = None

        self.worker: Optional[AD2AcquisitionWorker] = None
        self._plot_dirty = False

        self._setup_ui()

        # Timer odświeżania wykresów (30 FPS), odciążający wątek GUI przy próbkowaniu 1-10 kHz
        self.render_timer = QTimer(self)
        self.render_timer.setInterval(33)
        self.render_timer.timeout.connect(self._refresh_plots)
        self.render_timer.start()

    def _setup_ui(self):
        central_widget = QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QHBoxLayout(central_widget)
        main_layout.setContentsMargins(6, 6, 6, 6)
        main_layout.setSpacing(8)

        # ====================================================================
        # 1. LEWY PANEL STEROWANIA (Konfiguracja AD2, Skala X-Y, Pliki, Start/Stop)
        # ====================================================================
        left_panel = QWidget()
        left_panel.setFixedWidth(330)
        left_layout = QVBoxLayout(left_panel)
        left_layout.setContentsMargins(2, 2, 2, 2)
        left_layout.setSpacing(6)

        # 1A. Sekcja konfiguracji akwizycji
        acq_group = QGroupBox("Parametry akwizycji (AD2)")
        acq_form = QFormLayout(acq_group)
        acq_form.setContentsMargins(6, 8, 6, 6)
        acq_form.setVerticalSpacing(5)

        self.spin_fs = QDoubleSpinBox()
        self.spin_fs.setRange(1.0, 10000.0)
        self.spin_fs.setValue(100.0)
        self.spin_fs.setDecimals(1)
        self.spin_fs.setSingleStep(10.0)
        self.spin_fs.setSuffix(" Hz")
        self.spin_fs.setToolTip("Częstotliwość próbkowania od 1 Hz do 10000 Hz (10 kHz)")
        acq_form.addRow("Częstość Fs:", self.spin_fs)

        # Szybkie presety częstotliwości
        preset_layout = QHBoxLayout()
        preset_layout.setSpacing(4)
        for fs_val, label in [(1.0, "1 Hz"), (10.0, "10 Hz"), (100.0, "100 Hz"), (1000.0, "1 kHz"), (10000.0, "10 kHz")]:
            btn_p = QPushButton(label)
            btn_p.setFixedHeight(22)
            btn_p.clicked.connect(lambda checked, v=fs_val: self.spin_fs.setValue(v))
            preset_layout.addWidget(btn_p)
        acq_form.addRow("Presety Fs:", preset_layout)

        self.spin_duration = QDoubleSpinBox()
        self.spin_duration.setRange(0.0, 86400.0)
        self.spin_duration.setValue(0.0)
        self.spin_duration.setDecimals(1)
        self.spin_duration.setSpecialValueText("Ciągły (do STOP)")
        self.spin_duration.setSuffix(" s")
        acq_form.addRow("Czas skanu:", self.spin_duration)

        self.combo_range = QComboBox()
        self.combo_range.addItem("50 V pk-pk (Optymalny 0-10V)", 50.0)
        self.combo_range.addItem("5 V pk-pk (Tylko ±2.5V)", 5.0)
        acq_form.addRow("Zakres AD2:", self.combo_range)

        # Domyślny tryb: automatyczne zatrzymanie po wykryciu gwałtownego spadku napięcia X do ~0 V
        self.chk_auto_stop_x = QCheckBox("Auto-Stop: gwałtowny spadek X do ~0 V")
        self.chk_auto_stop_x.setChecked(True)
        self.chk_auto_stop_x.setToolTip(
            "Automatycznie kończy skan w momencie gwałtownego spadku napięcia X na końcu rampy "
            "i ucina próbki opadającego zbocza oraz ogona przy ~0 V."
        )
        acq_form.addRow("Koniec skanu:", self.chk_auto_stop_x)

        thresh_layout = QHBoxLayout()
        thresh_layout.setSpacing(4)
        self.spin_min_peak_x = QDoubleSpinBox()
        self.spin_min_peak_x.setRange(0.08, 20.0)
        self.spin_min_peak_x.setDecimals(2)
        self.spin_min_peak_x.setSingleStep(0.10)
        self.spin_min_peak_x.setValue(0.30)
        self.spin_min_peak_x.setSuffix(" V")
        self.spin_min_peak_x.setToolTip(
            "Minimalne napięcie X, powyżej którego detektor uzbraja się i śledzi gwałtowny spadek końcowy"
        )

        self.spin_zero_x = QDoubleSpinBox()
        self.spin_zero_x.setRange(-1.0, 5.0)
        self.spin_zero_x.setDecimals(2)
        self.spin_zero_x.setSingleStep(0.05)
        self.spin_zero_x.setValue(0.15)
        self.spin_zero_x.setSuffix(" V")
        self.spin_zero_x.setToolTip("Próg napięcia X uznawany za powrót do ~0 V po gwałtownym spadku")

        self.chk_auto_stop_x.toggled.connect(self.spin_min_peak_x.setEnabled)
        self.chk_auto_stop_x.toggled.connect(self.spin_zero_x.setEnabled)

        thresh_layout.addWidget(QLabel("Start>"))
        thresh_layout.addWidget(self.spin_min_peak_x)
        thresh_layout.addWidget(QLabel("Zero≤"))
        thresh_layout.addWidget(self.spin_zero_x)
        acq_form.addRow("Progi X:", thresh_layout)

        self.chk_simulate = QCheckBox("Tryb symulacji (bez sprzętu AD2)")
        has_dwf = True
        try:
            load_dwf_library()
        except OSError:
            has_dwf = False
        self.chk_simulate.setChecked(not has_dwf)
        acq_form.addRow("", self.chk_simulate)

        left_layout.addWidget(acq_group)

        # 1B. Sekcja wykresu i skali X-Y
        view_group = QGroupBox("Ustawienia wykresu i skali X-Y")
        view_form = QFormLayout(view_group)
        view_form.setContentsMargins(6, 8, 6, 6)
        view_form.setVerticalSpacing(5)

        self.chk_manual_scale = QCheckBox("Ręczna skala osi X-Y (zablokuj zakres)")
        self.chk_manual_scale.setChecked(True)
        self.chk_manual_scale.toggled.connect(self._apply_axis_limits)
        view_form.addRow(self.chk_manual_scale)

        # Zakres osi X (CH1): Min - Max
        x_scale_layout = QHBoxLayout()
        x_scale_layout.setSpacing(4)
        self.spin_x_min = QDoubleSpinBox()
        self.spin_x_min.setRange(-25.0, 25.0)
        self.spin_x_min.setDecimals(2)
        self.spin_x_min.setSingleStep(0.5)
        self.spin_x_min.setValue(0.0)
        self.spin_x_min.setSuffix(" V")
        self.spin_x_min.valueChanged.connect(self._apply_axis_limits)

        self.spin_x_max = QDoubleSpinBox()
        self.spin_x_max.setRange(-25.0, 25.0)
        self.spin_x_max.setDecimals(2)
        self.spin_x_max.setSingleStep(0.5)
        self.spin_x_max.setValue(10.0)
        self.spin_x_max.setSuffix(" V")
        self.spin_x_max.valueChanged.connect(self._apply_axis_limits)

        x_scale_layout.addWidget(QLabel("Od:"))
        x_scale_layout.addWidget(self.spin_x_min)
        x_scale_layout.addWidget(QLabel("Do:"))
        x_scale_layout.addWidget(self.spin_x_max)
        view_form.addRow("Skala osi X:", x_scale_layout)

        # Zakres osi Y (CH2): Min - Max
        y_scale_layout = QHBoxLayout()
        y_scale_layout.setSpacing(4)
        self.spin_y_min = QDoubleSpinBox()
        self.spin_y_min.setRange(-25.0, 25.0)
        self.spin_y_min.setDecimals(2)
        self.spin_y_min.setSingleStep(0.5)
        self.spin_y_min.setValue(0.0)
        self.spin_y_min.setSuffix(" V")
        self.spin_y_min.valueChanged.connect(self._apply_axis_limits)

        self.spin_y_max = QDoubleSpinBox()
        self.spin_y_max.setRange(-25.0, 25.0)
        self.spin_y_max.setDecimals(2)
        self.spin_y_max.setSingleStep(0.5)
        self.spin_y_max.setValue(10.0)
        self.spin_y_max.setSuffix(" V")
        self.spin_y_max.valueChanged.connect(self._apply_axis_limits)

        y_scale_layout.addWidget(QLabel("Od:"))
        y_scale_layout.addWidget(self.spin_y_min)
        y_scale_layout.addWidget(QLabel("Do:"))
        y_scale_layout.addWidget(self.spin_y_max)
        view_form.addRow("Skala osi Y:", y_scale_layout)

        # Przycisk Auto skala na pełną szerokość obu kolumn formularza
        self.btn_auto_scale = QPushButton("🔍 Auto skala (dopasuj do min-max)")
        self.btn_auto_scale.setMinimumHeight(28)
        self.btn_auto_scale.setStyleSheet(
            "QPushButton { background-color: #3a86ff; color: white; font-weight: bold; border-radius: 4px; padding: 4px; }"
            "QPushButton:hover { background-color: #4361ee; }"
        )
        self.btn_auto_scale.setToolTip(
            "Oblicza wartości minimalne i maksymalne X oraz Y z aktualnego skanu "
            "i ustawia skale obu osi tak, aby wykres wypełniał całe pole."
        )
        self.btn_auto_scale.clicked.connect(self.auto_scale_to_data)
        view_form.addRow(self.btn_auto_scale)

        self.spin_max_points = QSpinBox()
        self.spin_max_points.setRange(100, 1000000)
        self.spin_max_points.setSingleStep(1000)
        self.spin_max_points.setValue(50000)
        self.spin_max_points.setToolTip("Liczba ostatnich punktów rysowanych na wykresie")
        view_form.addRow("Bufor (pkt):", self.spin_max_points)

        self.combo_style = QComboBox()
        self.combo_style.addItem("Linia ciągła + aktualny punkt", "line")
        self.combo_style.addItem("Punkty (Scatter) + aktualny punkt", "scatter")
        self.combo_style.addItem("Linia + Punkty", "both")
        self.combo_style.currentIndexChanged.connect(self._update_curve_style)
        view_form.addRow("Styl śladu:", self.combo_style)

        left_layout.addWidget(view_group)

        # 1C. Sekcja zapisu, odczytu CSV oraz filtracji danych (filter_xy.py)
        file_group = QGroupBox("Pliki CSV i Filtracja (filter_xy.py)")
        file_layout = QVBoxLayout(file_group)
        file_layout.setContentsMargins(6, 8, 6, 6)
        file_layout.setSpacing(5)

        self.chk_auto_record = QCheckBox("Zapisuj na żywo do CSV podczas skanu")
        self.chk_auto_record.setChecked(True)
        file_layout.addWidget(self.chk_auto_record)

        self.lbl_filepath = QLabel("Plik: auto (scan_xy_YYYYMMDD_HHMMSS.csv)")
        self.lbl_filepath.setWordWrap(True)
        self.lbl_filepath.setStyleSheet("color: #666; font-size: 11px;")
        file_layout.addWidget(self.lbl_filepath)

        file_btn_layout = QHBoxLayout()
        file_btn_layout.setSpacing(4)
        self.btn_load_csv = QPushButton("📂 Wczytaj CSV...")
        self.btn_load_csv.setToolTip("Otwiera wcześniej zapisany plik CSV i automatycznie dopasowuje skalę")
        self.btn_load_csv.clicked.connect(self.load_data_from_csv)
        file_btn_layout.addWidget(self.btn_load_csv)

        btn_export = QPushButton("💾 Eksportuj CSV...")
        btn_export.setToolTip("Zapisuje aktualnie widoczny skan do wybranego pliku CSV")
        btn_export.clicked.connect(self.export_current_data_to_csv)
        file_btn_layout.addWidget(btn_export)
        file_layout.addLayout(file_btn_layout)

        # Parametry filtru z filter_xy.py (Savitzky-Golay + rekonstrukcja osi X)
        sg_param_layout = QHBoxLayout()
        sg_param_layout.setSpacing(4)
        self.spin_sg_window = QSpinBox()
        self.spin_sg_window.setRange(3, 501)
        self.spin_sg_window.setSingleStep(2)
        self.spin_sg_window.setValue(31)
        self.spin_sg_window.setToolTip("Szerokość okna Savitzky'ego-Golaya (liczba nieparzysta, domyślnie 31)")

        self.spin_sg_poly = QSpinBox()
        self.spin_sg_poly.setRange(1, 7)
        self.spin_sg_poly.setValue(3)
        self.spin_sg_poly.setToolTip("Stopień wielomianu Savitzky'ego-Golaya (domyślnie 3)")

        sg_param_layout.addWidget(QLabel("Okno SG:"))
        sg_param_layout.addWidget(self.spin_sg_window)
        sg_param_layout.addWidget(QLabel("Wielomian:"))
        sg_param_layout.addWidget(self.spin_sg_poly)
        file_layout.addLayout(sg_param_layout)

        filter_btn_layout = QHBoxLayout()
        filter_btn_layout.setSpacing(4)

        self.btn_filter_xy = QPushButton("✨ Filtruj przebieg (filter_xy)")
        self.btn_filter_xy.setMinimumHeight(30)
        self.btn_filter_xy.setStyleSheet(
            "QPushButton { background-color: #7209b7; color: white; font-weight: bold; border-radius: 4px; padding: 4px; }"
            "QPushButton:hover { background-color: #560bad; }"
        )
        self.btn_filter_xy.setToolTip(
            "Przetwarza obecny przebieg przez algorytm z filter_xy.py:\n"
            "1. Wykrywa właściwy monotoniczny odcinek skanu (odrzuca postój i powrót flyback)\n"
            "2. Rekonstruuje gładką oś X (eliminacja schodkowania ADC)\n"
            "3. Wygładza Y filtrem Savitzky'ego-Golaya (zachowując wysokość i FWHM pików)"
        )
        self.btn_filter_xy.clicked.connect(self.apply_filter_xy_to_current_data)
        filter_btn_layout.addWidget(self.btn_filter_xy, stretch=3)

        self.btn_restore_raw = QPushButton("↩ Surowe")
        self.btn_restore_raw.setMinimumHeight(30)
        self.btn_restore_raw.setEnabled(False)
        self.btn_restore_raw.setToolTip("Przywraca oryginalny, nieprzefiltrowany przebieg sprzed filtracji")
        self.btn_restore_raw.clicked.connect(self.restore_raw_unfiltered_data)
        filter_btn_layout.addWidget(self.btn_restore_raw, stretch=1)

        file_layout.addLayout(filter_btn_layout)

        left_layout.addWidget(file_group)

        # 1D. Przyciski sterujące START / STOP / CLEAR
        btn_layout = QVBoxLayout()
        btn_layout.setSpacing(5)

        start_stop_row = QHBoxLayout()
        start_stop_row.setSpacing(6)

        self.btn_start = QPushButton("▶ START SKANU")
        self.btn_start.setMinimumHeight(40)
        self.btn_start.setStyleSheet(
            "QPushButton { background-color: #2b9348; color: white; font-weight: bold; font-size: 13px; border-radius: 5px; }"
            "QPushButton:hover { background-color: #55a630; }"
            "QPushButton:disabled { background-color: #95d5b2; }"
        )
        self.btn_start.clicked.connect(self.start_acquisition)
        start_stop_row.addWidget(self.btn_start, stretch=3)

        self.btn_stop = QPushButton("⏹ STOP")
        self.btn_stop.setMinimumHeight(40)
        self.btn_stop.setEnabled(False)
        self.btn_stop.setStyleSheet(
            "QPushButton { background-color: #d62828; color: white; font-weight: bold; font-size: 13px; border-radius: 5px; }"
            "QPushButton:hover { background-color: #e63946; }"
            "QPushButton:disabled { background-color: #f4a261; opacity: 0.5; }"
        )
        self.btn_stop.clicked.connect(self.stop_acquisition)
        start_stop_row.addWidget(self.btn_stop, stretch=2)

        btn_layout.addLayout(start_stop_row)

        self.btn_clear = QPushButton("🗑 Wyczyść wykres i bufor")
        self.btn_clear.setMinimumHeight(30)
        self.btn_clear.clicked.connect(self.clear_data)
        btn_layout.addWidget(self.btn_clear)

        left_layout.addLayout(btn_layout)
        left_layout.addStretch()

        main_layout.addWidget(left_panel)

        # ====================================================================
        # 2. ŚRODKOWY PANEL WYKRESÓW (Główny wykres X-Y oraz czasowy X(t), Y(t))
        # ====================================================================
        pg.setConfigOptions(antialias=True, background="#151922", foreground="#e0e1dd")
        plot_splitter = QSplitter(Qt.Orientation.Vertical)

        # Górny, główny wykres: Rejestrator X-Y (CH1 vs CH2)
        self.plot_xy = pg.PlotWidget(
            title="Rejestrator X-Y: Wejście CH2 (Y) w funkcji Wejścia CH1 (X)  [Przeciągnij żółty kursor myszką lewo-prawo]"
        )
        self.plot_xy.setLabel("bottom", "Napięcie wejścia X – CH1", units="V")
        self.plot_xy.setLabel("left", "Napięcie wejścia Y – CH2", units="V")
        self.plot_xy.showGrid(x=True, y=True, alpha=0.35)

        # Podświetlenie wybranego kanału o szerokości 50 mV (0.05 V)
        self.channel_region_item = pg.LinearRegionItem(
            values=(0.0, 0.05),
            orientation="vertical",
            brush=pg.mkBrush(255, 190, 11, 38),
            pen=pg.mkPen(color=(255, 190, 11, 110), width=1, style=Qt.PenStyle.DotLine),
            movable=False,
        )
        self.plot_xy.addItem(self.channel_region_item)

        # Ramka pomocnicza wybranego zakresu X-Y
        self.roi_box = pg.PlotCurveItem(
            x=[0, 10, 10, 0, 0],
            y=[0, 0, 10, 10, 0],
            pen=pg.mkPen(color=(120, 140, 160, 120), style=Qt.PenStyle.DashLine, width=1.2),
        )
        self.plot_xy.addItem(self.roi_box)

        # Cień surowego przebiegu w tle (widoczny po włączeniu filtracji filter_xy)
        self.curve_raw_bg = self.plot_xy.plot(
            pen=pg.mkPen(color=(160, 170, 185, 85), width=1.0),
            symbol=None,
            name="Surowe (przed filtracją)",
        )

        # Główny ślad X-Y
        self.curve_xy = self.plot_xy.plot(
            pen=pg.mkPen(color="#00f5d4", width=1.8),
            symbol=None,
            name="Ślad X-Y",
        )
        # Punkt oznaczający bieżącą pozycję akwizycji ("pióro" rejestratora X-Y)
        self.cursor_xy = self.plot_xy.plot(
            pen=None,
            symbol="o",
            symbolSize=10,
            symbolBrush=pg.mkBrush("#ff006e"),
            symbolPen=pg.mkPen("#ffffff", width=1.5),
            name="Aktualny punkt akwizycji",
        )

        # Przesuwany myszką lewo-prawo pionowy kursor pomiarowy X
        self.vline_cursor = pg.InfiniteLine(
            pos=0.0,
            angle=90,
            movable=True,
            pen=pg.mkPen(color="#ffbe0b", width=2.2),
            hoverPen=pg.mkPen(color="#ffffff", width=3.0),
            label="Kursor X={value:0.3f}V",
            labelOpts={
                "position": 0.93,
                "color": (255, 190, 11),
                "fill": (21, 25, 34, 210),
                "movable": True,
            },
        )
        self.vline_cursor.sigPositionChanged.connect(self._on_cursor_moved)
        self.plot_xy.addItem(self.vline_cursor)

        # Marker przecięcia kursora z przebiegiem pomiarowym (X, Y)
        self.cursor_sample_marker = self.plot_xy.plot(
            pen=None,
            symbol="t1",
            symbolSize=13,
            symbolBrush=pg.mkBrush("#ffbe0b"),
            symbolPen=pg.mkPen("#000000", width=1.5),
            name="Punkt pod kursorem",
        )

        # Dolny wykres pomocniczy: Przebiegi w czasie X(t) oraz Y(t)
        self.plot_yt = pg.PlotWidget(title="Przebieg czasowy X(t) oraz Y(t)")
        self.plot_yt.setLabel("bottom", "Czas", units="s")
        self.plot_yt.setLabel("left", "Napięcie", units="V")
        self.plot_yt.showGrid(x=True, y=True, alpha=0.3)
        self.plot_yt.addLegend(offset=(10, 10))
        self.plot_yt.setYRange(-0.5, 10.5)

        self.curve_xt = self.plot_yt.plot(
            pen=pg.mkPen(color="#00b4d8", width=1.5), name="CH1 (X)"
        )
        self.curve_yt = self.plot_yt.plot(
            pen=pg.mkPen(color="#ff9f1c", width=1.5), name="CH2 (Y)"
        )

        plot_splitter.addWidget(self.plot_xy)
        plot_splitter.addWidget(self.plot_yt)
        plot_splitter.setStretchFactor(0, 3)
        plot_splitter.setStretchFactor(1, 1)

        main_layout.addWidget(plot_splitter, stretch=1)

        # ====================================================================
        # 3. PRAWY PANEL ANALIZY I ODCZYTÓW (Kursor 50 mV, Statystyki, DVM)
        # ====================================================================
        right_panel = QWidget()
        right_panel.setFixedWidth(310)
        right_layout = QVBoxLayout(right_panel)
        right_layout.setContentsMargins(2, 2, 2, 2)
        right_layout.setSpacing(8)

        # 3A. Kursor pomiarowy i analiza kanału (co 50 mV)
        cursor_group = QGroupBox("Kursor pomiarowy (Kanały X co 50 mV)")
        cursor_layout = QVBoxLayout(cursor_group)
        cursor_layout.setContentsMargins(8, 10, 8, 8)
        cursor_layout.setSpacing(8)

        # Wyróżniony dużą czcionką numer kanału
        self.lbl_channel_num = QLabel("KANAŁ: 0")
        self.lbl_channel_num.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl_channel_num.setFont(QFont("Monospace", 20, QFont.Weight.Bold))
        self.lbl_channel_num.setStyleSheet(
            "background-color: #1d2d44; color: #ffbe0b; padding: 8px; "
            "border: 2px solid #ffbe0b; border-radius: 6px;"
        )
        cursor_layout.addWidget(self.lbl_channel_num)

        self.lbl_channel_range = QLabel("Zakres X: 0.000 – 0.050 V (0 – 50 mV)")
        self.lbl_channel_range.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl_channel_range.setStyleSheet("color: #8d99ae; font-size: 11px; font-weight: bold;")
        cursor_layout.addWidget(self.lbl_channel_range)

        # Wyróżniona dużą czcionką pozycja kursora X, Y
        self.lbl_cursor_xy = QLabel("X = 0.0000 V\nY = --- V")
        self.lbl_cursor_xy.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl_cursor_xy.setFont(QFont("Monospace", 13, QFont.Weight.Bold))
        self.lbl_cursor_xy.setStyleSheet(
            "background-color: #151922; color: #00f5d4; padding: 8px; "
            "border: 1px solid #2b3a4a; border-radius: 5px;"
        )
        cursor_layout.addWidget(self.lbl_cursor_xy)

        # Statystyki napięcia Y w bieżącym kanale 50 mV (Min, Max, Średnia)
        stats_group = QGroupBox("Statystyki napięcia Y w kanale 50 mV")
        stats_form = QFormLayout(stats_group)
        stats_form.setContentsMargins(8, 10, 8, 8)
        stats_form.setVerticalSpacing(6)
        stats_font = QFont("Monospace", 12, QFont.Weight.Bold)

        self.lbl_ch_min = QLabel("--- V")
        self.lbl_ch_min.setFont(stats_font)
        self.lbl_ch_min.setStyleSheet("color: #4cc9f0;")
        stats_form.addRow("Minimum Y:", self.lbl_ch_min)

        self.lbl_ch_max = QLabel("--- V")
        self.lbl_ch_max.setFont(stats_font)
        self.lbl_ch_max.setStyleSheet("color: #f72585;")
        stats_form.addRow("Maksimum Y:", self.lbl_ch_max)

        self.lbl_ch_mean = QLabel("--- V")
        self.lbl_ch_mean.setFont(stats_font)
        self.lbl_ch_mean.setStyleSheet("color: #2b9348;")
        stats_form.addRow("Średnia Y:", self.lbl_ch_mean)

        self.lbl_ch_count = QLabel("0 pkt")
        self.lbl_ch_count.setFont(QFont("Monospace", 11))
        stats_form.addRow("Liczba próbek:", self.lbl_ch_count)

        cursor_layout.addWidget(stats_group)

        # Nawigacja precyzyjna po kanałach co 50 mV
        ch_nav_layout = QHBoxLayout()
        ch_nav_layout.setSpacing(6)
        btn_prev_ch = QPushButton("◀ -1 kanał (-50 mV)")
        btn_prev_ch.setMinimumHeight(30)
        btn_prev_ch.clicked.connect(lambda: self._step_cursor_channel(-1))
        btn_next_ch = QPushButton("+1 kanał (+50 mV) ▶")
        btn_next_ch.setMinimumHeight(30)
        btn_next_ch.clicked.connect(lambda: self._step_cursor_channel(1))
        ch_nav_layout.addWidget(btn_prev_ch)
        ch_nav_layout.addWidget(btn_next_ch)
        cursor_layout.addLayout(ch_nav_layout)

        right_layout.addWidget(cursor_group)

        # 3B. Odczyty cyfrowe na żywo z wejść AD2 (DVM / Licznik)
        readout_group = QGroupBox("Odczyt bieżący akwizycji (Na żywo)")
        readout_layout = QFormLayout(readout_group)
        readout_layout.setContentsMargins(8, 10, 8, 8)
        readout_layout.setVerticalSpacing(6)
        val_font = QFont("Monospace", 12, QFont.Weight.Bold)

        self.lbl_val_x = QLabel("0.0000 V")
        self.lbl_val_x.setFont(val_font)
        self.lbl_val_x.setStyleSheet("color: #00b4d8;")
        readout_layout.addRow("Wejście X (CH1):", self.lbl_val_x)

        self.lbl_val_y = QLabel("0.0000 V")
        self.lbl_val_y.setFont(val_font)
        self.lbl_val_y.setStyleSheet("color: #ff9f1c;")
        readout_layout.addRow("Wejście Y (CH2):", self.lbl_val_y)

        self.lbl_samples = QLabel("0 (0.0 s)")
        self.lbl_samples.setFont(QFont("Monospace", 11))
        readout_layout.addRow("Zebrane próbki:", self.lbl_samples)

        right_layout.addWidget(readout_group)

        # 3C. Globalne statystyki całego skanu (Min/Max X oraz Y)
        scan_summary_group = QGroupBox("Zakres całego skanu (Min – Max)")
        scan_summary_form = QFormLayout(scan_summary_group)
        scan_summary_form.setContentsMargins(8, 10, 8, 8)
        scan_summary_form.setVerticalSpacing(5)
        summary_font = QFont("Monospace", 10)

        self.lbl_total_x_range = QLabel("--- V ... --- V")
        self.lbl_total_x_range.setFont(summary_font)
        scan_summary_form.addRow("Zakres X:", self.lbl_total_x_range)

        self.lbl_total_y_range = QLabel("--- V ... --- V")
        self.lbl_total_y_range.setFont(summary_font)
        scan_summary_form.addRow("Zakres Y:", self.lbl_total_y_range)

        right_layout.addWidget(scan_summary_group)
        right_layout.addStretch()

        main_layout.addWidget(right_panel)

        # Pasek statusu
        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self._apply_axis_limits()
        self._update_cursor_readout()
        self.status_bar.showMessage("Gotowy. Tryb domyślny: Auto-Stop po wzroście X i powrocie do ~0 V.")

    def _on_cursor_moved(self):
        """Wywoływane przy przesuwaniu żółtego kursora myszką w lewo/prawo."""
        self._update_cursor_readout()

    def _step_cursor_channel(self, step_channels: int):
        """Przesuwa kursor dokładnie o wielokrotność kanału 50 mV (0.05 V)."""
        channel_width = 0.05
        curr_x = float(self.vline_cursor.value())
        curr_ch = int(math.floor(curr_x / channel_width + 1e-9))
        new_ch = curr_ch + step_channels
        # Ustaw kursor w środku wybranego kanału 50 mV
        new_x = (new_ch + 0.5) * channel_width
        self.vline_cursor.setValue(new_x)

    def _update_cursor_readout(self):
        """
        Oblicza numer kanału (co 50 mV = 0.05 V), aktualną pozycję (X, Y)
        oraz wartość minimalną, maksymalną i średnią napięcia w tym kanale.
        """
        channel_width = 0.05  # 50 mV
        cursor_x = float(self.vline_cursor.value())

        # Numer kanału (0 dla 0.000-0.050V, 1 dla 0.050-0.100V, itd.)
        ch_idx = int(math.floor(cursor_x / channel_width + 1e-9))
        ch_start = ch_idx * channel_width
        ch_end = ch_start + channel_width

        # Podświetl pasmo kanału 50 mV na wykresie
        self.channel_region_item.setRegion((ch_start, ch_end))

        self.lbl_channel_num.setText(f"KANAŁ: {ch_idx}")
        self.lbl_channel_range.setText(
            f"Zakres X: {ch_start:.3f} – {ch_end:.3f} V ({ch_start*1000:.0f} – {ch_end*1000:.0f} mV)"
        )

        if len(self.data_x) == 0:
            self.lbl_cursor_xy.setText(f"X = {cursor_x:7.4f} V\nY = --- V")
            self.lbl_ch_min.setText("--- V")
            self.lbl_ch_max.setText("--- V")
            self.lbl_ch_mean.setText("--- V")
            self.lbl_ch_count.setText("0 pkt")
            self.lbl_total_x_range.setText("--- V ... --- V")
            self.lbl_total_y_range.setText("--- V ... --- V")
            self.cursor_sample_marker.setData([], [])
            return

        # Podsumowanie min-max całego skanu
        self.lbl_total_x_range.setText(
            f"{float(np.min(self.data_x)):.3f} V ... {float(np.max(self.data_x)):.3f} V"
        )
        self.lbl_total_y_range.setText(
            f"{float(np.min(self.data_y)):.3f} V ... {float(np.max(self.data_y)):.3f} V"
        )

        # Znajdź próbkę najbliższą pozycji kursora X
        nearest_idx = int(np.argmin(np.abs(self.data_x - cursor_x)))
        pt_x = float(self.data_x[nearest_idx])
        pt_y = float(self.data_y[nearest_idx])

        self.lbl_cursor_xy.setText(f"X = {cursor_x:7.4f} V\nY = {pt_y:7.4f} V")
        self.cursor_sample_marker.setData([pt_x], [pt_y])

        # Wybierz wszystkie próbki mieszczące się w bieżącym kanale 50 mV [ch_start, ch_end)
        in_channel_mask = (self.data_x >= ch_start) & (self.data_x < ch_end)
        y_in_channel = self.data_y[in_channel_mask]

        count = len(y_in_channel)
        if count > 0:
            y_min = float(np.min(y_in_channel))
            y_max = float(np.max(y_in_channel))
            y_mean = float(np.mean(y_in_channel))

            self.lbl_ch_min.setText(f"{y_min:8.4f} V")
            self.lbl_ch_max.setText(f"{y_max:8.4f} V")
            self.lbl_ch_mean.setText(f"{y_mean:8.4f} V")
            self.lbl_ch_count.setText(f"{count} pkt")
        else:
            self.lbl_ch_min.setText("brak próbek")
            self.lbl_ch_max.setText("brak próbek")
            self.lbl_ch_mean.setText("brak próbek")
            self.lbl_ch_count.setText("0 pkt")

    def auto_scale_to_data(self):
        """
        Automatycznie dopasowuje skalę osi X oraz Y na podstawie wartości
        minimalnych i maksymalnych aktualnego skanu, aby wykres wypełniał całe pole.
        """
        if len(self.data_x) == 0 or len(self.data_y) == 0:
            self.status_bar.showMessage("Auto skala: brak danych pomiarowych w buforze.")
            return

        x_min_data = float(np.min(self.data_x))
        x_max_data = float(np.max(self.data_x))
        y_min_data = float(np.min(self.data_y))
        y_max_data = float(np.max(self.data_y))

        # Zabezpieczenie przed zerową rozpiętością (gdy wszystkie punkty mają tę samą wartość)
        if (x_max_data - x_min_data) < 0.05:
            x_min_data -= 0.05
            x_max_data += 0.05
        if (y_max_data - y_min_data) < 0.05:
            y_min_data -= 0.05
            y_max_data += 0.05

        # Zablokuj sygnały spinboxów podczas jednoczesnej aktualizacji wszystkich 4 granic
        self.spin_x_min.blockSignals(True)
        self.spin_x_max.blockSignals(True)
        self.spin_y_min.blockSignals(True)
        self.spin_y_max.blockSignals(True)
        self.chk_manual_scale.blockSignals(True)

        self.chk_manual_scale.setChecked(True)
        self.spin_x_min.setValue(x_min_data)
        self.spin_x_max.setValue(x_max_data)
        self.spin_y_min.setValue(y_min_data)
        self.spin_y_max.setValue(y_max_data)

        self.spin_x_min.blockSignals(False)
        self.spin_x_max.blockSignals(False)
        self.spin_y_min.blockSignals(False)
        self.spin_y_max.blockSignals(False)
        self.chk_manual_scale.blockSignals(False)

        self._apply_axis_limits()
        if len(self.data_t) > 1:
            t_min = float(self.data_t[0])
            t_max = float(self.data_t[-1])
            t_pad = max(0.05, (t_max - t_min) * 0.02)
            self.plot_yt.setXRange(t_min - t_pad, t_max + t_pad, padding=0)

        self.status_bar.showMessage(
            f"Auto skala dopasowana: X = [{x_min_data:.3f} V .. {x_max_data:.3f} V], "
            f"Y = [{y_min_data:.3f} V .. {y_max_data:.3f} V]"
        )

    def _apply_axis_limits(self):
        manual = self.chk_manual_scale.isChecked()
        self.spin_x_min.setEnabled(manual)
        self.spin_x_max.setEnabled(manual)
        self.spin_y_min.setEnabled(manual)
        self.spin_y_max.setEnabled(manual)

        x_min = self.spin_x_min.value()
        x_max = self.spin_x_max.value()
        y_min = self.spin_y_min.value()
        y_max = self.spin_y_max.value()

        if x_min >= x_max:
            x_max = x_min + 0.1
        if y_min >= y_max:
            y_max = y_min + 0.1

        # Aktualizacja przerywanej ramki pomocniczej na wykresie X-Y
        self.roi_box.setData(
            x=[x_min, x_max, x_max, x_min, x_min],
            y=[y_min, y_min, y_max, y_max, y_min],
        )

        if manual:
            x_pad = (x_max - x_min) * 0.03
            y_pad = (y_max - y_min) * 0.03
            self.plot_xy.enableAutoRange(axis="xy", enable=False)
            self.plot_xy.setXRange(x_min - x_pad, x_max + x_pad, padding=0)
            self.plot_xy.setYRange(y_min - y_pad, y_max + y_pad, padding=0)

            yt_min = min(x_min, y_min)
            yt_max = max(x_max, y_max)
            yt_pad = (yt_max - yt_min) * 0.05
            self.plot_yt.enableAutoRange(axis="y", enable=False)
            self.plot_yt.setYRange(yt_min - yt_pad, yt_max + yt_pad, padding=0)
        else:
            self.plot_xy.enableAutoRange(axis="xy", enable=True)
            self.plot_yt.enableAutoRange(axis="y", enable=True)

    def _update_curve_style(self):
        style = self.combo_style.currentData()
        if style == "line":
            self.curve_xy.setPen(pg.mkPen(color="#00f5d4", width=1.8))
            self.curve_xy.setSymbol(None)
        elif style == "scatter":
            self.curve_xy.setPen(None)
            self.curve_xy.setSymbol("o")
            self.curve_xy.setSymbolSize(5)
            self.curve_xy.setSymbolBrush(pg.mkBrush("#00f5d4"))
            self.curve_xy.setSymbolPen(None)
        else:
            self.curve_xy.setPen(pg.mkPen(color="#00f5d4", width=1.2))
            self.curve_xy.setSymbol("o")
            self.curve_xy.setSymbolSize(5)
            self.curve_xy.setSymbolBrush(pg.mkBrush("#00f5d4"))
            self.curve_xy.setSymbolPen(None)

    def start_acquisition(self):
        if self.worker is not None and self.worker.isRunning():
            return

        self.clear_data()

        fs = self.spin_fs.value()
        duration = self.spin_duration.value()
        in_range = float(self.combo_range.currentData())
        auto_stop_x = self.chk_auto_stop_x.isChecked()
        min_peak_x = self.spin_min_peak_x.value()
        zero_x = self.spin_zero_x.value()
        simulate = self.chk_simulate.isChecked()

        csv_path = None
        if self.chk_auto_record.isChecked():
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            csv_path = os.path.abspath(f"scan_xy_{timestamp}.csv")
            self.lbl_filepath.setText(f"Zapis do: {os.path.basename(csv_path)}")

        self.worker = AD2AcquisitionWorker(
            sample_rate_hz=fs,
            input_range_v=in_range,
            duration_s=duration,
            auto_stop_on_x_return=auto_stop_x,
            min_peak_x_v=min_peak_x,
            zero_thresh_x_v=zero_x,
            simulate=simulate,
            csv_filepath=csv_path,
        )
        self.worker.data_ready.connect(self._on_new_data)
        self.worker.status_message.connect(self.status_bar.showMessage)
        self.worker.error_occurred.connect(self._on_worker_error)
        self.worker.acquisition_finished.connect(self._on_worker_finished)

        # Blokada kontrolek na czas pomiaru
        self.btn_start.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.btn_load_csv.setEnabled(False)
        self.btn_filter_xy.setEnabled(False)
        self.btn_restore_raw.setEnabled(False)
        self.spin_fs.setEnabled(False)
        self.spin_duration.setEnabled(False)
        self.combo_range.setEnabled(False)
        self.chk_auto_stop_x.setEnabled(False)
        self.spin_min_peak_x.setEnabled(False)
        self.spin_zero_x.setEnabled(False)
        self.chk_simulate.setEnabled(False)
        self.chk_auto_record.setEnabled(False)

        self.worker.start()

    def stop_acquisition(self):
        if self.worker is not None and self.worker.isRunning():
            self.status_bar.showMessage("Zatrzymywanie akwizycji...")
            self.worker.stop()

    def clear_data(self):
        self.data_t = np.empty(0, dtype=np.float64)
        self.data_x = np.empty(0, dtype=np.float64)
        self.data_y = np.empty(0, dtype=np.float64)
        self._raw_backup_t = None
        self._raw_backup_x = None
        self._raw_backup_y = None
        if hasattr(self, "btn_restore_raw"):
            self.btn_restore_raw.setEnabled(False)
        if hasattr(self, "curve_raw_bg"):
            self.curve_raw_bg.setData([], [])
        self.curve_xy.setData([], [])
        self.cursor_xy.setData([], [])
        self.cursor_sample_marker.setData([], [])
        self.curve_xt.setData([], [])
        self.curve_yt.setData([], [])
        self.lbl_val_x.setText("0.0000 V")
        self.lbl_val_y.setText("0.0000 V")
        self.lbl_samples.setText("0 (0.0 s)")
        self._plot_dirty = False
        self._update_cursor_readout()

    def _on_new_data(self, arr_t: np.ndarray, arr_x: np.ndarray, arr_y: np.ndarray):
        self.data_t = np.concatenate((self.data_t, arr_t))
        self.data_x = np.concatenate((self.data_x, arr_x))
        self.data_y = np.concatenate((self.data_y, arr_y))
        self._plot_dirty = True

    def _refresh_plots(self):
        if not self._plot_dirty or len(self.data_t) == 0:
            return

        self._plot_dirty = False
        max_pts = self.spin_max_points.value()

        view_t = self.data_t[-max_pts:]
        view_x = self.data_x[-max_pts:]
        view_y = self.data_y[-max_pts:]

        self.curve_xy.setData(view_x, view_y)
        self.cursor_xy.setData([view_x[-1]], [view_y[-1]])

        self.curve_xt.setData(view_t, view_x)
        self.curve_yt.setData(view_t, view_y)

        self.lbl_val_x.setText(f"{view_x[-1]:8.4f} V")
        self.lbl_val_y.setText(f"{view_y[-1]:8.4f} V")
        self.lbl_samples.setText(f"{len(self.data_t)} ({self.data_t[-1]:.2f} s)")
        self._update_cursor_readout()

    def _on_worker_error(self, message: str):
        QMessageBox.warning(self, "Błąd komunikacji / pomiaru", message)
        self.status_bar.showMessage(f"Błąd: {message.splitlines()[0]}")

    def _on_worker_finished(self):
        self._refresh_plots()
        self.btn_start.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.btn_load_csv.setEnabled(True)
        self.btn_filter_xy.setEnabled(True)
        self.spin_fs.setEnabled(True)
        self.spin_duration.setEnabled(True)
        self.combo_range.setEnabled(True)
        self.chk_auto_stop_x.setEnabled(True)
        self.spin_min_peak_x.setEnabled(self.chk_auto_stop_x.isChecked())
        self.spin_zero_x.setEnabled(self.chk_auto_stop_x.isChecked())
        self.chk_simulate.setEnabled(True)
        self.chk_auto_record.setEnabled(True)

    def apply_filter_xy_to_current_data(self):
        """
        Przetwarza obecny przebieg (po akwizycji lub wczytany z pliku) przez kompletny
        algorytm naukowy opracowany w pliku filter_xy.py:
          1. Wykrycie aktywnego, monotonicznego odcinka skanu: filter_xy.detect_active_scan()
          2. Rekonstrukcja gładkiej osi X (regresja liniowa x(t) przy R^2 >= 0.9999 lub Savitzky-Golay)
          3. Sortowanie monotoniczne po zrekonstruowanej osi X
          4. Filtracja Savitzky'ego-Golaya na kanale Y: filter_xy.savgol_filter()
          5. Diagnostyka szumu HF oraz zachowania wysokości głównego piku
        """
        if self.worker is not None and self.worker.isRunning():
            QMessageBox.warning(self, "Pomiar w toku", "Zatrzymaj pomiar przed uruchomieniem filtracji.")
            return

        # Jeśli użytkownik kliknie Filtruj ponownie (np. po zmianie okna SG), filtrujemy zawsze od oryginału
        if self._raw_backup_x is not None and len(self._raw_backup_x) > 0:
            src_t = self._raw_backup_t.copy()
            src_x = self._raw_backup_x.copy()
            src_y = self._raw_backup_y.copy()
        else:
            if len(self.data_x) < 10:
                QMessageBox.information(
                    self,
                    "Za mało danych",
                    "Brak wystarczającej liczby punktów pomiarowych do filtracji (wymagane min. 10 punktów).",
                )
                return
            src_t = self.data_t.copy()
            src_x = self.data_x.copy()
            src_y = self.data_y.copy()
            self._raw_backup_t = src_t.copy()
            self._raw_backup_x = src_x.copy()
            self._raw_backup_y = src_y.copy()

        window = int(self.spin_sg_window.value())
        if window % 2 == 0:
            window += 1
            self.spin_sg_window.setValue(window)
        polyorder = int(self.spin_sg_poly.value())
        if polyorder >= window:
            polyorder = max(1, window - 2)
            self.spin_sg_poly.setValue(polyorder)

        try:
            t_all = src_t.tolist()
            x_all = src_x.tolist()
            y_all = src_y.tolist()

            # 1. Estymacja kroku kwantyzacji ADC i detekcja właściwego odcinka skanu (z filter_xy.py)
            q_x = filter_xy.estimate_quantization_step(x_all)
            i_start, i_end, direction = filter_xy.detect_active_scan(t_all, x_all, q_x)

            t_seg = t_all[i_start : i_end + 1]
            x_raw = x_all[i_start : i_end + 1]
            y_raw = y_all[i_start : i_end + 1]

            if len(x_raw) < 5:
                # Fallback gdyby skan był bardzo krótki lub nietypowy
                t_seg = t_all
                x_raw = x_all
                y_raw = y_all
                direction = 1 if x_raw[-1] >= x_raw[0] else -1

            if direction == -1:
                t_seg = list(reversed(t_seg))
                x_raw = list(reversed(x_raw))
                y_raw = list(reversed(y_raw))

            # 2. Rekonstrukcja gładkiej osi X (tak jak w filter_xy.py --x-mode auto)
            a_lin, b_lin, r2_lin, resid_x_std = filter_xy.linear_regression(t_seg, x_raw)
            if r2_lin >= 0.9999 and (q_x == 0 or resid_x_std <= 2.0 * q_x):
                x_mode_used = "linear"
                x_est = [a_lin + b_lin * ti for ti in t_seg]
            else:
                x_mode_used = "savgol"
                x_win = min(
                    len(x_raw) if len(x_raw) % 2 == 1 else len(x_raw) - 1,
                    max(51, window * 3),
                )
                if x_win % 2 == 0:
                    x_win -= 1
                if x_win >= 5:
                    x_est = filter_xy.savgol_filter(x_raw, x_win, polyorder=2)
                else:
                    x_est = list(x_raw)

            # 3. Uporządkowanie rosnąco po zrekonstruowanej osi X
            order = sorted(range(len(x_est)), key=lambda i: x_est[i])
            t_sorted = [t_seg[i] for i in order]
            x_raw_sorted = [x_raw[i] for i in order]
            x_est_sorted = [x_est[i] for i in order]
            y_raw_sorted = [y_raw[i] for i in order]

            # 4. Filtracja Savitzky'ego-Golaya na kanale Y (z filter_xy.py)
            y_sg = filter_xy.savgol_filter(y_raw_sorted, window, polyorder)

            # 5. Diagnostyka redukcji szumu HF i zachowania piku
            hf_raw = filter_xy.estimate_hf_noise(y_raw_sorted)
            hf_sg = filter_xy.estimate_hf_noise(y_sg)

            # Pokaż wycięty surowy przebieg jako półprzezroczysty cień w tle na wykresie X-Y
            self.curve_raw_bg.setData(
                np.array(x_raw_sorted, dtype=np.float64),
                np.array(y_raw_sorted, dtype=np.float64),
            )

            # Zastąp główne dane przefiltrowanym przebiegiem (x_est, y_savgol)
            # Aby dolny wykres czasowy X(t)/Y(t) był również uporządkowany w czasie,
            # przywracamy kolejność czasową dla tablic (lub zachowujemy monotoniczne x_est)
            self.data_t = np.array(t_sorted, dtype=np.float64)
            self.data_x = np.array(x_est_sorted, dtype=np.float64)
            self.data_y = np.array(y_sg, dtype=np.float64)

            self.btn_restore_raw.setEnabled(True)
            self._plot_dirty = True
            self._refresh_plots()
            self.auto_scale_to_data()

            rejected_pts = len(x_all) - len(x_est_sorted)
            self.status_bar.showMessage(
                f"Filtracja filter_xy.py zakończona (SG W={window}, p={polyorder}, oś X: {x_mode_used}, R²={r2_lin:.5f}) | "
                f"Aktywne pkt: {len(x_est_sorted)} (odrzucono: {rejected_pts}) | "
                f"Szum HF: {hf_raw*1000:.2f} mV -> {hf_sg*1000:.3f} mV"
            )
        except Exception as exc:
            QMessageBox.warning(self, "Błąd filtracji filter_xy", f"Nie udało się przetworzyć danych:\n{exc}")

    def restore_raw_unfiltered_data(self):
        """Przywraca surowe dane sprzed filtracji filter_xy.py."""
        if self._raw_backup_x is None or len(self._raw_backup_x) == 0:
            return

        self.data_t = self._raw_backup_t.copy()
        self.data_x = self._raw_backup_x.copy()
        self.data_y = self._raw_backup_y.copy()
        self.curve_raw_bg.setData([], [])
        self.btn_restore_raw.setEnabled(False)

        self._plot_dirty = True
        self._refresh_plots()
        self.auto_scale_to_data()
        self.status_bar.showMessage("Przywrócono surowe (nieprzefiltrowane) dane pomiarowe.")

    def load_data_from_csv(self):
        """Wczytuje wcześniej zapisany skan z pliku CSV, wyświetla go i automatycznie skaluje osie."""
        if self.worker is not None and self.worker.isRunning():
            QMessageBox.warning(self, "Pomiar w toku", "Zatrzymaj bieżący pomiar przed wczytaniem pliku.")
            return

        filepath, _ = QFileDialog.getOpenFileName(
            self,
            "Wczytaj skan X-Y z pliku CSV",
            "",
            "Pliki CSV (*.csv);;Wszystkie pliki (*)",
        )
        if not filepath:
            return

        t_list = []
        x_list = []
        y_list = []

        try:
            with open(filepath, mode="r", encoding="utf-8", errors="ignore") as f:
                reader = csv.reader(f)
                for row in reader:
                    if not row:
                        continue
                    first_cell = row[0].strip()
                    if first_cell.startswith("#") or first_cell.lower().startswith("time"):
                        continue
                    try:
                        if len(row) >= 3:
                            t_val = float(row[0])
                            x_val = float(row[1])
                            y_val = float(row[2])
                        elif len(row) == 2:
                            t_val = float(len(t_list))
                            x_val = float(row[0])
                            y_val = float(row[1])
                        else:
                            continue
                        t_list.append(t_val)
                        x_list.append(x_val)
                        y_list.append(y_val)
                    except ValueError:
                        continue

            if not x_list:
                QMessageBox.warning(
                    self,
                    "Brak danych",
                    "Wybrany plik CSV nie zawiera poprawnych wierszy z danymi pomiarowymi.",
                )
                return

            self.clear_data()
            arr_t = np.array(t_list, dtype=np.float64)
            arr_x = np.array(x_list, dtype=np.float64)
            arr_y = np.array(y_list, dtype=np.float64)

            trim_info = None
            if self.chk_auto_stop_x.isChecked():
                arr_t, arr_x, arr_y, trim_info = trim_completed_scan_arrays(arr_t, arr_x, arr_y)

            self.data_t = arr_t
            self.data_x = arr_x
            self.data_y = arr_y

            self.lbl_filepath.setText(f"Wczytano: {os.path.basename(filepath)}")
            self._plot_dirty = True
            self._refresh_plots()

            # Automatyczna skala po wczytaniu pliku CSV
            self.auto_scale_to_data()

            # Ustaw kursor w połowie zakresu wczytanych danych X
            x_mid = 0.5 * (float(np.min(self.data_x)) + float(np.max(self.data_x)))
            self.vline_cursor.setValue(x_mid)
            self._update_cursor_readout()

            if trim_info:
                self.status_bar.showMessage(
                    f"Wczytano {len(self.data_t)} próbek z {os.path.basename(filepath)} | {trim_info}"
                )
            else:
                self.status_bar.showMessage(
                    f"Wczytano {len(self.data_t)} próbek z pliku: {os.path.basename(filepath)} (wykonano Auto skalę)"
                )
        except OSError as e:
            QMessageBox.critical(self, "Błąd odczytu", f"Nie udało się otworzyć pliku:\n{e}")

    def export_current_data_to_csv(self):
        if len(self.data_t) == 0:
            QMessageBox.information(self, "Brak danych", "Bufor pomiarowy jest pusty.")
            return

        default_name = f"eksport_xy_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
        filepath, _ = QFileDialog.getSaveFileName(
            self,
            "Zapisz dane skanu X-Y do pliku CSV",
            default_name,
            "Pliki CSV (*.csv);;Wszystkie pliki (*)",
        )
        if not filepath:
            return

        try:
            with open(filepath, mode="w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(
                    [
                        f"# Eksport Rejestratora X-Y AD2 | {datetime.now().isoformat()}",
                        f"Fs={self.spin_fs.value()}Hz",
                        f"Samples={len(self.data_t)}",
                    ]
                )
                writer.writerow(["Time_s", "Channel1_X_V", "Channel2_Y_V"])
                for t_val, x_val, y_val in zip(self.data_t, self.data_x, self.data_y):
                    writer.writerow([f"{t_val:.6f}", f"{x_val:.6f}", f"{y_val:.6f}"])
            self.status_bar.showMessage(f"Zapisano pomyślnie {len(self.data_t)} punktów do: {filepath}")
        except OSError as e:
            QMessageBox.critical(self, "Błąd zapisu", f"Nie udało się zapisać pliku:\n{e}")

    def closeEvent(self, event):
        if self.worker is not None and self.worker.isRunning():
            self.worker.stop()
            self.worker.wait(2000)
        event.accept()


def main():
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setWindowIcon(QIcon("ad2_xy_recorder.ico"))
    window = XYRecorderWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
