import ctypes.util
import os

# --- 0. Parche en memoria para localizar CRT y libiio en Windows ---
_dll_iio = r"C:\Windows\System32\libiio1.dll"
if not os.path.exists(_dll_iio):
  _dll_iio = r"C:\Windows\System32\libiio.dll"

_orig_find_library = ctypes.util.find_library


def _windows_find_library(name):
  if name == "c":
    return r"C:\Windows\System32\msvcrt.dll"
  if name in ("iio", "libiio"):
    return _dll_iio
  return _orig_find_library(name)


ctypes.util.find_library = _windows_find_library

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

# --- 1. Parámetros oficiales de la guía (Electrónica II - UNACH) ---
fs = 2.5e6  # Frecuencia de muestreo: 2.5 MSPS
nyq = fs / 2.0  # Frecuencia de Nyquist: 1.25 MHz
numtaps = 64  # 64 coeficientes (orden 63; 64 es par -> paso alto debe compensarse o usar pass_zero=False)
fc_hp = 250e3  # Corte filtro paso alto: 250 kHz
bp_low = 300e3  # Corte inferior paso banda: 300 kHz
bp_high = 400e3  # Corte superior paso banda: 400 kHz

# Nota sobre numtaps=64 (par) en firwin:
# Un filtro FIR Tipo II (numtaps par) tiene cero forzado en Nyquist (fs/2).
# Para que firwin diseñe un paso alto con 64 coeficientes sin error, se usa scale=True
# o 63/65 taps; aquí usamos 64 coeficientes exactos con firwin2 para respetar numtaps = 64.
freqs_hp = [0, fc_hp * 0.85, fc_hp, nyq * 0.96, nyq]
gains_hp = [0.0, 0.0, 1.0, 1.0, 0.0]
h_hp = signal.firwin2(numtaps, freqs_hp, gains_hp, fs=fs, window="hamming")

# Filtro paso banda (300 a 400 kHz, 64 coeficientes, ventana Hamming)
h_bp = signal.firwin(
    numtaps, [bp_low, bp_high], pass_zero=False, fs=fs, window="hamming"
)

# --- 2. Respuesta en frecuencia (Magnitud y Fase) y métricas teóricas ---
w, H_hp = signal.freqz(h_hp, worN=8192, fs=fs)
_, H_bp = signal.freqz(h_bp, worN=8192, fs=fs)

mag_hp_db = 20 * np.log10(np.abs(H_hp) + 1e-12)
mag_bp_db = 20 * np.log10(np.abs(H_bp) + 1e-12)
phase_hp = np.unwrap(np.angle(H_hp))
phase_bp = np.unwrap(np.angle(H_bp))

# Medición de rizado en banda de paso y atenuación en banda de rechazo
# Paso alto: paso [280 kHz, 1200 kHz], rechazo [0, 200 kHz]
pb_hp_mask = (w >= 280e3) & (w <= 1200e3)
sb_hp_mask = w <= 200e3
ripple_hp_db = np.max(mag_hp_db[pb_hp_mask]) - np.min(mag_hp_db[pb_hp_mask])
atten_hp_db = -np.max(mag_hp_db[sb_hp_mask])

# Paso banda: paso [315 kHz, 385 kHz], rechazo [0, 240 kHz] U [460 kHz, 1250 kHz]
pb_bp_mask = (w >= 315e3) & (w <= 385e3)
sb_bp_mask = (w <= 240e3) | (w >= 460e3)
ripple_bp_db = np.max(mag_bp_db[pb_bp_mask]) - np.min(mag_bp_db[pb_bp_mask])
atten_bp_db = -np.max(mag_bp_db[sb_bp_mask])

print("=== MÉTRICAS DE DISEÑO FIR (64 COEFICIENTES, HAMMING, fs=2.5 MSPS) ===")
print(
    f"Filtro Paso Alto (fc = 250 kHz): Rizado banda paso = {ripple_hp_db:.3f}"
    f" dB | Atenuación banda rechazo = {atten_hp_db:.2f} dB"
)
print(
    f"Filtro Paso Banda (300-400 kHz): Rizado banda paso = {ripple_bp_db:.3f}"
    f" dB | Atenuación banda rechazo = {atten_bp_db:.2f} dB"
)

# Gráfica 1: Magnitud y Fase de ambos filtros
fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
axes[0].plot(w / 1e3, mag_hp_db, label="FIR Paso Alto (fc = 250 kHz)")
axes[0].plot(w / 1e3, mag_bp_db, label="FIR Paso Banda (300 - 400 kHz)")
axes[0].set_ylabel("Magnitud (dB)")
axes[0].set_ylim(-100, 5)
axes[0].set_title("Respuesta en Frecuencia de Filtros FIR (64 taps, Hamming)")
axes[0].legend(loc="upper right")
axes[0].grid(True)

axes[1].plot(w / 1e3, phase_hp, label="Fase Paso Alto")
axes[1].plot(w / 1e3, phase_bp, label="Fase Paso Banda")
axes[1].set_xlabel("Frecuencia (kHz)")
axes[1].set_ylabel("Fase desenvuelta (rad)")
axes[1].set_xlim(0, 1250)
axes[1].legend(loc="upper right")
axes[1].grid(True)
plt.tight_layout()
plt.show()

# --- 3. Generación de señal I/Q de prueba con tonos dentro y fuera de banda ---
# Tonos elegidos:
#   - 100 kHz: fuera de banda (rechazado por paso alto y paso banda)
#   - 275 kHz: dentro de paso alto (>250 kHz), fuera de paso banda (<300 kHz)
#   - 350 kHz: dentro de paso alto y dentro de paso banda (300-400 kHz)
#   - 550 kHz: dentro de paso alto (>250 kHz), fuera de paso banda (>400 kHz)
N = 32768
t = np.arange(N) / fs
tonos = [100e3, 275e3, 350e3, 550e3]

iq_tx = sum(np.exp(1j * 2 * np.pi * f * t) for f in tonos)
iq_tx = (iq_tx / np.max(np.abs(iq_tx)) * 0.6).astype(np.complex64)

# --- 4. Captura con ADALM-Pluto en lazo cerrado (o respaldo sintético) ---
usar_pluto = True
uri = "usb:2.3.5"
fc_lo = 433e6  # Portadora RF del lazo cerrado

if usar_pluto:
  try:
    import adi

    sdr = adi.Pluto(uri)
    sdr.sample_rate = int(fs)
    sdr.tx_lo = int(fc_lo)
    sdr.rx_lo = int(fc_lo)
    sdr.tx_rf_bandwidth = int(fs)
    sdr.rx_rf_bandwidth = int(fs)
    sdr.tx_hardwaregain_chan0 = -20
    sdr.gain_control_mode_chan0 = "manual"
    sdr.rx_hardwaregain_chan0 = 25
    sdr.rx_buffer_size = N * 2

    sdr.tx_cyclic_buffer = True
    sdr.tx(iq_tx * (2**14))
    for _ in range(8):
      _ = sdr.rx()
    iq_rx = (sdr.rx() / (2**14))[:N]
    sdr.tx_destroy_buffer()
    fuente = "ADALM-Pluto (lazo cerrado 2.5 MSPS)"
  except Exception as e:
    print(f"Aviso: No se conectó al Pluto ({e}). Usando simulación I/Q.")
    ruido = 0.01 * (np.random.randn(N) + 1j * np.random.randn(N))
    iq_rx = iq_tx + ruido
    fuente = "Simulación sintética I/Q (2.5 MSPS)"
else:
  ruido = 0.01 * (np.random.randn(N) + 1j * np.random.randn(N))
  iq_rx = iq_tx + ruido
  fuente = "Simulación sintética I/Q (2.5 MSPS)"

# --- 5. Aplicación de los filtros FIR sobre la señal I/Q recibida ---
iq_hp = signal.lfilter(h_hp, 1.0, iq_rx)
iq_bp = signal.lfilter(h_bp, 1.0, iq_rx)


# --- 6. Comparación espectral antes y después del filtrado ---
def calc_psd_db(x, fs_val, nperseg=4096):
  f_psd, Pxx = signal.welch(
      x, fs=fs_val, window="hamming", nperseg=nperseg, return_onesided=False
  )
  idx = np.argsort(f_psd)
  f_sorted = f_psd[idx]
  P_db = 10 * np.log10(Pxx[idx] + 1e-18)
  return f_sorted, P_db


f_sp, psd_in = calc_psd_db(iq_rx, fs)
_, psd_hp = calc_psd_db(iq_hp, fs)
_, psd_bp = calc_psd_db(iq_bp, fs)

# Normalizar respecto al pico de entrada
ref_db = np.max(psd_in)
psd_in -= ref_db
psd_hp -= ref_db
psd_bp -= ref_db

# Medición experimental de atenuación en cada tono de prueba
print(f"\n=== VALIDACIÓN ESPECTRAL EN TONOS ({fuente}) ===")
for f_tone in tonos:
  bin_idx = np.argmin(np.abs(f_sp - f_tone))
  p_orig = psd_in[bin_idx]
  p_after_hp = psd_hp[bin_idx]
  p_after_bp = psd_bp[bin_idx]
  print(
      f"Tono {f_tone/1e3:5.0f} kHz -> Entrada: {p_orig:6.2f} dB | "
      f"Paso Alto: {p_after_hp:6.2f} dB (Δ={p_after_hp-p_orig:6.2f} dB) | "
      f"Paso Banda: {p_after_bp:6.2f} dB (Δ={p_after_bp-p_orig:6.2f} dB)"
  )

plt.figure(figsize=(10, 5))
plt.plot(f_sp / 1e3, psd_in, label="Señal I/Q recibida (sin filtrar)", alpha=0.85)
plt.plot(
    f_sp / 1e3, psd_hp, label="Salida FIR Paso Alto (fc = 250 kHz)", linewidth=1.4
)
plt.plot(
    f_sp / 1e3,
    psd_bp,
    label="Salida FIR Paso Banda (300 - 400 kHz)",
    linewidth=1.4,
)
plt.xlim(0, 800)
plt.ylim(-90, 5)
plt.title(f"Comparación Espectral Antes y Después del Filtrado FIR ({fuente})")
plt.xlabel("Frecuencia de banda base (kHz)")
plt.ylabel("Densidad espectral normalizada (dB)")
plt.legend(loc="upper right")
plt.grid(True)
plt.tight_layout()
plt.show()