import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

# --- 1. Parámetros del proyecto (Electrónica II - UNACH) ---
fs = 2.5e6  # Frecuencia de muestreo: 2.5 MSPS
nyq = fs / 2.0  # Frecuencia de Nyquist: 1.25 MHz
numtaps = 64  # 64 coeficientes (ventana Hamming)
fc_hp = 250e3  # Corte filtro paso alto: 250 kHz
bp_low = 300e3  # Límite inferior filtro paso banda: 300 kHz
bp_high = 400e3  # Límite superior filtro paso banda: 400 kHz

# --- 2. Diseño de filtros FIR (64 coeficientes, ventana Hamming) ---
# Paso alto de 64 taps (ganancia 0 en Nyquist para respetar longitud par y firwin2)
freqs_hp = [0, fc_hp * 0.85, fc_hp, nyq * 0.96, nyq]
gains_hp = [0.0, 0.0, 1.0, 1.0, 0.0]
h_hp = signal.firwin2(numtaps, freqs_hp, gains_hp, fs=fs, window="hamming")

# Paso banda de 64 taps (300 a 400 kHz)
h_bp = signal.firwin(
    numtaps, [bp_low, bp_high], pass_zero=False, fs=fs, window="hamming"
)

# --- 3. Respuesta en frecuencia (Magnitud y Fase) y métricas ideales ---
w, H_hp = signal.freqz(h_hp, worN=8192, fs=fs)
_, H_bp = signal.freqz(h_bp, worN=8192, fs=fs)

mag_hp_db = 20 * np.log10(np.abs(H_hp) + 1e-12)
mag_bp_db = 20 * np.log10(np.abs(H_bp) + 1e-12)
phase_hp = np.unwrap(np.angle(H_hp))
phase_bp = np.unwrap(np.angle(H_bp))

# Rizado en banda de paso y atenuación en banda de rechazo
pb_hp_mask = (w >= 280e3) & (w <= 1200e3)
sb_hp_mask = w <= 200e3
ripple_hp_db = np.max(mag_hp_db[pb_hp_mask]) - np.min(mag_hp_db[pb_hp_mask])
atten_hp_db = -np.max(mag_hp_db[sb_hp_mask])

pb_bp_mask = (w >= 315e3) & (w <= 385e3)
sb_bp_mask = (w <= 240e3) | (w >= 460e3)
ripple_bp_db = np.max(mag_bp_db[pb_bp_mask]) - np.min(mag_bp_db[pb_bp_mask])
atten_bp_db = -np.max(mag_bp_db[sb_bp_mask])

print("=== MÉTRICAS IDEALES DE DISEÑO FIR (64 TAPS, HAMMING, fs=2.5 MSPS) ===")
print(
    f"Paso Alto (fc = 250 kHz)  -> Rizado banda paso: {ripple_hp_db:.3f} dB | "
    f"Atenuación banda rechazo: {atten_hp_db:.2f} dB"
)
print(
    f"Paso Banda (300-400 kHz) -> Rizado banda paso: {ripple_bp_db:.3f} dB | "
    f"Atenuación banda rechazo: {atten_bp_db:.2f} dB"
)

fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
axes[0].plot(w / 1e3, mag_hp_db, label="FIR Paso Alto (fc = 250 kHz)")
axes[0].plot(w / 1e3, mag_bp_db, label="FIR Paso Banda (300 - 400 kHz)")
axes[0].set_ylabel("Magnitud (dB)")
axes[0].set_ylim(-100, 5)
axes[0].set_title(
    "Respuesta en Frecuencia Ideal - Filtros FIR (64 taps, Hamming)"
)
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

# --- 4. Señal I/Q sintética con tonos dentro y fuera de banda ---
# Tonos:
#   - 100 kHz: fuera de banda para HPF y BPF
#   - 275 kHz: pasa en HPF (>250 kHz), rechazado en BPF (<300 kHz)
#   - 350 kHz: pasa en HPF y en BPF (300-400 kHz)
#   - 550 kHz: pasa en HPF (>250 kHz), rechazado en BPF (>400 kHz)
N = 32768
t = np.arange(N) / fs
tonos = [100e3, 275e3, 350e3, 550e3]

iq_ideal = sum(np.exp(1j * 2 * np.pi * f * t) for f in tonos)
iq_ideal = (iq_ideal / np.max(np.abs(iq_ideal)) * 0.6).astype(np.complex64)

# --- 5. Filtrado FIR en simulación ---
iq_hp_sim = signal.lfilter(h_hp, 1.0, iq_ideal)
iq_bp_sim = signal.lfilter(h_bp, 1.0, iq_ideal)


def calc_psd_db(x, fs_val, nperseg=4096):
  f_psd, Pxx = signal.welch(
      x, fs=fs_val, window="hamming", nperseg=nperseg, return_onesided=False
  )
  idx = np.argsort(f_psd)
  return f_psd[idx], 10 * np.log10(Pxx[idx] + 1e-18)


f_sp, psd_in = calc_psd_db(iq_ideal, fs)
_, psd_hp = calc_psd_db(iq_hp_sim, fs)
_, psd_bp = calc_psd_db(iq_bp_sim, fs)

ref_db = np.max(psd_in)
psd_in -= ref_db
psd_hp -= ref_db
psd_bp -= ref_db

print("\n=== VALIDACIÓN ESPECTRAL EN SIMULACIÓN SINTÉTICA (2.5 MSPS) ===")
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
plt.plot(f_sp / 1e3, psd_in, label="Señal I/Q sintética (sin filtrar)", alpha=0.85)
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
plt.ylim(-120, 5)
plt.title(
    "Comparación Espectral Antes y Después del Filtrado FIR (Simulación"
    " Sintética)"
)
plt.xlabel("Frecuencia de banda base (kHz)")
plt.ylabel("Densidad espectral normalizada (dB)")
plt.legend(loc="upper right")
plt.grid(True)
plt.tight_layout()
plt.show()