
# Proyecto de Electrónica II - Segundo Parcial 2026-2S

## Información del grupo

- **Universidad:** Universidad Nacional de Chimborazo
- **Carrera:** Telecomunicaciones
- **Asignatura:** Electrónica II
- **Docente:** Mgs. Giovanny Cuzco
- **Semestre:** Cuarto "A"
- **Grupo:** [05]

## Proyecto asignado

**Tema:** Filtros FIR en un receptor SDR

## Integrantes

1. Castro Moreno Alejandro Nicolas
2. Guerrero Egas David Emanuel
3. Naranjo Páramo Cristofer Mateo.


## Objetivo del proyecto

Diseñar filtros FIR paso alto y paso banda de 64 coeficientes con ventana Hamming y verificar su respuesta sobre señales I/Q capturadas con el ADALM-Pluto.

## 1. Introducción

El procesamiento digital de señales (DSP) constituye el núcleo operativo de los sistemas modernos de Radio Definida por Software (SDR), permitiendo reemplazar etapas tradicionales de filtrado analógico por algoritmos flexibles, reproducibles y de alta precisión. En receptores de conversión directa (*Zero-IF*) como el transceptor **ADALM-PLUTO**, la señal de radiofrecuencia es trasladada a banda base compleja mediante componentes en fase y cuadratura (I/Q), lo que exige un control riguroso del espectro para suprimir interferencias fuera de banda, señales de canales adyacentes y desviaciones de corriente continua (*DC offset*) sin degradar la integridad de la información transmitida.

Dentro de las arquitecturas de filtrado digital, los filtros de Respuesta Finita al Impulso (FIR) destacan por garantizar estabilidad incondicional y una respuesta de fase estrictamente lineal, propiedad indispensable en telecomunicaciones para evitar la distorsión por retardo de grupo en señales moduladas. Sin embargo, la implementación práctica de un filtro FIR requiere equilibrar el orden del sistema con la selectividad espectral deseada, recurriendo a técnicas de enventanado —como la ventana de Hamming— para atenuar las oscilaciones provocadas por el truncamiento de la respuesta al impulso ideal (fenómeno de Gibbs).

El presente proyecto tiene como propósito diseñar, simular y validar espectralmente dos filtros digitales FIR de **64 coeficientes** enventanados con **Hamming** —uno paso alto con frecuencia de corte en **250 kHz** y otro paso banda comprendido entre **300 kHz y 400 kHz**— operando a una frecuencia de muestreo de **2,5 MSPS**. A través del entorno científico de Python (`scipy.signal`) y la captura de señales I/Q reales mediante la plataforma ADALM-PLUTO (complementada con validación mediante señales sintéticas), se evalúa el desempeño de ambos filtros analizando su respuesta en magnitud y fase, el rizado en la banda de paso y la atenuación alcanzada en la banda de rechazo.

## 2. Marco Teórico

### 2.1 Arquitectura de Radio Definida por Software (SDR) y Señales en Banda Base Compleja (I/Q)

Un sistema de Radio Definida por Software (SDR, *Software-Defined Radio*) traslada las etapas tradicionales de procesamiento de radiofrecuencia —como el filtrado, la modulación, la demodulación y la sincronización— desde circuitos analógicos dedicados hacia algoritmos ejecutados en procesadores de propósito general o dispositivos lógicos programables. En la arquitectura de un transceptor SDR moderno como el **ADALM-PLUTO** (basado en el transceptor ágil de RF AD9363), la señal capturada por la antena se amplifica, se mezcla mediante conversión directa (*Zero-IF*) con dos portadoras en cuadratura desfasadas 90° y se digitaliza mediante conversores analógico-digitales (ADC) a una tasa de muestreo configurable `fs`.

Este proceso genera una representación en **banda base compleja** o señal en cuadratura (**I/Q**), compuesta por una componente en fase `I[n]` y una componente en cuadratura `Q[n]`:

> **x[n] = I[n] + j · Q[n]**

El muestreo complejo presenta dos ventajas fundamentales en el procesamiento digital de señales (DSP) para comunicaciones:
* **Preservación de la asimetría espectral:** A diferencia de las señales reales cuyo espectro es hermítico (simétrico respecto a 0 Hz), una señal compleja permite distinguir frecuencias positivas y negativas (`-fs/2 ≤ f ≤ +fs/2`), aprovechando la totalidad del ancho de banda de Nyquist `B = fs` sin ambigüedad espectral.
* **Control independiente de amplitud y fase:** Facilita el cálculo directo de la envolvente instantánea `A[n] = √(I²[n] + Q²[n])` y de la fase instantánea `φ[n] = arctan2(Q[n], I[n])`, esenciales para el análisis espectral mediante la Transformada Rápida de Fourier (FFT) y el filtrado digital selectivo.

---

### 2.2 Filtros Digitales de Respuesta Finita al Impulso (FIR)

Un filtro digital de Respuesta Finita al Impulso (FIR, *Finite Impulse Response*) es un sistema lineal e invariante en el tiempo (LTI) cuya salida `y[n]` depende exclusivamente de una combinación lineal ponderada de la muestra actual y un número finito de muestras pasadas de la entrada `x[n]`. Su ecuación en diferencias está dada por:

> **y[n] = ∑ (k = 0 hasta N - 1) h[k] · x[n - k] = ∑ (k = 0 hasta M) bₖ · x[n - k]**

donde:
* `N` es la longitud del filtro (número de coeficientes o *taps*, fijado en `N = 64` para este proyecto).
* `M = N - 1` corresponde al orden del polinomio del filtro (`M = 63`).
* `h[k] = bₖ` representa la respuesta al impulso finita del sistema para `0 ≤ k ≤ N - 1`.

Aplicando la Transformada Z, la función de transferencia del filtro FIR resulta ser un polinomio en `z⁻¹`:

> **H(z) = ∑ (k = 0 hasta N - 1) h[k] · z⁻ᵏ**

#### Ventajas clave en aplicaciones de telecomunicaciones y SDR
1. **Estabilidad incondicional (BIBO):** Al carecer de lazos de realimentación, todos los polos de `H(z)` se encuentran ubicados en el origen del plano z (`z = 0`), garantizando que el filtro sea siempre estable ante cualquier entrada acotada, sin riesgo de oscilaciones por cuantización de coeficientes.
2. **Fase estrictamente lineal:** Si los coeficientes cumplen la condición de simetría par `h[k] = h[N - 1 - k]` (filtros FIR Tipo I cuando `N` es impar, o Tipo II cuando `N` es par), la respuesta en frecuencia presenta un retardo de grupo constante:

> **τg = -dθ(ω)/dω = (N - 1) / 2 muestras**

La linealidad de fase evita la dispersión temporal o distorsión de fase entre las distintas componentes armónicas de una señal modulada, preservando la integridad de la forma de onda y de los símbolos transmitidos.

---

### 2.3 Método de Diseño por Enventanado y Ventana de Hamming

El método de diseño por enventanado (*Windowing Method*) parte de la respuesta en frecuencia ideal deseada `Hd(e^(jω))`, cuya respuesta al impulso ideal `hd[n]` se obtiene mediante la Transformada Inversa de Fourier en Tiempo Discreto (IDTFT):

> **hd[n] = (1 / 2π) · ∫ (de -π a π) Hd(e^(jω)) · e^(jωn) dω**

Dado que `hd[n]` tiene extensión infinita y es no causal, resulta físicamente irrealizable. El truncamiento abrupto de `hd[n]` a `N` muestras equivale a multiplicarla por una ventana rectangular, lo que induce oscilaciones pronunciadas cerca de las discontinuidades de frecuencia (**fenómeno de Gibbs**), degradando tanto el rizado en la banda de paso como la atenuación en la banda de rechazo.

Para mitigar el fenómeno de Gibbs, se pondera `hd[n]` mediante una función ventana suavizada `w[n]` de longitud `N`:

> **h[n] = hd[n] · w[n],   para 0 ≤ n ≤ N - 1**

En el dominio de la frecuencia, esta multiplicación equivale a la convolución periódica `H(e^(jω)) = (1 / 2π) · Hd(e^(jω)) * W(e^(jω))`, donde la forma espectral de `W(e^(jω))` determina el compromiso entre el ancho de la banda de transición (gobernado por el ancho del lóbulo principal) y el nivel de atenuación en la banda de rechazo (gobernado por la amplitud de los lóbulos laterales).

#### Ventana de Hamming
La ventana de Hamming de longitud `N` se define matemáticamente como:

> **w[n] = 0,54 - 0,46 · cos(2πn / (N - 1)),   para 0 ≤ n ≤ N - 1**

Sus propiedades espectrales características son:
* **Atenuación en la banda de rechazo:** Alrededor de **53 dB** de atenuación mínima en el rechazo, con una cancelación optimizada del primer lóbulo lateral (a **-43 dB** respecto al lóbulo principal).
* **Rizado en la banda de paso:** Muy reducido, aproximadamente **±0,0194 dB** (0,22%), asegurando una respuesta plana en las frecuencias de interés.
* **Ancho de transición aproximado:** `Δf ≈ 3,3 · fs / N`. Para los parámetros de diseño del proyecto (`fs = 2,5 MSPS` y `N = 64`), el ancho de transición teórico es `Δf ≈ (3,3 × 2,5 MHz) / 64 ≈ 128,9 kHz`.

---

### 2.4 Formulación de los Filtros Paso Alto (HPF) y Paso Banda (BPF)

Normalizando las frecuencias respecto a la frecuencia de Nyquist `fN = fs / 2` (`ωc = 2π · fc / fs`), las respuestas al impulso ideales centradas en la muestra de simetría `α = (N - 1) / 2` se expresan mediante funciones `sinc(x) = sin(πx) / (πx)`:

1. **Filtro FIR Paso Alto (HPF):**
   Permite el paso de componentes espectrales superiores a la frecuencia de corte `fc = 250 kHz` (`ωc = 2π · 250 kHz / 2,5 MHz = 0,2π rad/muestra`) y rechaza las componentes de baja frecuencia (incluyendo el *offset* de DC propio de receptores Zero-IF):

   > **hd,HPF[n] = δ[n - α] - (ωc / π) · sinc((ωc / π)(n - α))**

2. **Filtro FIR Paso Banda (BPF):**
   Selecciona exclusivamente las señales contenidas dentro de la banda comprendida entre `fc1 = 300 kHz` y `fc2 = 400 kHz` (`ωc1 = 0,24π` y `ωc2 = 0,32π rad/muestra`):

   > **hd,BPF[n] = (ωc2 / π) · sinc((ωc2 / π)(n - α)) - (ωc1 / π) · sinc((ωc1 / π)(n - α))**

En el entorno científico de Python, la función `scipy.signal.firwin` implementa directamente este procedimiento aplicando la ventana de Hamming sobre `hd[n]` y escalando los coeficientes para garantizar ganancia unitaria (`0 dB`) en el centro de la banda de paso.

---

### 2.5 Análisis y Validación Espectral

La validación experimental y en simulación del desempeño de los filtros se fundamenta en la estimación de la Densidad Espectral de Potencia (PSD) antes y después del filtrado mediante la Transformada Discreta de Fourier (DFT), calculada eficientemente con el algoritmo FFT:

> **X[k] = ∑ (n = 0 hasta L - 1) x[n] · e^(-j(2π/L)kn),   para k = 0, 1, ..., L - 1**

Para evaluar cuantitativamente el comportamiento del filtro frente a una señal I/Q multitono (compuesta por tonos dentro y fuera de la banda de interés), se emplean las siguientes métricas normalizadas en decibelios (`dB`):

| Métrica de Validación | Definición Matemática | Interpretación en el Receptor SDR |
| :--- | :--- | :--- |
| **Respuesta en Magnitud (dB)** | `\|H(f)\|dB = 20 · log10(\|H(e^(j2πf/fs))\|)` | Cuantifica la ganancia o atenuación introducida por el filtro en cada componente frecuencial. |
| **Rizado en Banda de Paso (Rp)** | `Rp = max(f ∈ Bp) \|H(f)\|dB - min(f ∈ Bp) \|H(f)\|dB` | Mide la planicidad de la respuesta en la banda deseada; valores cercanos a 0 dB evitan distorsión de amplitud. |
| **Atenuación en Banda de Rechazo (As)** | `As = min(f ∈ Bp) \|H(f)\|dB - max(f ∈ Bs) \|H(f)\|dB` | Determina la capacidad de supresión de interferencias, canales adyacentes y componente DC. |
| **Atenuación de Tonos Fuera de Banda (ΔP)** | `ΔP = Pin(f_fuera) - Pout(f_fuera)` | Verifica sobre el espectro real de la señal I/Q cuánto se atenúan los tonos no deseados tras el filtrado. |

---

### 2.6 Ecosistema Tecnológico de Implementación

* **Hardware SDR (ADALM-PLUTO):** Plataforma de aprendizaje y prototipado de Analog Devices equipada con el transceptor RF AD9363 (cobertura de 325 MHz a 3,8 GHz, extensible vía software, y ancho de banda instantáneo de hasta 20 MHz) y una FPGA Xilinx Zynq-7010. Permite la captura en tiempo real de muestras complejas I/Q hacia la computadora anfitriona a través de la interfaz USB mediante la librería `pyadi-iio`.
* **Procesamiento en Python (`SciPy` / `NumPy`):** El cálculo de coeficientes mediante `scipy.signal.firwin`, la evaluación de la respuesta en frecuencia compleja mediante `scipy.signal.freqz` y el filtrado temporal de bloques I/Q mediante `scipy.signal.lfilter` o `fftconvolve` proporcionan precisión de punto flotante de 64 bits para contrastar el modelo teórico con las mediciones espectrales capturadas.

## Estructura del repositorio

- `docs/`: Documentación y archivos relacionados con el proyecto.
- `src/`: Código fuente y archivos de diseño.
- `results/`: Resultados, pruebas y evidencias del proyecto.
