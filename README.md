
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

El procesamiento digital de señales (DSP) constituye el núcleo operativo de los sistemas modernos de Radio Definida por Software (SDR), permitiendo reemplazar etapas tradicionales de filtrado analógico por algoritmos flexibles, reproducibles y de alta precisión. En receptores de conversión directa (*Zero-IF*) como el transceptor **ADALM-PLUTO**, la señal de radiofrecuencia se traslada a banda base compleja mediante componentes en fase y cuadratura ($I/Q$), lo que exige un control riguroso del espectro para suprimir interferencias fuera de banda, señales de canales adyacentes y desviaciones de corriente continua (*DC offset*) sin degradar la integridad de la información transmitida.

Dentro de las arquitecturas de filtrado digital, los filtros de Respuesta Finita al Impulso (FIR) destacan por garantizar estabilidad incondicional y una respuesta de fase estrictamente lineal, propiedad indispensable en telecomunicaciones para evitar la distorsión por retardo de grupo en señales moduladas. Sin embargo, la implementación práctica de un filtro FIR requiere equilibrar el orden del sistema con la selectividad espectral deseada, recurriendo a técnicas de enventanado —como la ventana de **Hamming**— para atenuar las oscilaciones provocadas por el truncamiento de la respuesta al impulso ideal (fenómeno de Gibbs).

El presente proyecto tiene como propósito diseñar, simular y validar espectralmente dos filtros digitales FIR de **64 coeficientes** enventanados con **Hamming** —uno **paso alto** con frecuencia de corte en **$250\text{ kHz}$** y otro **paso banda** comprendido entre **$300\text{ kHz}$ y $400\text{ kHz}$**— operando a una frecuencia de muestreo de **$2{,}5\text{ MSPS}$**. A través del entorno científico de Python (`scipy.signal`) y la captura de señales $I/Q$ en lazo cerrado mediante la plataforma **ADALM-PLUTO** (complementada con validación mediante señales $I/Q$ sintéticas), se evalúa el desempeño de ambos filtros analizando su respuesta en magnitud y fase, el rizado en la banda de paso y la atenuación alcanzada en la banda de rechazo.

---

## 2. Marco Teórico

### 2.1 Arquitectura de Radio Definida por Software (SDR) y Señales en Banda Base Compleja ($I/Q$)

Un sistema de Radio Definida por Software (SDR, *Software-Defined Radio*) traslada las etapas tradicionales de procesamiento de radiofrecuencia —como el filtrado, la modulación, la demodulación y la sincronización— desde circuitos analógicos dedicados hacia algoritmos ejecutados en procesadores de propósito general o dispositivos lógicos programables. En la arquitectura de un transceptor SDR como el **ADALM-PLUTO** (basado en el transceptor ágil de RF AD9363), la señal se convierte mediante conversión directa (*Zero-IF*) con dos portadoras en cuadratura desfasadas $90^\circ$ y se digitaliza mediante conversores analógico-digitales (ADC) a una tasa de muestreo configurable $f_s$ ($2{,}5\text{ MSPS}$ en este trabajo).

Este proceso genera una representación en **banda base compleja** o señal en cuadratura ($I/Q$), compuesta por una componente en fase $I[n]$ y una componente en cuadratura $Q[n]$:

$$x[n] = I[n] + j\,Q[n]$$

El muestreo complejo presenta dos ventajas fundamentales en el procesamiento digital de señales (DSP) para comunicaciones:

* **Preservación de la asimetría espectral:** A diferencia de las señales reales cuyo espectro es hermítico (simétrico respecto a $0\text{ Hz}$), una señal compleja permite distinguir frecuencias positivas y negativas ($-f_s/2 \le f \le +f_s/2$, con frecuencia de Nyquist $f_N = 1{,}25\text{ MHz}$), aprovechando la totalidad del ancho de banda de muestreo $B = f_s$ sin ambigüedad espectral.
* **Control independiente de amplitud y fase:** Facilita el cálculo directo de la envolvente instantánea $A[n] = \sqrt{I^2[n] + Q^2[n]}$ y de la fase instantánea $\varphi[n] = \operatorname{atan2}(Q[n], I[n])$, esenciales para la estimación espectral mediante la Transformada Rápida de Fourier (FFT) y el filtrado digital selectivo.

---

### 2.2 Filtros Digitales de Respuesta Finita al Impulso (FIR)

Un filtro digital de Respuesta Finita al Impulso (FIR, *Finite Impulse Response*) es un sistema lineal e invariante en el tiempo (LTI) cuya salida $y[n]$ depende exclusivamente de una combinación lineal ponderada de la muestra actual y un número finito de muestras pasadas de la entrada $x[n]$. Su ecuación en diferencias está dada por:

$$y[n] = \sum_{k=0}^{N-1} h[k]\,x[n - k] = \sum_{k=0}^{M} b_k\,x[n - k]$$

donde:
* $N$ es la longitud del filtro (número de coeficientes o *taps*, fijado en **$N = 64$** para este proyecto).
* $M = N - 1$ corresponde al orden del polinomio del filtro ($M = 63$).
* $h[k] = b_k$ representa la respuesta al impulso finita del sistema para $0 \le k \le N - 1$.

Aplicando la Transformada $Z$, la función de transferencia del filtro FIR resulta ser un polinomio en $z^{-1}$:

$$H(z) = \sum_{k=0}^{N-1} h[k]\,z^{-k}$$

#### Ventajas clave en aplicaciones de telecomunicaciones y SDR

1. **Estabilidad incondicional (BIBO):** Al carecer de lazos de realimentación, todos los polos de $H(z)$ se ubican en el origen del plano $z$ ($z = 0$), garantizando que el filtro sea siempre estable ante cualquier entrada acotada, sin riesgo de oscilaciones por cuantización de coeficientes.
2. **Fase estrictamente lineal

## Estructura del repositorio

- `docs/`: Documentación y archivos relacionados con el proyecto.
- `src/`: Código fuente y archivos de diseño.
- `results/`: Resultados, pruebas y evidencias del proyecto.
