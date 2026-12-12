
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

El procesamiento digital de señales (DSP) constituye un núcleo operativo fundamental en los sistemas de Radio Definida por Software (SDR), al permitir implementar funciones de filtrado selectivo, conformación espectral y análisis frecuencial mediante software sobre muestras digitalizadas. En receptores SDR como el **ADALM-PLUTO**, las señales se procesan en banda base compleja mediante componentes en fase y cuadratura ($I/Q$), lo que facilita aislar componentes de interés, atenuar interferencias fuera de banda y evaluar el comportamiento real del transceptor frente a modelos teóricos[cite: 25, 26].

Dentro de las estructuras de filtrado digital en tiempo discreto, los filtros de Respuesta Finita al Impulso (FIR) son ampliamente utilizados en sistemas de comunicaciones por su estabilidad incondicional y su capacidad de ofrecer fase lineal cuando cumplen condiciones de simetría en sus coeficientes, evitando distorsiones de fase en la banda de paso. Al emplear métodos de diseño por enventanado —como la ventana de **Hamming**—, es posible controlar el compromiso entre el ancho de transición y el nivel de atenuación de los lóbulos laterales frente a las oscilaciones del truncamiento ideal (fenómeno de Gibbs).

Este proyecto corresponde al **Proyecto del Segundo Parcial (APE)** de la asignatura **Electrónica II (`TEP220342`)** de la Carrera de Telecomunicaciones en la **Universidad Nacional de Chimborazo (UNACH)**, bajo la guía del **Mgs. Giovanny Cuzco**[cite: 25]. Su objetivo general es diseñar filtros FIR **paso alto** (corte en **$250\text{ kHz}$**) y **paso banda** (**$300\text{ a }400\text{ kHz}$**) de **64 coeficientes** con ventana **Hamming** a una frecuencia de muestreo de **$2{,}5\text{ MSPS}$**, y verificar su respuesta sobre señales $I/Q$ capturadas con el **ADALM-PLUTO** (así como documentar la ruta alterna con señales $I/Q$ sintéticas) mediante `scipy.signal`, gráficas de respuesta en frecuencia y espectros comparados, mediciones de atenuación en banda de rechazo y rizado en banda de paso, avances semanales comentados y repositorio de GitHub[cite: 25, 26].

---

## 2. Marco Teórico

### 2.1 Muestreo en Tiempo Discreto, Frecuencia de Nyquist y Señales Complejas ($I/Q$)

Cuando una señal continua en el tiempo se muestrea uniformemente a una frecuencia de muestreo $f_s$ (fijada en **$2{,}5\text{ MSPS}$**, es decir, $f_s = 2{,}5 \times 10^6\text{ muestras/s}$ y período de muestreo $T_s = 1/f_s = 0{,}4\ \mu\text{s}$), el intervalo de frecuencias libres de aliasing para señales reales se extiende hasta la frecuencia de Nyquist:[cite: 25]

$$f_N = \frac{f_s}{2} = 1{,}25\text{ MHz}$$

En un receptor SDR como el **ADALM-PLUTO**, la conversión en cuadratura produce una señal discreta compleja en banda base formada por una componente en fase $I[n]$ y una componente en cuadratura $Q[n]$:[cite: 25]

$$x[n] = I[n] + j\,Q[n]$$

El uso de señales complejas $I/Q$ aporta propiedades analíticas importantes en DSP y SDR:

* **Representación bilateral del espectro:** Una señal compleja permite distinguir frecuencias positivas y negativas en el rango $[-f_s/2, +f_s/2)$, evitando la simetría conjugada obligatoria de las señales puramente reales.
* **Magnitud y fase instantáneas:** A partir de $I[n]$ y $Q[n]$ se obtienen directamente la envolvente $|x[n]| = \sqrt{I^2[n] + Q^2[n]}$ y la fase $\angle x[n] = \operatorname{atan2}(Q[n], I[n])$, fundamentales para el análisis espectral y la evaluación de señales multitono antes y después del filtrado.
* **Condición de Nyquist para muestreo complejo:** En banda base compleja muestreada a $f_s$, el rango espectral unificado abarca un ancho de banda total de $f_s$ ($2{,}5\text{ MHz}$), con componentes positivas hasta $+f_s/2$ y negativas hasta $-f_s/2$.

---

### 2.2 Ecuación en Diferencias, Función de Transferencia y Fase Lineal de Filtros FIR

Un filtro digital FIR causal de longitud $N$ (número de coeficientes o *taps*; en este proyecto **$N = 64$**) relaciona la secuencia de entrada $x[n]$ con la secuencia de salida $y[n]$ mediante una suma ponderada finita:[cite: 25]

$$y[n] = \sum_{k=0}^{N-1} h[k]\,x[n - k]$$

donde $h[k]$ son los coeficientes del filtro y el orden del filtro es $M = N - 1$ (para $N = 64$, el orden es $M = 63$). Aplicando la Transformada $Z$ unilateral/bilateral en condiciones iniciales nulas, la función de transferencia es:

$$H(z) = \frac{Y(z)}{X(z)} = \sum_{k=0}^{N-1} h[k]\,z^{-k}$$

Evaluando en la circunferencia unitaria ($z = e^{j\omega}$, con frecuencia angular normalizada $\omega = 2\pi f / f_s \in [0, \pi]$ para frecuencias positivas hasta Nyquist), se obtiene la respuesta en frecuencia:

$$H(e^{j\omega}) = \sum_{k=0}^{N-1} h[k]\,e^{-j\omega k} = |H(e^{j\omega})|\,e^{j\theta(\omega)}$$

#### Propiedades fundamentales en sistemas de comunicaciones

1. **Estabilidad BIBO inherente:** Como $H(z)$ no posee denominadores con polos distintos de $z = 0$, su respuesta al impulso tiene duración finita ($h[k] = 0$ para $k < 0$ y $k \ge N$), por lo que siempre es sumable absolutamente ($\sum_{k=-\infty}^{\infty} |h[k]| < \infty$) y estable ante cualquier entrada acotada.
2. **Fase lineal y retardo de grupo constante:** Si los coeficientes cumplen simetría par $h[k] = h[N - 1 - k]$, la fase en las bandas de paso varía linealmente con $\omega$, lo que implica un retardo de grupo $\tau_g(\omega)$ constante:

$$\tau_g(\omega) = -\frac{d\theta(\omega)}{d\omega} = \frac{N - 1}{2}\text{ muestras} = \frac{N - 1}{2\,f_s}\text{ segundos}$$

Para $N = 64$ y $f_s = 2{,}5\text{ MSPS}$, el retardo de grupo teórico es $\tau_g = 31{,}5\text{ muestras} = 12{,}6\ \mu\text{s}$[cite: 25]. Un retardo constante garantiza que todas las componentes frecuenciales dentro de la banda de paso experimenten el mismo desplazamiento temporal sin dispersión de fase.
3. **Efecto de longitud par ($N = 64$, Tipo II):** Un filtro FIR simétrico de longitud par ($N$ par) corresponde a un filtro FIR Tipo II, cuya respuesta en frecuencia tiene un cero forzado en $\omega = \pi$ (frecuencia de Nyquist, $f_N = f_s/2 = 1{,}25\text{ MHz}$). Este aspecto debe tenerse en cuenta al especificar filtros paso alto con `scipy.signal` manteniendo exactamente $64$ coeficientes[cite: 25].

---

### 2.3 Método de Ventanas, Fenómeno de Gibbs y Ventana de Hamming

El diseño de un filtro FIR mediante enventanado parte de una respuesta en frecuencia ideal deseada $H_d(e^{j\omega})$ (por ejemplo, ganancia $1$ en la banda de paso y $0$ en la banda de rechazo). Su respuesta al impulso ideal $h_d[n]$ se obtiene mediante la transformada inversa en tiempo discreto:

$$h_d[n] = \frac{1}{2\pi}\int_{-\pi}^{\pi} H_d(e^{j\omega})\,e^{j\omega n}\,d\omega$$

En general, $h_d[n]$ es infinita y no causal. Truncarla directamente a $N$ muestras equivale a multiplicarla por una ventana rectangular:

$$w_{\text{rect}}[n] = \begin{cases} 1, & 0 \le n \le N - 1 \\ 0, & \text{en otro caso} \end{cases}$$

El truncamiento abrupto produce el **fenómeno de Gibbs**: oscilaciones persistentes (overshoot/undershoot) cerca de las frecuencias de corte que no desaparecen al aumentar $N$, limitando la atenuación del primer lóbulo lateral a unos $-13\text{ dB}$ respecto al lóbulo principal.

Para suavizar el truncamiento, se aplica una ventana $w[n]$ de longitud $N$ centrada en el índice de simetría:

$$h[n] = h_d[n]\,w[n], \qquad 0 \le n \le N - 1$$

En el dominio de la frecuencia, la multiplicación en el tiempo corresponde a la convolución circular/periódica con el espectro $W(e^{j\omega})$ de la ventana:

$$H(e^{j\omega}) = \frac{1}{2\pi}\int_{-\pi}^{\pi} H_d(e^{j\theta})\,W\!\left(e^{j(\omega - \theta)}\right)d\theta$$

#### Ecuación y características de la ventana de Hamming

La ventana de Hamming de longitud $N$ está definida por:

$$w[n] = 0{,}54 - 0{,}46\cos\!\left(\frac{2\pi n}{N - 1}\right), \qquad 0 \le n \le N - 1$$

Sus propiedades principales son:

* **Lóbulos laterales:** Reduce el primer lóbulo lateral aproximadamente a $-43\text{ dB}$ por debajo del lóbulo principal y ofrece una atenuación de banda de rechazo de orden de $\sim 53\text{ dB}$ en diseños de ventana estándar.
* **Ancho de banda de transición:** El ancho aproximado de la zona de transición entre banda de paso y banda de rechazo para la ventana de Hamming es:

$$\Delta f_{\text{trans}} \approx \frac{3{,}3\,f_s}{N}$$

Con $f_s = 2{,}5\text{ MSPS}$ y $N = 64$, esto equivale a un ancho de transición de referencia de $\Delta f_{\text{trans}} \approx 128{,}9\text{ kHz}$[cite: 25].
* **Compromiso de diseño:** Aumentar $N$ estrecha la banda de transición a costa de mayor retardo de grupo y mayor costo computacional; elegir una ventana más selectiva mejora el rechazo de lóbulos laterales a costa de ensanchar la transición.

---

### 2.4 Respuestas Ideales y Especificaciones de los Filtros del Proyecto

Con frecuencia normalizada $\omega_c = 2\pi f_c / f_s$ y centro de simetría $\alpha = \frac{N-1}{2}$ (donde $\operatorname{sinc}(x) = \frac{\sin(\pi x)}{\pi x}$):

1. **Filtro FIR Paso Alto ($f_c = 250\text{ kHz}$):**[cite: 25]  
   Su respuesta al impulso ideal se expresa como:

   $$h_{d,\text{HP}}[n] = \delta[n - \alpha] - \frac{\omega_c}{\pi}\operatorname{sinc}\!\left(\frac{\omega_c}{\pi}(n - \alpha)\right), \qquad \omega_c = \frac{2\pi \cdot 250\text{ kHz}}{2{,}5\text{ MHz}} = 0{,}2\pi\text{ rad}$$

   Deja pasar frecuencias superiores a $250\text{ kHz}$ y atenúa las frecuencias inferiores (como tonos bajos o componente continua).

2. **Filtro FIR Paso Banda ($300\text{ a }400\text{ kHz}$):**[cite: 25]  
   Definido por las frecuencias de corte inferior $f_1 = 300\text{ kHz}$ ($\omega_1 = 0{,}24\pi\text{ rad}$) y superior $f_2 = 400\text{ kHz}$ ($\omega_2 = 0{,}32\pi\text{ rad}$), su respuesta al impulso ideal es la diferencia de dos pasabajos ideales:

   $$h_{d,\text{BPF}}[n] = \frac{\omega_2}{\pi}\operatorname{sinc}\!\left(\frac{\omega_2}{\pi}(n - \alpha)\right) - \frac{\omega_1}{\pi}\operatorname{sinc}\!\left(\frac{\omega_1}{\pi}(n - \alpha)\right)$$

   Conserva las componentes dentro de $[300\text{ kHz}, 400\text{ kHz}]$ y rechaza las señales situadas fuera de ese rango.

---

### 2.5 Estimación Espectral y Métricas de Validación

Para validar los filtros sobre señales $I/Q$ con tonos dentro y fuera de banda, se compara la respuesta en frecuencia del filtro con el espectro estimado de la señal antes y después del filtrado mediante la Transformada Discreta de Fourier (DFT) / FFT o estimación espectral promediada (como el método de Welch con ventana):[cite: 25]

$$X[k] = \sum_{n=0}^{L-1} x[n]\,e^{-j\frac{2\pi}{L}kn}, \qquad k = 0, 1, \dots, L - 1$$

La magnitud en decibelios ($\text{dB}$) de la respuesta en frecuencia se calcula como:

$$|H(f)|_{\text{dB}} = 20\log_{10}\!\left(|H(e^{j2\pi f/f_s})| + \varepsilon\right)$$

donde $\varepsilon$ es una pequeña constante numérica para evitar $\log_{10}(0)$. Las métricas solicitadas en la guía se definen como:[cite: 25]

| Métrica | Fórmula / Definición | Significado físico y de validación |
| :--- | :--- | :--- |
| **Rizado en banda de paso ($R_p$)** | $R_p = \max_{f \in B_p} |H(f)|_{\text{dB}} - \min_{f \in B_p} |H(f)|_{\text{dB}}$ | Indica la variación máxima de ganancia dentro de la banda de paso; valores bajos implican menor distorsión de amplitud entre frecuencias pasadas. |
| **Atenuación en banda de rechazo ($A_s$)** | $A_s = -\max_{f \in B_s} |H(f)|_{\text{dB}}$ (respecto a $0\text{ dB}$ de referencia) | Mide cuánto se suprimen las componentes fuera de la banda de paso en la respuesta del filtro. |
| **Atenuación efectiva por tono ($\Delta P_{\text{tono}}$)** | $\Delta P_{\text{tono}} = P_{\text{antes}}(f_k) - P_{\text{después}}(f_k)\ [\text{dB}]$ | Cuantifica en el espectro de la señal $I/Q$ la reducción real de cada tono de prueba al aplicar el filtro FIR. |
| **Respuesta en fase ($\theta(f)$)** | $\theta(f) = \operatorname{unwrap}\!\left(\angle H(e^{j2\pi f/f_s})\right)$ | Verifica la linealidad de fase en las bandas de interés y permite observar los saltos de fase donde la magnitud cruza ceros o lóbulos. |

---

### 2.6 Herramientas de Software y Hardware del Proyecto

* **ADALM-PLUTO y `pyadi-iio`:** Receptor/transceptor SDR utilizado para capturar o procesar señales $I/Q$ a $2{,}5\text{ MSPS}$ desde Python, contando con simulación mediante señales $I/Q$ sintéticas (en Python o GNU Radio) como plan alterno y ruta complementaria documentada en el proyecto[cite: 25].
* **`scipy.signal` y `NumPy`:** Librerías de Python empleadas para calcular los coeficientes de los filtros de $64$ taps con ventana Hamming, obtener magnitud y fase (`freqz`), filtrar las secuencias $I/Q$ (`lfilter` / convolución) y analizar los espectros antes y después del filtrado[cite: 25].
* **Control de versiones (GitHub):** Repositorio obligatorio con commits regulares por integrante, scripts comentados semanales, `README.md`, gráficas y reportes de validación espectral, complementado con el informe en PDF y el enlace de GitHub en Moodle[cite: 25, 26].

## Estructura del repositorio

- `docs/`: Documentación y archivos relacionados con el proyecto.
- `src/`: Código fuente y archivos de diseño.
- `results/`: Resultados, pruebas y evidencias del proyecto.
