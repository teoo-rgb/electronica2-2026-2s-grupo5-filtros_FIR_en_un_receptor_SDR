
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

El procesamiento digital de señales (DSP) constituye un núcleo operativo fundamental en los sistemas de Radio Definida por Software (SDR), al permitir implementar funciones de filtrado selectivo, conformación espectral y análisis frecuencial mediante software sobre muestras digitalizadas. En receptores SDR como el **ADALM-PLUTO**, las señales se procesan en banda base compleja mediante componentes en fase y cuadratura ($I/Q$), lo que facilita aislar componentes de interés, atenuar interferencias fuera de banda y evaluar el comportamiento real del transceptor frente a modelos teóricos.

Dentro de las estructuras de filtrado digital en tiempo discreto, los filtros de Respuesta Finita al Impulso (FIR) son ampliamente utilizados en sistemas de comunicaciones por su estabilidad incondicional y su capacidad de ofrecer fase lineal cuando cumplen condiciones de simetría en sus coeficientes, evitando distorsiones de fase en la banda de paso. Al emplear métodos de diseño por enventanado —como la ventana de **Hamming**—, es posible controlar el compromiso entre el ancho de transición y el nivel de atenuación de los lóbulos laterales frente a las oscilaciones del truncamiento ideal (fenómeno de Gibbs).

Este proyecto corresponde al **Proyecto del Segundo Parcial (APE)** de la asignatura **Electrónica II (`TEP220342`)** de la Carrera de Telecomunicaciones en la **Universidad Nacional de Chimborazo (UNACH)**, bajo la guía del **Mgs. Giovanny Cuzco**. Su objetivo general es diseñar filtros FIR **paso alto** (corte en **$250\text{ kHz}$**) y **paso banda** (**$300\text{ a }400\text{ kHz}$**) de **64 coeficientes** con ventana **Hamming** a una frecuencia de muestreo de **$2{,}5\text{ MSPS}$**, y verificar su respuesta sobre señales $I/Q$ capturadas con el **ADALM-PLUTO** (así como documentar la ruta alterna con señales $I/Q$ sintéticas) mediante `scipy.signal`, gráficas de respuesta en frecuencia y espectros comparados, mediciones de atenuación en banda de rechazo y rizado en banda de paso, avances semanales comentados y repositorio de GitHub.

---

## 2. Marco Teórico

### 2.1 Muestreo en Tiempo Discreto, Frecuencia de Nyquist y Señales Complejas ($I/Q$)

Cuando una señal continua en el tiempo se muestrea uniformemente a una frecuencia de muestreo $f_s$ (fijada en **$2{,}5\text{ MSPS}$**, es decir, $f_s = 2{,}5 \times 10^6\text{ muestras/s}$ y período de muestreo $T_s = 1/f_s = 0{,}4\ \mu\text{s}$), el intervalo de frecuencias libres de aliasing para señales reales se extiende hasta la frecuencia de Nyquist:

$$f_N = \frac{f_s}{2} = 1{,}25\text{ MHz}$$

En un receptor SDR como el **ADALM-PLUTO**, la conversión en cuadratura produce una señal discreta compleja en banda base formada por una componente en fase $I[n]$ y una componente en cuadratura $Q[n]$:

$$x[n] = I[n] + j\,Q[n]$$

El uso de señales complejas $I/Q$ aporta propiedades analíticas importantes en DSP y SDR:

* **Representación bilateral del espectro:** Una señal compleja permite distinguir frecuencias positivas y negativas en el rango $[-f_s/2, +f_s/2)$, evitando la simetría conjugada obligatoria de las señales puramente reales.
* **Magnitud y fase instantáneas:** A partir de $I[n]$ y $Q[n]$ se obtienen directamente la envolvente $\lvert x[n]\rvert = \sqrt{I^2[n] + Q^2[n]}$ y la fase $\angle x[n] = \mathrm{atan2}(Q[n], I[n])$, fundamentales para el análisis espectral y la evaluación de señales multitono antes y después del filtrado.
* **Condición de Nyquist para muestreo complejo:** En banda base compleja muestreada a $f_s$, el rango espectral unificado abarca un ancho de banda total de $f_s$ ($2{,}5\text{ MHz}$), con componentes positivas hasta $+f_s/2$ y negativas hasta $-f_s/2$.

---

### 2.2 Ecuación en Diferencias, Función de Transferencia y Fase Lineal de Filtros FIR

Un filtro digital FIR causal de longitud $N$ (número de coeficientes o *taps*; en este proyecto **$N = 64$**) relaciona la secuencia de entrada $x[n]$ con la secuencia de salida $y[n]$ mediante una suma ponderada finita:

$$y[n] = \sum_{k=0}^{N-1} h[k]\,x[n - k]$$

donde $h[k]$ son los coeficientes del filtro y el orden del filtro es $M = N - 1$ (para $N = 64$, el orden es $M = 63$). Aplicando la Transformada $Z$ en condiciones iniciales nulas, la función de transferencia es:

$$H(z) = \frac{Y(z)}{X(z)} = \sum_{k=0}^{N-1} h[k]\,z^{-k}$$

Evaluando en la circunferencia unitaria ($z = e^{j\omega}$, con frecuencia angular normalizada $\omega = 2\pi f / f_s \in [0, \pi]$ para frecuencias positivas hasta Nyquist), se obtiene la respuesta en frecuencia:

$$H(e^{j\omega}) = \sum_{k=0}^{N-1} h[k]\,e^{-j\omega k} = \lvert H(e^{j\omega})\rvert\,e^{j\theta(\omega)}$$

#### Propiedades fundamentales en sistemas de comunicaciones

1. **Estabilidad BIBO inherente:** Como $H(z)$ no posee denominadores con polos distintos de $z = 0$, su respuesta al impulso tiene duración finita ($h[k] = 0$ para $k < 0$ y $k \ge N$), por lo que siempre es sumable absolutamente ($\sum_{k=-\infty}^{\infty} \lvert h[k]\rvert < \infty$) y estable ante cualquier entrada acotada.
2. **Fase lineal y retardo de grupo constante:** Si los coeficientes cumplen simetría par $h[k] = h[N - 1 - k]$, la fase en las bandas de paso varía linealmente con $\omega$, lo que implica un retardo de grupo $\tau_g(\omega)$ constante:

$$\tau_g(\omega) = -\frac{d\theta(\omega)}{d\omega} = \frac{N - 1}{2}\text{ muestras} = \frac{N - 1}{2\,f_s}\text{ segundos}$$

Para $N = 64$ y $f_s = 2{,}5\text{ MSPS}$, el retardo de grupo teórico es $\tau_g = 31{,}5\text{ muestras} = 12{,}6\ \mu\text{s}$. Un retardo constante garantiza que todas las componentes frecuenciales dentro de la banda de paso experimenten el mismo desplazamiento temporal sin dispersión de fase.
3. **Efecto de longitud par ($N = 64$, Tipo II):** Un filtro FIR simétrico de longitud par ($N$ par) corresponde a un filtro FIR Tipo II, cuya respuesta en frecuencia tiene un cero forzado en $\omega = \pi$ (frecuencia de Nyquist, $f_N = f_s/2 = 1{,}25\text{ MHz}$). Este aspecto debe tenerse en cuenta al especificar filtros paso alto con `scipy.signal` manteniendo exactamente $64$ coeficientes.

---

### 2.3 Método de Ventanas, Fenómeno de Gibbs y Ventana de Hamming

El diseño de un filtro FIR mediante enventanado parte de una respuesta en frecuencia ideal deseada $H_d(e^{j\omega})$ (por ejemplo, ganancia $1$ en la banda de paso y $0$ en la banda de rechazo). Su respuesta al impulso ideal $h_d[n]$ se obtiene mediante la transformada inversa en tiempo discreto:

$$h_d[n] = \frac{1}{2\pi}\int_{-\pi}^{\pi} H_d(e^{j\omega})\,e^{j\omega n}\,d\omega$$

En general, $h_d[n]$ es infinita y no causal. Truncarla directamente a $N$ muestras equivale a multiplicarla por una ventana rectangular:

$$w_{\text{rect}}[n] = \begin{cases} 1, & 0 \le n \le N - 1 \\ 0, & \text{en otro caso} \end{cases}$$

El truncamiento abrupto produce el **fenómeno de Gibbs**: oscilaciones persistentes (*overshoot*/*undershoot*) cerca de las frecuencias de corte que no desaparecen al aumentar $N$, limitando la atenuación del primer lóbulo lateral a unos $-13\text{ dB}$ respecto al lóbulo principal.

Para suavizar el truncamiento, se aplica una ventana $w[n]$ de longitud $N$ centrada en el índice de simetría:

$$h[n] = h_d[n]\,w[n], \qquad 0 \le n \le N - 1$$

En el dominio de la frecuencia, la multiplicación en el tiempo corresponde a la convolución periódica con el espectro $W(e^{j\omega})$ de la ventana:

$$H(e^{j\omega}) = \frac{1}{2\pi}\int_{-\pi}^{\pi} H_d(e^{j\theta})\,W\!\left(e^{j(\omega - \theta)}\right)d\theta$$

#### Ecuación y características de la ventana de Hamming

La ventana de Hamming de longitud $N$ está definida por:

$$w[n] = 0{,}54 - 0{,}46\cos\!\left(\frac{2\pi n}{N - 1}\right), \qquad 0 \le n \le N - 1$$

Sus propiedades principales son:

* **Lóbulos laterales:** Reduce el primer lóbulo lateral aproximadamente a $-43\text{ dB}$ por debajo del lóbulo principal y ofrece una atenuación de banda de rechazo del orden de $\sim 53\text{ dB}$ en diseños de ventana estándar.
* **Ancho de banda de transición:** El ancho aproximado de la zona de transición entre banda de paso y banda de rechazo para la ventana de Hamming es:

$$\Delta f_{\text{trans}} \approx \frac{3{,}3\,f_s}{N}$$

Con $f_s = 2{,}5\text{ MSPS}$ y $N = 64$, esto equivale a un ancho de transición de referencia de $\Delta f_{\text{trans}} \approx 128{,}9\text{ kHz}$.
* **Compromiso de diseño:** Aumentar $N$ estrecha la banda de transición a costa de mayor retardo de grupo y mayor costo computacional; elegir una ventana más selectiva mejora el rechazo de lóbulos laterales a costa de ensanchar la transición.

---

### 2.4 Respuestas Ideales y Especificaciones de los Filtros del Proyecto

Con frecuencia normalizada $\omega_c = 2\pi f_c / f_s$ y centro de simetría $\alpha = \frac{N-1}{2}$, donde la función seno cardinal normalizada se define como:

$$\mathrm{sinc}(x) = \frac{\sin(\pi x)}{\pi x}$$

1. **Filtro FIR Paso Alto ($f_c = 250\text{ kHz}$):**  
   Su respuesta al impulso ideal se expresa como:

   $$h_{d,\text{HP}}[n] = \delta[n - \alpha] - \frac{\omega_c}{\pi}\,\mathrm{sinc}\!\left(\frac{\omega_c}{\pi}(n - \alpha)\right), \qquad \omega_c = \frac{2\pi \cdot 250\text{ kHz}}{2{,}5\text{ MHz}} = 0{,}2\pi\text{ rad}$$

   Deja pasar frecuencias superiores a $250\text{ kHz}$ y atenúa las frecuencias inferiores (como tonos bajos o componente continua).

2. **Filtro FIR Paso Banda ($300\text{ a }400\text{ kHz}$):**  
   Definido por las frecuencias de corte inferior $f_1 = 300\text{ kHz}$ ($\omega_1 = 0{,}24\pi\text{ rad}$) y superior $f_2 = 400\text{ kHz}$ ($\omega_2 = 0{,}32\pi\text{ rad}$), su respuesta al impulso ideal es la diferencia de dos pasabajos ideales:

   $$h_{d,\text{BPF}}[n] = \frac{\omega_2}{\pi}\,\mathrm{sinc}\!\left(\frac{\omega_2}{\pi}(n - \alpha)\right) - \frac{\omega_1}{\pi}\,\mathrm{sinc}\!\left(\frac{\omega_1}{\pi}(n - \alpha)\right)$$

   Conserva las componentes dentro de $[300\text{ kHz}, 400\text{ kHz}]$ y rechaza las señales situadas fuera de ese rango.

---

### 2.5 Estimación Espectral y Métricas de Validación

Para validar los filtros sobre señales $I/Q$ con tonos dentro y fuera de banda, se compara la respuesta en frecuencia del filtro con el espectro estimado de la señal antes y después del filtrado mediante la Transformada Discreta de Fourier (DFT) / FFT o estimación espectral promediada (como el método de Welch con ventana):

$$X[k] = \sum_{n=0}^{L-1} x[n]\,e^{-j\frac{2\pi}{L}kn}, \qquad k = 0, 1, \dots, L - 1$$

La magnitud en decibelios ($\text{dB}$) de la respuesta en frecuencia se calcula como:

$$\lvert H(f)\rvert_{\text{dB}} = 20\log_{10}\!\left(\lvert H(e^{j2\pi f/f_s})\rvert + \varepsilon\right)$$

donde $\varepsilon$ es una pequeña constante numérica para evitar $\log_{10}(0)$. Las métricas solicitadas en la guía se definen como:

| Métrica | Fórmula / Definición | Significado físico y de validación |
| :--- | :--- | :--- |
| **Rizado en banda de paso ($R_p$)** | $R_p = \max_{f \in B_p} \lvert H(f)\rvert_{\text{dB}} - \min_{f \in B_p} \lvert H(f)\rvert_{\text{dB}}$ | Indica la variación máxima de ganancia dentro de la banda de paso; valores bajos implican menor distorsión de amplitud entre frecuencias pasadas. |
| **Atenuación en banda de rechazo ($A_s$)** | $A_s = -\max_{f \in B_s} \lvert H(f)\rvert_{\text{dB}}$ | Mide cuánto se suprimen las componentes fuera de la banda de paso en la respuesta del filtro respecto a $0\text{ dB}$. |
| **Atenuación efectiva por tono ($\Delta P_{\text{tono}}$)** | $\Delta P_{\text{tono}} = P_{\text{antes}}(f_k) - P_{\text{después}}(f_k)\ [\text{dB}]$ | Cuantifica en el espectro de la señal $I/Q$ la reducción real de cada tono de prueba al aplicar el filtro FIR. |
| **Respuesta en fase ($\theta(f)$)** | $\theta(f) = \mathrm{unwrap}\!\left(\angle H(e^{j2\pi f/f_s})\right)$ | Verifica la linealidad de fase en las bandas de interés y permite observar los saltos de fase donde la magnitud cruza ceros o lóbulos. |

---

### 2.6 Herramientas de Software y Hardware del Proyecto

* **ADALM-PLUTO y `pyadi-iio`:** Receptor/transceptor SDR utilizado para capturar o procesar señales $I/Q$ a $2{,}5\text{ MSPS}$ desde Python, contando con simulación mediante señales $I/Q$ sintéticas (en Python o GNU Radio) como plan alterno y ruta complementaria documentada en el proyecto.
* **`scipy.signal` y `NumPy`:** Librerías de Python empleadas para calcular los coeficientes de los filtros de $64$ taps con ventana Hamming, obtener magnitud y fase (`freqz`), filtrar las secuencias $I/Q$ (`lfilter` / convolución) y analizar los espectros antes y después del filtrado.
* **Control de versiones (GitHub):** Repositorio obligatorio con commits regulares por integrante, scripts comentados semanales, `README.md`, gráficas y reportes de validación espectral, complementado con el informe en PDF y el enlace de GitHub en Moodle.

## Estructura del repositorio

- `docs/`: Documentación y archivos relacionados con el proyecto.
- `src/`: Código fuente y archivos de diseño.
- `results/`: Resultados, pruebas y evidencias del proyecto.


---

## 2.7 Arquitectura general de un receptor SDR y flujo de procesamiento

Un sistema de Radio Definida por Software (SDR) traslada al dominio digital varias funciones que tradicionalmente se realizaban mediante circuitos analógicos. En un receptor SDR, la señal de radiofrecuencia es recibida por la etapa de radiofrecuencia (RF), acondicionada y convertida a muestras digitales. En el caso del ADALM-PLUTO, el transceptor permite configurar parámetros como la frecuencia central, la frecuencia de muestreo y la ganancia de recepción mediante una interfaz de software.

Una vez obtenidas las muestras, el procesamiento puede organizarse en las siguientes etapas:

1. **Recepción:** la antena y la etapa de RF reciben la señal electromagnética.
2. **Conversión a banda base:** el transceptor realiza la conversión en cuadratura y entrega las componentes I y Q.
3. **Digitalización:** las señales se representan mediante muestras discretas.
4. **Preprocesamiento:** se comprueba la cantidad de muestras, el tipo de dato, la presencia de valores inválidos y el nivel de señal.
5. **Filtrado digital:** se aplican los coeficientes FIR diseñados para seleccionar las frecuencias de interés.
6. **Análisis:** se comparan los espectros, la magnitud, la fase y las métricas antes y después del filtrado.
7. **Visualización y almacenamiento:** se generan gráficas y se guardan los resultados para documentar el experimento.

Esta arquitectura permite modificar las características del receptor sin reemplazar físicamente los filtros. Para cambiar la banda seleccionada basta con recalcular los coeficientes y ejecutar nuevamente el procesamiento digital.

## 2.8 Procesamiento de señales complejas mediante filtros FIR

Las muestras I/Q se representan mediante números complejos. Por esta razón, el filtrado debe conservar tanto la componente real como la imaginaria. Si el filtro FIR posee coeficientes reales, la operación puede aplicarse directamente a la secuencia compleja:

\[
y[n]=\sum_{k=0}^{N-1}h[k]x[n-k]
\]

Considerando \(x[n]=I[n]+jQ[n]\), la salida puede expresarse como:

\[
y[n]=I_y[n]+jQ_y[n]
\]

El filtrado de una señal compleja con coeficientes reales equivale a aplicar el mismo filtro a las secuencias I y Q por separado:

\[
I_y[n]=\sum_{k=0}^{N-1}h[k]I[n-k]
\]

\[
Q_y[n]=\sum_{k=0}^{N-1}h[k]Q[n-k]
\]

Esta propiedad simplifica la implementación y permite mantener la información de amplitud y fase de la señal recibida. No se debe filtrar únicamente la componente I ni descartar Q, porque se perdería parte de la información de la señal compleja.

## 2.9 Consideraciones sobre el retardo y el transitorio del filtro

Un filtro FIR causal necesita disponer de muestras anteriores para calcular cada nueva salida. Por ello, al iniciar el procesamiento aparece un transitorio asociado a las condiciones iniciales del filtro. En una implementación con `lfilter`, el estado inicial normalmente se considera nulo, por lo que las primeras muestras pueden no representar todavía el comportamiento permanente.

Para un FIR simétrico de 64 coeficientes, el retardo de grupo ideal es de 31,5 muestras. A una frecuencia de muestreo de 2,5 MSPS corresponde a:

\[
\tau_g=\frac{31,5}{2,5\times10^6}=12,6\ \mu s
\]

Al comparar las señales de entrada y salida en el dominio temporal, es necesario considerar este retardo. De lo contrario, ambas señales pueden parecer desalineadas aunque el filtro esté funcionando correctamente. Para análisis fuera de línea se puede utilizar filtrado de fase cero, pero este procedimiento no representa un sistema causal en tiempo real y debe identificarse claramente si se utiliza.

## 2.10 Diferencia entre orden, longitud y número de coeficientes

En el diseño de filtros digitales es importante distinguir tres conceptos:

- **Longitud:** número total de coeficientes del filtro.
- **Número de taps:** cantidad de muestras de entrada que intervienen en cada cálculo de salida.
- **Orden:** longitud menos uno.

Por tanto, un filtro de 64 coeficientes tiene 64 taps y orden 63. Esta distinción debe mantenerse en el código, las gráficas y la explicación de resultados para evitar confundir un filtro de orden 64 con uno de 64 coeficientes.

---

# 3. Materiales y herramientas

Para el desarrollo del proyecto se consideran recursos de hardware y software que permiten diseñar, implementar y comprobar los filtros FIR.

## 3.1 Hardware

- **ADALM-PLUTO:** plataforma SDR utilizada para recibir señales y obtener muestras I/Q.
- **Antena compatible:** elemento de recepción de señales de radiofrecuencia dentro de la banda de operación seleccionada.
- **Computadora:** equipo encargado de ejecutar los programas de diseño y procesamiento digital.
- **Cable USB:** permite conectar el ADALM-PLUTO con la computadora.
- **Conexiones y accesorios RF:** elementos necesarios para realizar una conexión adecuada entre la antena y el transceptor.

## 3.2 Software

- **Python:** lenguaje de programación utilizado para desarrollar el algoritmo.
- **NumPy:** permite realizar operaciones numéricas y manipular arreglos de muestras.
- **SciPy:** proporciona funciones para diseñar filtros, calcular respuestas en frecuencia y filtrar señales.
- **Matplotlib:** permite representar las respuestas de magnitud y fase, las señales temporales y los espectros.
- **pyadi-iio:** biblioteca que facilita la configuración y comunicación con dispositivos SDR compatibles.
- **Git y GitHub:** permiten llevar un control de versiones, compartir el código y documentar los avances del grupo.

## 3.3 Función de cada herramienta

La combinación de estas herramientas permite separar el diseño matemático de la adquisición de datos. Los coeficientes se pueden calcular y probar primero con señales generadas por software. Posteriormente, el mismo algoritmo puede utilizarse con muestras adquiridas desde el ADALM-PLUTO, siempre que se mantengan compatibles la frecuencia de muestreo y el formato de los datos.

# 4. Diseño y cálculo de los filtros FIR

## 4.1 Parámetros generales

Los dos filtros comparten la frecuencia de muestreo y la cantidad de coeficientes establecidas para el proyecto.

| Parámetro | Valor |
|---|---:|
| Frecuencia de muestreo | 2,5 MHz |
| Número de coeficientes solicitado | 64 |
| Orden correspondiente | 63 |
| Ventana | Hamming |
| Retardo de grupo ideal para fase lineal | 31,5 muestras |
| Retardo equivalente | 12,6 µs |

## 4.2 Frecuencias normalizadas

La frecuencia de corte normalizada respecto a Nyquist se calcula mediante:

\[
f_{\mathrm{norm}}=\frac{f_c}{f_s/2}
\]

Para el filtro paso alto:

\[
f_{\mathrm{norm,HP}}=\frac{250\,000}{1\,250\,000}=0,2
\]

Para el filtro paso banda:

\[
f_{\mathrm{norm,inf}}=\frac{300\,000}{1\,250\,000}=0,24
\]

\[
f_{\mathrm{norm,sup}}=\frac{400\,000}{1\,250\,000}=0,32
\]

Estos valores permiten establecer las frecuencias de diseño en las funciones de las bibliotecas de procesamiento digital.

## 4.3 Diseño del filtro paso alto

El filtro paso alto permite conservar las componentes superiores a la frecuencia de corte establecida y reducir las componentes de baja frecuencia. En el proyecto se plantea una frecuencia de corte de 250 kHz.

Su utilización resulta útil cuando se requiere eliminar componentes de baja frecuencia, interferencias cercanas a continua o señales no deseadas situadas por debajo de la región de interés.

En la respuesta en frecuencia se debe identificar la banda de rechazo inferior, la región de transición y la banda de paso superior. La frecuencia de corte utilizada por el programa debe documentarse junto con el criterio empleado para medir la transición.

**Observación técnica importante:** un FIR simétrico de longitud par (64 coeficientes, Tipo II) presenta ganancia obligatoriamente nula en Nyquist. Por ello, un paso alto convencional que pretenda mantener una banda de paso hasta Nyquist no puede cumplir esa condición con 64 coeficientes simétricos. Antes de cerrar el diseño se debe confirmar con el docente si se permite utilizar 65 coeficientes para el paso alto, o si se especificará una banda de paso limitada por debajo de Nyquist. Si se mantienen exactamente 64 coeficientes, esta limitación debe explicarse y verificarse en la gráfica; no se debe ocultar ni afirmar que el filtro mantiene ganancia unitaria hasta Nyquist.

## 4.4 Diseño del filtro paso banda

El filtro paso banda permite seleccionar las componentes comprendidas entre 300 kHz y 400 kHz. Las señales que se encuentren por debajo de 300 kHz o por encima de 400 kHz deberán atenuarse, considerando que la transición no es instantánea.

La banda seleccionada tiene un ancho de:

\[
BW=f_2-f_1=400\text{ kHz}-300\text{ kHz}=100\text{ kHz}
\]

La frecuencia central es:

\[
f_0=\frac{f_1+f_2}{2}=\frac{300+400}{2}=350\text{ kHz}
\]

La frecuencia central permite ubicar el intervalo de interés y seleccionar tonos de prueba para comprobar el funcionamiento del filtro.

## 4.5 Selección de la ventana Hamming

La ventana Hamming se utiliza para reducir las oscilaciones que aparecen al truncar la respuesta impulsional ideal. En comparación con una ventana rectangular, proporciona una reducción importante de los lóbulos laterales, aunque produce una transición más ancha.

La selección de esta ventana responde al compromiso entre selectividad y atenuación. Como el proyecto limita la cantidad de coeficientes a 64, el ancho de transición es un factor importante: con una longitud fija no se puede reducir indefinidamente la transición sin cambiar el método de diseño o las especificaciones.

# 5. Implementación computacional en Python

## 5.1 Preparación del entorno

Para ejecutar el proyecto se requiere instalar las bibliotecas necesarias:

```bash
pip install numpy scipy matplotlib
```

Para trabajar con el ADALM-PLUTO también se debe instalar y configurar el entorno de `pyadi-iio`, junto con los controladores y servicios requeridos por el sistema operativo.

## 5.2 Diseño de coeficientes

El siguiente ejemplo muestra el procedimiento de diseño con SciPy. Se utiliza una longitud de 64 para el paso banda. Para el paso alto se muestra una longitud de 65 como alternativa técnicamente compatible con un filtro simétrico que conserva una respuesta no nula en Nyquist. Si la guía exige exactamente 64 coeficientes para ambos filtros, debe acordarse con el docente la especificación de la banda de paso del filtro paso alto antes de implementar esa variante.

```python
import numpy as np
from scipy import signal

fs = 2_500_000

# Filtro paso banda: 64 coeficientes
h_banda = signal.firwin(
    numtaps=64,
    cutoff=[300_000, 400_000],
    window="hamming",
    pass_zero=False,
    fs=fs
)

# Alternativa para paso alto simétrico con respuesta
# no nula en Nyquist: 65 coeficientes.
h_alto_65 = signal.firwin(
    numtaps=65,
    cutoff=250_000,
    window="hamming",
    pass_zero=False,
    fs=fs
)

print("Coeficientes paso banda:", len(h_banda))
print("Coeficientes paso alto alternativo:", len(h_alto_65))
```

La longitud de los coeficientes debe comprobarse mediante `len()`. Esta verificación evita presentar como filtro de 64 coeficientes un diseño que realmente tenga una longitud diferente.

## 5.3 Cálculo de la respuesta en frecuencia

La función `freqz` permite calcular la respuesta compleja del filtro. A partir de ella se obtienen la magnitud y la fase:

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

frecuencia, respuesta = signal.freqz(
    h_banda,
    worN=8192,
    fs=2_500_000
)

magnitud_db = 20 * np.log10(
    np.maximum(np.abs(respuesta), 1e-12)
)

fase = np.unwrap(np.angle(respuesta))

plt.figure(figsize=(10, 5))
plt.plot(frecuencia / 1000, magnitud_db)
plt.xlabel("Frecuencia (kHz)")
plt.ylabel("Magnitud (dB)")
plt.title("Respuesta en frecuencia del filtro FIR paso banda")
plt.grid(True)
plt.tight_layout()
plt.show()

plt.figure(figsize=(10, 5))
plt.plot(frecuencia / 1000, fase)
plt.xlabel("Frecuencia (kHz)")
plt.ylabel("Fase (rad)")
plt.title("Respuesta de fase del filtro FIR paso banda")
plt.grid(True)
plt.tight_layout()
plt.show()
```

## 5.4 Aplicación del filtro a una señal compleja

Una vez obtenidos los coeficientes, se puede procesar una señal I/Q mediante `lfilter`:

```python
from scipy import signal

# x_iq representa una secuencia compleja I + jQ
y_iq = signal.lfilter(h_banda, [1.0], x_iq)
```

El resultado `y_iq` conserva el formato complejo de la señal. Sus partes real e imaginaria corresponden a las nuevas componentes I y Q filtradas.

# 6. Generación de señales I/Q sintéticas

Cuando no se dispone de una captura real del ADALM-PLUTO, se pueden utilizar señales sintéticas para comprobar el algoritmo. Esta alternativa permite controlar las frecuencias, amplitudes y fases de los tonos de prueba.

## 6.1 Señal de prueba multitono

Se propone una señal compleja formada por tres componentes:

- Un tono de 150 kHz, situado por debajo de la banda paso banda.
- Un tono de 350 kHz, ubicado dentro de la banda paso banda.
- Un tono de 600 kHz, situado por encima de la banda paso banda.

La señal puede expresarse como:

\[
x[n]=A_1e^{j2\pi f_1n/f_s}
+A_2e^{j2\pi f_2n/f_s}
+A_3e^{j2\pi f_3n/f_s}
\]

Esta combinación permite observar si el filtro conserva el tono central y reduce los tonos externos.

## 6.2 Código para generar la señal

```python
import numpy as np

fs = 2_500_000
duracion = 0.02
n = np.arange(int(fs * duracion))

f1 = 150_000
f2 = 350_000
f3 = 600_000

x_iq = (
    1.0 * np.exp(1j * 2*np.pi*f1*n/fs) +
    1.0 * np.exp(1j * 2*np.pi*f2*n/fs) +
    1.0 * np.exp(1j * 2*np.pi*f3*n/fs)
)
```

## 6.3 Comparación de espectros

El espectro de la señal debe calcularse antes y después del filtrado, utilizando los mismos parámetros de FFT. Se recomienda representar el eje de frecuencias en kHz y la magnitud en dB.

La comparación debe permitir identificar:

- La presencia de los tres tonos en la señal original.
- La conservación del tono de 350 kHz después del paso banda.
- La reducción de los tonos de 150 kHz y 600 kHz.
- Las diferencias de amplitud producidas por la respuesta real del filtro.

Los valores de atenuación deben calcularse a partir de los datos obtenidos y no estimarse visualmente.

# 7. Captura de señales mediante ADALM-PLUTO

## 7.1 Configuración del dispositivo

Para adquirir muestras reales se debe conectar el ADALM-PLUTO a la computadora mediante USB y comprobar que el dispositivo sea reconocido. Posteriormente, se configura la frecuencia central, la frecuencia de muestreo y la cantidad de muestras que se desea recibir.

La frecuencia central del transceptor no debe confundirse con la frecuencia de muestreo. La primera determina la región de radiofrecuencia sintonizada, mientras que la segunda determina la separación temporal entre las muestras I/Q.

## 7.2 Adquisición de muestras

Con `pyadi-iio` se puede configurar el dispositivo desde Python. El siguiente fragmento es una plantilla de adquisición que requiere que el equipo esté conectado y que la dirección del Pluto corresponda a la configuración local:

```python
import adi
import numpy as np

sdr = adi.Pluto("ip:192.168.2.1")

sdr.sample_rate = 2_500_000
sdr.rx_lo = 915_000_000  # Ejemplo; ajustar a la señal y normativa
sdr.rx_rf_bandwidth = 1_000_000
sdr.rx_buffer_size = 16384
sdr.gain_control_mode_chan0 = "slow_attack"

muestras_iq = sdr.rx()

print("Cantidad de muestras:", len(muestras_iq))
print("Tipo de dato:", muestras_iq.dtype)
```

La frecuencia central del ejemplo es ilustrativa y debe ajustarse a la señal que se vaya a recibir, a la antena utilizada y a las disposiciones aplicables. La captura no garantiza por sí sola que exista una señal útil en esa frecuencia.

## 7.3 Procesamiento de la captura

Una vez adquiridas las muestras, se debe verificar que no existan valores inválidos y que la frecuencia de muestreo utilizada en el diseño coincida con la frecuencia configurada en el dispositivo. Después se aplica el filtro FIR y se comparan los espectros.

Si se modifica la frecuencia de muestreo, también deben revisarse las frecuencias de corte y recalcularse los coeficientes. No es correcto utilizar sin cambios un filtro diseñado para 2,5 MSPS sobre datos adquiridos a otra frecuencia de muestreo.

# 8. Resultados y análisis

Esta sección debe contener los resultados realmente obtenidos durante las pruebas. Para cada filtro se recomienda presentar la gráfica de magnitud, la respuesta de fase, los coeficientes y el espectro de la señal antes y después del procesamiento.

## 8.1 Resultados del filtro paso alto

Se debe comprobar que las componentes inferiores a 250 kHz presenten una reducción de amplitud y que las frecuencias superiores a la región de transición se conserven de acuerdo con la respuesta diseñada.

**Espacio para insertar la gráfica:** respuesta en frecuencia del filtro paso alto.

**Espacio para insertar la gráfica:** espectro de la señal antes y después del paso alto.

## 8.2 Resultados del filtro paso banda

Se debe verificar que el filtro conserve las componentes situadas en el intervalo de 300 a 400 kHz. Las componentes externas a dicho intervalo deben presentar atenuación, teniendo en cuenta el comportamiento gradual de la región de transición.

**Espacio para insertar la gráfica:** respuesta en frecuencia del filtro paso banda.

**Espacio para insertar la gráfica:** comparación espectral antes y después del paso banda.

## 8.3 Tabla de mediciones

Los valores de esta tabla deben completarse con las mediciones obtenidas en Python o con las capturas del dispositivo. No se deben colocar valores supuestos como si fueran resultados experimentales.

| Parámetro evaluado | Paso alto | Paso banda |
|---|---:|---:|
| Frecuencia de corte inferior | 250 kHz | 300 kHz |
| Frecuencia de corte superior | Según especificación final | 400 kHz |
| Número de coeficientes | Registrar diseño utilizado | 64 |
| Rizado en banda de paso | Medir | Medir |
| Atenuación en banda de rechazo | Medir | Medir |
| Retardo de grupo | Calcular según diseño | Calcular según diseño |

## 8.4 Interpretación de resultados

La evaluación debe relacionar las especificaciones iniciales con el comportamiento observado. Si la respuesta presenta una transición amplia, debe analizarse su relación con la longitud limitada del filtro y la ventana seleccionada.

También se debe distinguir entre la respuesta teórica del filtro y el resultado obtenido al procesar una señal. La primera caracteriza al algoritmo, mientras que el segundo depende además de las frecuencias y amplitudes presentes en la señal de entrada, el ruido, la captura y las condiciones de adquisición.

# 9. Validación y criterios de aceptación

Para considerar que el procedimiento de diseño y prueba está correctamente documentado, se recomienda comprobar los siguientes puntos:

1. La frecuencia de muestreo corresponde a 2,5 MSPS durante el diseño y la prueba.
2. La cantidad de coeficientes de cada filtro coincide con la especificación acordada.
3. Se utiliza la ventana Hamming.
4. La respuesta de magnitud permite identificar las bandas de paso, rechazo y transición.
5. La respuesta de fase se analiza en las regiones donde la magnitud no se aproxima a cero.
6. Se compara el espectro de entrada con el espectro de salida.
7. Se calcula el rizado en banda de paso y la atenuación en banda de rechazo.
8. Se documenta si las señales utilizadas son sintéticas o capturadas con el ADALM-PLUTO.
9. Se conservan los scripts y las gráficas para que el procedimiento pueda repetirse.

# 10. Organización del trabajo grupal y control de versiones

El trabajo colaborativo permite distribuir las actividades y mantener un registro de los cambios realizados en el proyecto. Se recomienda que cada integrante contribuya con archivos identificables y comentarios que expliquen las modificaciones.

Una posible distribución de actividades es:

| Actividad | Responsable |
|---|---|
| Investigación del marco teórico y especificaciones | Integrante asignado |
| Diseño matemático y cálculo de coeficientes | Integrante asignado |
| Programación y simulación en Python | Integrante asignado |
| Captura I/Q y pruebas con ADALM-PLUTO | Trabajo coordinado |
| Elaboración del informe y revisión | Todo el grupo |

La distribución definitiva debe reflejar las tareas que realmente realizó cada integrante.

## 10.1 Estructura ampliada del repositorio

```text
Proyecto-FIR-SDR/
│
├── docs/
│   ├── informe.pdf
│   └── evidencias/
│
├── src/
│   ├── diseno_filtros.py
│   ├── generacion_iq.py
│   ├── filtrado_iq.py
│   ├── captura_pluto.py
│   └── analisis_espectral.py
│
├── results/
│   ├── respuestas_frecuencia/
│   ├── espectros/
│   ├── coeficientes/
│   └── mediciones/
│
├── data/
│   ├── senales_sinteticas/
│   └── capturas_pluto/
│
└── README.md
```

El repositorio debe incluir instrucciones para instalar las dependencias, ejecutar los programas y reproducir las gráficas. Si se incluyen capturas reales, es recomendable documentar la frecuencia central, la frecuencia de muestreo y las condiciones de adquisición.

# 11. Limitaciones del proyecto

Durante el diseño y la implementación pueden presentarse limitaciones que deben considerarse al interpretar los resultados:

- La cantidad de coeficientes condiciona el ancho de transición y la selectividad.
- La ventana Hamming reduce los lóbulos laterales, pero no elimina completamente la energía fuera de la banda de paso.
- La adquisición con SDR puede incorporar ruido, interferencias y variaciones de ganancia.
- La calidad de la señal recibida depende de la antena, las conexiones y el entorno de radiofrecuencia.
- Las señales sintéticas permiten comprobar el algoritmo, pero no reemplazan una validación experimental con el dispositivo.
- La aplicación de un filtro causal produce retardo y un transitorio inicial.
- La precisión de las mediciones espectrales depende de la cantidad de muestras, la resolución de la FFT y la ventana utilizada para estimar el espectro.

# 12. Conclusiones

El diseño de filtros FIR constituye una herramienta importante para el procesamiento digital de señales en sistemas de Radio Definida por Software. Mediante el uso de coeficientes calculados por software es posible seleccionar determinadas regiones del espectro y reducir componentes no deseadas sin modificar físicamente el hardware del receptor.

La ventana Hamming permite controlar las oscilaciones producidas por el truncamiento de la respuesta impulsional ideal. Sin embargo, su utilización implica un compromiso entre el ancho de transición y la atenuación de los lóbulos laterales. Por esta razón, el comportamiento final debe comprobarse mediante la respuesta en frecuencia y las mediciones correspondientes.

El procesamiento de señales I/Q permite aplicar los filtros FIR a secuencias complejas, conservando la información de las componentes en fase y cuadratura. Esta característica resulta especialmente útil en receptores SDR, donde las señales se representan en banda base compleja.

La comparación de los espectros antes y después del filtrado permite evaluar si las componentes deseadas se conservan y si las interferencias fuera de banda se reducen. La validación debe realizarse primero con señales sintéticas y, cuando se disponga del equipo, con muestras adquiridas mediante el ADALM-PLUTO.

Finalmente, el proyecto permite integrar conocimientos de electrónica, procesamiento digital de señales, programación y comunicaciones, mostrando cómo los conceptos matemáticos de los filtros FIR pueden aplicarse en un sistema SDR real.

# 13. Recomendaciones

- Verificar la frecuencia de muestreo antes de diseñar los coeficientes y antes de procesar las capturas.
- Mantener identificadas las versiones del código utilizadas para generar cada resultado.
- Comprobar la longitud real de los filtros y documentar cualquier cambio autorizado en las especificaciones.
- Utilizar señales de prueba con frecuencias dentro y fuera de las bandas de paso.
- Comparar las respuestas de magnitud y fase, no solamente el espectro de salida.
- Evitar modificar la ganancia del receptor durante una comparación experimental si se desea mantener condiciones similares.
- Guardar las señales originales y filtradas para facilitar la revisión del procedimiento.
- Incluir en el informe únicamente gráficas y mediciones que hayan sido generadas o verificadas por el grupo.

# 14. Bibliografía

[1] A. V. Oppenheim y R. W. Schafer, *Discrete-Time Signal Processing*, 3.ª ed. Upper Saddle River, NJ: Prentice Hall, 2010.

[2] S. W. Smith, *The Scientist and Engineer's Guide to Digital Signal Processing*. California Technical Publishing, 1997.

[3] SciPy Community, “ scipy.signal.firwin,” *SciPy API Reference*. Disponible en: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.firwin.html

[4] SciPy Community, “scipy.signal.freqz,” *SciPy API Reference*. Disponible en: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.freqz.html

[5] Analog Devices, “ADALM-PLUTO SDR,” documentación oficial del dispositivo. Disponible en: https://www.analog.com/en/resources/evaluation-hardware-and-software/evaluation-boards-kits/adalm-pluto.html

[6] Analog Devices, “pyadi-iio,” documentación y ejemplos de control de dispositivos SDR. Disponible en: https://github.com/analogdevicesinc/pyadi-iio

[7] NumPy Developers, “NumPy documentation.” Disponible en: https://numpy.org/doc/

[8] Matplotlib Development Team, “Matplotlib documentation.” Disponible en: https://matplotlib.org/stable/

# 15. Anexos

En los anexos se deben incorporar los elementos que complementan el desarrollo del proyecto:

- **Anexo A:** Código fuente completo para el diseño de los filtros FIR.
- **Anexo B:** Gráficas de magnitud y fase de los filtros.
- **Anexo C:** Representación de los 64 coeficientes del filtro paso banda y del diseño paso alto finalmente aprobado.
- **Anexo D:** Espectros de las señales I/Q antes y después del filtrado.
- **Anexo E:** Evidencias de conexión y configuración del ADALM-PLUTO, si se realizó la captura.
- **Anexo F:** Enlace y capturas del repositorio GitHub.
- **Anexo G:** Tabla de mediciones y cálculos de validación.
