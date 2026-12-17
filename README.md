# Proyecto Final: Medición Diferencial de Fotopletismografía (Dual-PPG) y Estimación No Invasiva de Presión Arterial mediante Desacoplo Hemodinámico

Repositorio técnico y base de datos experimental del proyecto final de **Instrumentación Biomédica**.

* **Institución:** Universidad Veracruzana — Facultad de Instrumentación Electrónica
* **Experiencia Educativa:** Tópicos Avanzados de Ingeniería en Instrumentación Electrónica II: Instrumentación Biomédica (NRC: 16527)
* **Docente:** Dr. Pablo Samuel Luna Lozano
* **Autor:** Aleixs Carbonell Montaño (`ACM`) — `zs23013971@estudiantes.uv.mx`

---

## 1. Objetivo

Implementar un sistema autónomo de adquisición simultánea de electrocardiografía (ECG) y fotopletismografía diferencial en dos sitios vasculares (`ECG + PPG_oreja + PPG_dedo`) basado en ESP32, evaluar el desacoplo hemodinámico entre el Tiempo de Llegada del Pulso ($\mathrm{PAT}_{\text{dedo}}$) y el Tiempo de Tránsito del Pulso diferencial ($\Delta\mathrm{PTT}_{\text{dual}}$) frente a maniobras de precarga (elevación pasiva de piernas) y presoras (prensión manual isométrica), y comparar el desempeño de ocho modelos de regresión por mínimos cuadrados ordinarios (OLS) para estimar presión arterial sistólica (SBP) y diastólica (DBP) frente a un esfigmomanómetro oscilométrico de referencia ($N = 6$ voluntarios, $M = 18$ pares de puntos).

---

## 2. Arquitectura de Hardware y Protocolo Experimental

### Sistema Autónomo de Adquisición (Operación a Batería)
Para garantizar aislamiento galvánico y minimizar la interferencia de línea de $60\,\text{Hz}$, la computadora portátil operó estrictamente con batería durante todas las capturas:

* **Canal Bioeléctrico (ECG — AD8232):** Derivación I alimentada a $3.3\,\text{V}$, conectada a `GPIO 34` (`ADC1`, 12 bits), muestreada a $f_s = 1000\,\text{Hz}$ mediante temporizador hardware (`hw_timer_t`).
* **Canal Bioóptico Proximal (`PPG_OREJA_IR`):** MAX30102 en bus $\text{I}^2\text{C}$ `Wire` (`SDA = GPIO 21`, `SCL = GPIO 22`, `INT1 = GPIO 27`, $400\,\text{kHz}$), colocado en el lóbulo de la oreja derecha con cubierta opaca.
* **Canal Bioóptico Distal (`PPG_DEDO_IR`):** MAX30102 en bus $\text{I}^2\text{C}$ independiente `Wire1` (`SDA = GPIO 18`, `SCL = GPIO 19`, `INT2 = GPIO 26`, $400\,\text{kHz}$), colocado en la falange distal del dedo índice derecho con paño opaco.
* **Configuración óptica idéntica en ambos MAX30102:** modo $\mathrm{SpO}_2$ (canal IR $880\,\text{nm}$), `SAMPLE_AVG = 1`, `SPO2_SR = 400 Hz` ($T_s = 2.5\,\text{ms}$), `LED_PW = 411 us` (18 bits), lectura por interrupción física `INT` con vigilancia de bus $\text{I}^2\text{C}$.
* **Referencia hemodinámica:** esfigmomanómetro digital automático OMRON Intellisense colocado en el brazo izquierdo (contralateral a los sensores ópticos).

### Cohorte Experimental ($N = 6$) y Secuencia de $500\,\text{s}$
* **Voluntarios:** 3 mujeres y 3 hombres (`P2_ACM_SUJ01` a `P2_ACM_SUJ06`), edad $21.67 \pm 1.63\,\text{años}$ ($21\text{--}25$), estatura $174.67 \pm 11.00\,\text{cm}$, peso $73.33 \pm 15.59\,\text{kg}$, distancia arterial diferencial $\Delta L = \Delta L_{\text{brazo}} - \Delta L_{\text{oreja}} = 0.672 \pm 0.041\,\text{m}$ ($0.630\text{--}0.725\,\text{m}$).
* **Secuencia continua sin interrupción (`Etapa`):**
  1. `Etapa 0` ($60\,\text{s}$): reposo inicial tras comando `'S'`.
  2. `Etapa 1` ($120\,\text{s}$): línea base en reposo; baumanómetro disparado en $t = 80\,\text{s}$ de la etapa (`SBP1`, `DBP1`, `FC1`).
  3. `Etapa 2` ($140\,\text{s}$): elevación pasiva de piernas ($45^\circ\text{--}90^\circ$); primeros $20\,\text{s}$ de estabilización postural (descartados en el análisis) + $120\,\text{s}$ efectivos; baumanómetro en los últimos $40\,\text{s}$ (`SBP2`, `DBP2`, `FC2`).
  4. `Etapa 0` ($60\,\text{s}$): recuperación postural con pies en el suelo.
  5. `Etapa 3` ($120\,\text{s}$): $75\,\text{s}$ de prensión manual isométrica (*handgrip*) con mano izquierda (esfuerzo 5–6/10 Borg CR-10) + $45\,\text{s}$ post-esfuerzo con disparo inmediato del baumanómetro (`SBP3`, `DBP3`, `FC3`) y cierre con `'X'`.

> **Nota de privacidad:** Las 6 cartas de consentimiento informado firmadas se conservan en resguardo local y no se publican en este repositorio público para proteger los datos personales de los voluntarios.

---

## 3. Estructura del Repositorio

```text
ProyectoFinal-DualPPG-PresionArterial-ACM/
├── README.md
├── .gitignore
├── Bitacora_P2_Sujetos.csv                 # Antropometría y lecturas OMRON de los 6 voluntarios (6x17)
├── P2_ACM_SUJ01.csv ... P2_ACM_SUJ06.csv   # 6 registros crudos continuos (~500,000 filas c/u, sin filtrar)
├── guardar_ProyectoFinal.m                 # Adquisición serial asistida ESP32 -> CSV con auditoría # QC
├── procesamiento_lote_proyecto_final.m     # Pipeline maestro en lote (SNR, fiduciales, PEP, 8 modelos OLS y figuras)
├── firmware/
│   └── Firmware_DualPPG_P2.ino             # Firmware ESP32 (AD8232 1000 Hz + Dual-MAX30102 400 Hz por INT)
├── Resultados_ProyectoFinal/
│   ├── Resultados_Lote_ProyectoFinal.xlsx  # Libro consolidado de 9 hojas
│   ├── Tablas_CSV/                         # Respaldo plano de las 9 tablas exportadas
│   └── Figuras_300dpi/                     # 6 figuras de calidad de publicación (300 dpi)
└── reporte/                                # Artículo técnico en formato IEEE (LaTeX y PDF, <= 5 páginas)
```

---

## 4. Reproducción en MATLAB

1. Clonar o descargar el repositorio conservando la estructura original.
2. Abrir MATLAB (probado en **R2024a**; requiere únicamente **Signal Processing Toolbox**) en la carpeta raíz del repositorio.
3. Ejecutar en la ventana de comandos:

```matlab
procesamiento_lote_proyecto_final
```

El script realiza de forma completamente reproducible:
* Eliminación de retención de orden cero (ZOH) en ambos canales PPG (`idx = [true; diff(PPG) ~= 0]`) e interpolación por *spline* cúbico a $1000\,\text{Hz}$ (`pchip` para ECG, `nearest` para `Etapa`).
* Control espectral de calidad por PSD de Welch (ventanas Hanning de $4\,\text{s}$, traslape $50\%$, criterio $\mathrm{SNR}_{\text{PPG}} \ge 12\,\text{dB}$) descartando los primeros $20\,\text{s}$ posturales de la Etapa 2.
* Inversión óptica reflectiva (`-PPG`), filtrado Butterworth de 4.º orden en SOS de fase cero (`filtfilt`: $0.5\text{--}15\,\text{Hz}$ en PPG; $0.5\text{--}35\,\text{Hz}$ en ECG), detección de picos R positivos y pie de onda mediante $\arg\max(d\mathrm{PPG}/dt)$, con rechazo trazable de saturación de ECG y atípicos por criterio robusto MAD.
* Cálculo latido a latido en los últimos $40\,\text{s}$ de cada etapa de $\mathrm{PAT}_{\text{oreja}}$, $\mathrm{PAT}_{\text{dedo}}$, $\Delta\mathrm{PTT}_{\text{dual}}$ y $\mathrm{PWV}_{\text{dual}}$, pruebas $t$ pareadas para desacoplo de PEP y ajuste OLS de los 8 modelos (individual $M = 3$ y grupal $N = 6,\, M = 18$).

---

## 5. Resumen de Resultados Principales

### Integridad y Calidad de Señal ($N = 6$, 18 Registros de Etapa)
* **Integridad digital:** $0$ pérdidas TX/RX; $f_{s,\text{ECG}} \in [999.999986,\,1000.000006]\,\text{Hz}$; tasas efectivas ópticas de $385.5\text{--}391.3\,\text{Hz}$; nivel DC crudo estable ($50.6\%\text{--}76.3\%$).
* **Control de calidad SNR:** **18/18 registros ACEPTADOS** ($\mathrm{SNR}_{\text{oreja}} \in [31.71,\,45.02]\,\text{dB}$; $\mathrm{SNR}_{\text{dedo}} \in [30.15,\,49.77]\,\text{dB}$).
* **Retención de latidos:** $808 / 868$ latidos retenidos ($93.1\% \pm 5.7\%$, mínimo $77.5\%$).

### Evolución por Etapa y Desacoplo de PEP ($N = 6$, Media $\pm$ DE)

| Variable | Etapa 1 (Reposo) | Etapa 2 (Piernas) | Etapa 3 (Handgrip) | Cambio E2 − E1 ($p$-valor) |
| :--- | :---: | :---: | :---: | :---: |
| $\mathrm{PAT}_{\text{oreja}}$ (ms) | $191.28 \pm 6.66$ | $185.59 \pm 7.35$ | $185.25 \pm 10.60$ | $-5.69 \pm 4.12$ ($p = 0.0195$) |
| $\mathrm{PAT}_{\text{dedo}}$ (ms) | $257.16 \pm 22.22$ | $259.56 \pm 29.26$ | $260.17 \pm 24.68$ | $+2.40 \pm 17.16$ ($p = 0.7459$) |
| $\Delta\mathrm{PTT}_{\text{dual}}$ (ms) | $65.88 \pm 18.22$ | $73.97 \pm 24.02$ | $74.92 \pm 25.37$ | $+8.09 \pm 14.45$ ($p = 0.2286$) |
| $\mathrm{PWV}_{\text{dual}}$ (m/s) | $11.43 \pm 4.28$ | $10.20 \pm 3.66$ | $10.17 \pm 4.06$ | $-1.23 \pm 1.72$ ($p = 0.1412$) |
| $\mathrm{SBP}$ (mmHg) | $113.83 \pm 8.75$ | $111.00 \pm 10.84$ | $114.33 \pm 8.96$ | $-2.83 \pm 5.78$ ($p = 0.2834$) |
| $\mathrm{DBP}$ (mmHg) | $73.67 \pm 9.91$ | $72.67 \pm 8.14$ | $78.17 \pm 5.27$ | $-1.00 \pm 7.46$ ($p = 0.7558$) |

### Comparativa de los 8 Modelos OLS (Predictores en ms)

Convención de coeficientes de la Sección 5.4: $\widehat{\mathrm{SBP}} = a_i x + b_i$ y $\widehat{\mathrm{DBP}} = c_i x + d_i$, con $x \in \{\Delta\mathrm{PTT}_{\text{dual}}, \ln(\Delta\mathrm{PTT}_{\text{dual}}), \mathrm{PAT}_{\text{dedo}}, \ln(\mathrm{PAT}_{\text{dedo}})\}$.

| Modelo | Símbolos | Individual ($M=3$) $R^2$ | Individual RMSE (mmHg) | Grupal ($M=18$) Pendiente | Grupal Intercepto | Grupal $R^2$ | Grupal RMSE (mmHg) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M1` SBP Lineal ($\Delta\mathrm{PTT}$) | $a_1, b_1$ | $0.546 \pm 0.374$ | $1.29 \pm 1.35$ | $+0.1500$ | $+102.31$ | $0.129$ | $8.26$ |
| `M2` SBP Log ($\Delta\mathrm{PTT}$) | $a_2, b_2$ | $0.544 \pm 0.375$ | $1.31 \pm 1.35$ | $+7.8828$ | $+79.76$ | $0.077$ | $8.50$ |
| `M3` SBP Lineal ($\mathrm{PAT}$) | $a_3, b_3$ | $0.604 \pm 0.391$ | $1.26 \pm 1.24$ | $+0.1727$ | $+68.33$ | $0.208$ | $7.88$ |
| `M4` SBP Log ($\mathrm{PAT}$) | $a_4, b_4$ | $0.603 \pm 0.396$ | $1.26 \pm 1.25$ | $+42.8112$ | $-124.66$ | $0.185$ | $7.99$ |
| `M5` DBP Lineal ($\Delta\mathrm{PTT}$) | $c_1, d_1$ | $0.425 \pm 0.414$ | $3.18 \pm 2.75$ | $-0.0596$ | $+79.10$ | $0.027$ | $7.59$ |
| `M6` DBP Log ($\Delta\mathrm{PTT}$) | $c_2, d_2$ | $0.429 \pm 0.417$ | $3.17 \pm 2.76$ | $-3.4319$ | $+89.33$ | $0.019$ | $7.62$ |
| `M7` DBP Lineal ($\mathrm{PAT}$) | $c_3, d_3$ | $0.505 \pm 0.389$ | $2.38 \pm 2.30$ | $-0.0593$ | $+90.19$ | $0.032$ | $7.56$ |
| `M8` DBP Log ($\mathrm{PAT}$) | $c_4, d_4$ | $0.503 \pm 0.391$ | $2.39 \pm 2.32$ | $-13.8966$ | $+152.00$ | $0.026$ | $7.59$ |
