# Proyecto Final: Medición Diferencial de Fotopletismografía (Dual-PPG) y Estimación No Invasiva de Presión Arterial mediante Desacoplo Hemodinámico

Repositorio técnico y base de datos experimental del proyecto final de **Instrumentación Biomédica**.

* **Institución:** Universidad Veracruzana — Facultad de Instrumentación Electrónica
* **Experiencia Educativa:** Tópicos Avanzados de Ingeniería en Instrumentación Electrónica II: Instrumentación Biomédica (NRC: 16527)
* **Docente:** Dr. Pablo Samuel Luna Lozano
* **Autor:** Aleixs Carbonell Montaño (`ACM`) — `zs23013971@estudiantes.uv.mx`

---

## Accesos Rápidos

* **Reporte técnico (PDF):** [Articulo_IEEE_ProyectoFinal_ACM.pdf](Reporte/Articulo_IEEE_ProyectoFinal_ACM.pdf) — artículo IEEE (5 páginas, doble columna).
* **Carpeta de figuras (300 dpi):** [Resultados_ProyectoFinal/Figuras_300dpi/](Resultados_ProyectoFinal/Figuras_300dpi/) — 6 gráficas generadas en MATLAB.
* **Carpeta de fotografías (Google Drive):** [Ver fotografías del proyecto](https://drive.google.com/drive/folders/1BoH4XvSg39SHT6GrXSq052DQVRTTSrk3?usp=sharing) — evidencias experimentales alojadas en Google Drive.

---

## 1. Objetivo

Implementar un sistema autónomo de adquisición simultánea de electrocardiografía (ECG) y fotopletismografía diferencial en dos sitios vasculares (`ECG + PPG_oreja + PPG_dedo`) basado en ESP32, evaluar el desacoplo hemodinámico entre el Tiempo de Llegada del Pulso (PAT<sub>dedo</sub>) y el Tiempo de Tránsito del Pulso diferencial (ΔPTT<sub>dual</sub>) frente a maniobras de precarga (elevación pasiva de piernas) y presoras (prensión manual isométrica), y comparar el desempeño de ocho modelos de regresión por mínimos cuadrados ordinarios (OLS) para estimar presión arterial sistólica (SBP) y diastólica (DBP) frente a un esfigmomanómetro oscilométrico de referencia (*N* = 6 voluntarios, *M* = 18 pares de puntos).

---

## 2. Arquitectura de Hardware y Protocolo Experimental

### Sistema Autónomo de Adquisición (Operación a Batería)
Para garantizar aislamiento galvánico y minimizar la interferencia de línea de 60 Hz, la computadora portátil operó estrictamente con batería durante todas las capturas:

* **Canal Bioeléctrico (ECG — AD8232):** Derivación I alimentada a 3.3 V, conectada a `GPIO 34` (`ADC1`, 12 bits), muestreada a *f*<sub>s,ECG</sub> = 1000 Hz mediante temporizador hardware (`hw_timer_t`).
* **Canal Bioóptico Proximal (`PPG_OREJA_IR`):** MAX30102 en bus I<sup>2</sup>C `Wire` (`SDA = GPIO 21`, `SCL = GPIO 22`, `INT1 = GPIO 27`, 400 kHz), colocado en el lóbulo de la oreja derecha con cubierta opaca.
* **Canal Bioóptico Distal (`PPG_DEDO_IR`):** MAX30102 en bus I<sup>2</sup>C independiente `Wire1` (`SDA = GPIO 18`, `SCL = GPIO 19`, `INT2 = GPIO 26`, 400 kHz), colocado en la falange distal del dedo índice derecho con paño opaco.
* **Configuración óptica idéntica en ambos MAX30102:** modo SpO<sub>2</sub> (canal IR 880 nm), `SAMPLE_AVG = 1`, `SPO2_SR = 400 Hz` (*T*<sub>s</sub> = 2.5 ms), `LED_PW = 411 µs` (18 bits), lectura por interrupción física `INT` con vigilancia de bus I<sup>2</sup>C.
* **Referencia hemodinámica:** esfigmomanómetro digital automático OMRON Intellisense colocado en el brazo izquierdo (contralateral a los sensores ópticos).

### Cohorte Experimental (*N* = 6) y Secuencia de 500 s
* **Voluntarios:** 3 mujeres y 3 hombres (`P2_ACM_SUJ01` a `P2_ACM_SUJ06`), edad 21.67 ± 1.63 años (21–25), estatura 174.67 ± 11.00 cm, peso 73.33 ± 15.59 kg, distancia arterial diferencial Δ*L* = Δ*L*<sub>brazo</sub> − Δ*L*<sub>oreja</sub> = 0.672 ± 0.041 m (0.630–0.725 m).
* **Secuencia continua sin interrupción (`Etapa`):**
  1. `Etapa 0` (60 s): reposo inicial tras comando `'S'`.
  2. `Etapa 1` (120 s): línea base en reposo; baumanómetro disparado en *t* = 80 s de la etapa (`SBP1`, `DBP1`, `FC1`).
  3. `Etapa 2` (140 s): elevación pasiva de piernas (45°–90°); primeros 20 s de estabilización postural (descartados en el análisis) + 120 s efectivos; baumanómetro en los últimos 40 s (`SBP2`, `DBP2`, `FC2`).
  4. `Etapa 0` (60 s): recuperación postural con pies en el suelo.
  5. `Etapa 3` (120 s): 75 s de prensión manual isométrica (*handgrip*) con mano izquierda (esfuerzo 5–6/10 Borg CR-10) + 45 s post-esfuerzo con disparo inmediato del baumanómetro (`SBP3`, `DBP3`, `FC3`) y cierre con `'X'`.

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
├── Firmware_DualPPG_P2/
│   └── Firmware_DualPPG_P2.ino             # Firmware ESP32 (AD8232 1000 Hz + Dual-MAX30102 400 Hz por INT)
├── Resultados_ProyectoFinal/
│   ├── Resultados_Lote_ProyectoFinal.xlsx  # Libro consolidado de 9 hojas
│   ├── Tablas_CSV/                         # Respaldo plano de las 9 tablas exportadas
│   └── Figuras_300dpi/                     # 6 figuras de calidad de publicación (300 dpi)
└── Reporte/
    ├── Articulo_IEEE_ProyectoFinal_ACM.tex # Código fuente LaTeX (IEEEtran, doble columna)
    └── Articulo_IEEE_ProyectoFinal_ACM.pdf # Artículo técnico compilado (5 páginas exactas, 6 figuras)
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
* Eliminación de retención de orden cero (ZOH) en ambos canales PPG (`idx = [true; diff(PPG) ~= 0]`) e interpolación por *spline* cúbico a 1000 Hz (`pchip` para ECG, `nearest` para `Etapa`).
* Control espectral de calidad por PSD de Welch (ventanas Hanning de 4 s, traslape 50%, criterio SNR<sub>PPG</sub> ≥ 12 dB) descartando los primeros 20 s posturales de la Etapa 2.
* Inversión óptica reflectiva (`-PPG`), filtrado Butterworth de 4.º orden en SOS de fase cero (`filtfilt`: 0.5–15 Hz en PPG; 0.5–35 Hz en ECG), detección de picos R positivos y pie de onda mediante arg max(*d*PPG/*dt*), con rechazo trazable de saturación de ECG y atípicos por criterio robusto MAD.
* Cálculo latido a latido en los últimos 40 s de cada etapa de PAT<sub>oreja</sub>, PAT<sub>dedo</sub>, ΔPTT<sub>dual</sub> y PWV<sub>dual</sub>, pruebas *t* pareadas para desacoplo de PEP y ajuste OLS de los 8 modelos (individual *M* = 3 y grupal *N* = 6, *M* = 18).

---

## 5. Resumen de Resultados Principales

### Integridad y Calidad de Señal (*N* = 6, 18 Registros de Etapa)
* **Integridad digital:** 0 pérdidas TX/RX; *f*<sub>s,ECG</sub> ∈ [999.999986, 1000.000006] Hz; tasas efectivas ópticas de 385.5–391.3 Hz; nivel DC crudo estable (50.6%–76.3%).
* **Control de calidad SNR:** **18/18 registros ACEPTADOS** (SNR<sub>oreja</sub> ∈ [31.71, 45.02] dB; SNR<sub>dedo</sub> ∈ [30.15, 49.77] dB).
* **Retención de latidos:** 808 / 868 latidos retenidos (93.1% ± 5.7%, mínimo 77.5%).

### Evolución por Etapa y Desacoplo de PEP (*N* = 6, Media ± DE)

| Variable | Etapa 1 (Reposo) | Etapa 2 (Piernas) | Etapa 3 (Handgrip) | Cambio E2 − E1 (*p*-valor) |
| :--- | :---: | :---: | :---: | :---: |
| PAT<sub>oreja</sub> (ms) | 191.28 ± 6.66 | 185.59 ± 7.35 | 185.25 ± 10.60 | −5.69 ± 4.12 (**p = 0.0195**) |
| PAT<sub>dedo</sub> (ms) | 257.16 ± 22.22 | 259.56 ± 29.26 | 260.17 ± 24.68 | +2.40 ± 17.16 (*p* = 0.7459) |
| ΔPTT<sub>dual</sub> (ms) | 65.88 ± 18.22 | 73.97 ± 24.02 | 74.92 ± 25.37 | +8.09 ± 14.45 (*p* = 0.2286) |
| PWV<sub>dual</sub> (m/s) | 11.43 ± 4.28 | 10.20 ± 3.66 | 10.17 ± 4.06 | −1.23 ± 1.72 (*p* = 0.1412) |
| SBP (mmHg) | 113.83 ± 8.75 | 111.00 ± 10.84 | 114.33 ± 8.96 | −2.83 ± 5.78 (*p* = 0.2834) |
| DBP (mmHg) | 73.67 ± 9.91 | 72.67 ± 8.14 | 78.17 ± 5.27 | −1.00 ± 7.46 (*p* = 0.7558) |

### Comparativa de los 8 Modelos OLS (Predictores en ms)

Convención de coeficientes de la Sección 5.4: **SBP<sub>est</sub> = *a*<sub>*i*</sub>·*x* + *b*<sub>*i*</sub>** y **DBP<sub>est</sub> = *c*<sub>*i*</sub>·*x* + *d*<sub>*i*</sub>**, con *x* ∈ {ΔPTT<sub>dual</sub>, ln(ΔPTT<sub>dual</sub>), PAT<sub>dedo</sub>, ln(PAT<sub>dedo</sub>)}.

| Modelo | Símbolos | Individual (*M* = 3) *R*<sup>2</sup> | Individual RMSE (mmHg) | Grupal (*M* = 18) Pendiente | Grupal Intercepto | Grupal *R*<sup>2</sup> | Grupal RMSE (mmHg) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M1` SBP Lineal (ΔPTT) | *a*<sub>1</sub>, *b*<sub>1</sub> | 0.546 ± 0.374 | 1.29 ± 1.35 | +0.1500 | +102.31 | 0.129 | 8.26 |
| `M2` SBP Log (ΔPTT) | *a*<sub>2</sub>, *b*<sub>2</sub> | 0.544 ± 0.375 | 1.31 ± 1.35 | +7.8828 | +79.76 | 0.077 | 8.50 |
| `M3` SBP Lineal (PAT) | *a*<sub>3</sub>, *b*<sub>3</sub> | 0.604 ± 0.391 | 1.26 ± 1.24 | +0.1727 | +68.33 | 0.208 | 7.88 |
| `M4` SBP Log (PAT) | *a*<sub>4</sub>, *b*<sub>4</sub> | 0.603 ± 0.396 | 1.26 ± 1.25 | +42.8112 | −124.66 | 0.185 | 7.99 |
| `M5` DBP Lineal (ΔPTT) | *c*<sub>1</sub>, *d*<sub>1</sub> | 0.425 ± 0.414 | 3.18 ± 2.75 | −0.0596 | +79.10 | 0.027 | 7.59 |
| `M6` DBP Log (ΔPTT) | *c*<sub>2</sub>, *d*<sub>2</sub> | 0.429 ± 0.417 | 3.17 ± 2.76 | −3.4319 | +89.33 | 0.019 | 7.62 |
| `M7` DBP Lineal (PAT) | *c*<sub>3</sub>, *d*<sub>3</sub> | 0.505 ± 0.389 | 2.38 ± 2.30 | −0.0593 | +90.19 | 0.032 | 7.56 |
| `M8` DBP Log (PAT) | *c*<sub>4</sub>, *d*<sub>4</sub> | 0.503 ± 0.391 | 2.39 ± 2.32 | −13.8966 | +152.00 | 0.026 | 7.59 |
