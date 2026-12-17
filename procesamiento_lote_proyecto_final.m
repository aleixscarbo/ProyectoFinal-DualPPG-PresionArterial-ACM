%% ========================================================================
%  PROYECTO FINAL — MEDICIÓN DIFERENCIAL DE FOTOPLETISMOGRAFÍA (DUAL-PPG)
%  Script Maestro de Procesamiento en Lote (N = 6, Etapas E1, E2 y E3)
%  ------------------------------------------------------------------------
%  Autor:      Aleixs Carbonell Montaño (ACM) — zs23013971@estudiantes.uv.mx
%  Institución: Facultad de Instrumentación Electrónica, Universidad Veracruzana
%  EE / NRC:   Tópicos Avanzados de IIE II: Instrumentación Biomédica (16527)
%  Docente:    Dr. Pablo Samuel Luna Lozano
%  Entorno:    MATLAB R2024a (requiere únicamente Signal Processing Toolbox)
%  ------------------------------------------------------------------------
%  Cumplimiento estricto de la Sección 5 (incisos 1 a 4):
%    1. Reconstrucción ZOH (spline a 1000 Hz en PPG; pchip en ECG; nearest
%       en Etapa) y control de calidad espectral Welch (SNR >= 12 dB) + R_ac
%       descartando los primeros 20 s de estabilización postural en Etapa 2.
%    2. Inversión óptica reflectiva (-PPG), filtrado Butterworth 4.º orden
%       en SOS fase cero (0.5-15 Hz PPG; 0.5-35 Hz ECG), detección estricta
%       de pico R positivo y pie de onda por argmax(dPPG/dt), con exclusión
%       trazable de micro-artefactos (saturación ECG, límites fisiológicos
%       y criterio robusto MAD).
%    3. Métricas hemodinámicas en los últimos 40 s de E1, E2 y E3:
%       PAT_oreja, PAT_dedo, Delta_PTT_dual (ms) y PWV_dual (m/s), más
%       análisis del desacoplo de PEP en Etapa 2 (t pareada y p-valor).
%    4. Ajuste OLS de los 8 modelos (lineal y logarítmico para SBP y DBP
%       usando Delta_PTT_dual vs. PAT_dedo en ms) a nivel individual (M = 3)
%       y grupal (N = 6, M = 18), reportando a_i/c_i, b_i/d_i, R^2 y RMSE (mmHg),
%       exportación a Excel/CSV/.mat y figuras a 300 dpi (dispersión y
%       residuales).
% =========================================================================

clear; clc; close all;

%% 0. CONFIGURACIÓN GENERAL Y DIRECTORIOS DE SALIDA
fs              = 1000;          % Frecuencia de rejilla uniforme (Hz)
orden_bp        = 4;             % Orden Butterworth pasa-banda (en SOS)
banda_ppg       = [0.5 15.0];    % Banda PPG (Hz)
banda_ecg       = [0.5 35.0];    % Banda ECG (Hz) — suprime 60 Hz (-38.8 dB)
umbral_snr_dB   = 12.0;          % Criterio mínimo obligatorio de aceptación
descarte_e2_s   = 20.0;          % Estabilización postural inicial en Etapa 2 (s)
ventana_hemo_s  = 40.0;          % Ventana final para métricas latido a latido (s)
max_adc_18bit   = 262143;        % Fondo de escala MAX30102 (18 bits)
sat_ecg_hi      = 4090;          % Umbral superior saturación ADC 12 bits
sat_ecg_lo      = 5;             % Umbral inferior saturación ADC 12 bits
k_mad           = 3.5;           % Umbral robusto MAD para atípicos severos

archivo_bitacora = 'Bitacora_P2_Sujetos.csv';
dir_salida       = 'Resultados_ProyectoFinal';
dir_figuras      = fullfile(dir_salida, 'Figuras_300dpi');
dir_csv          = fullfile(dir_salida, 'Tablas_CSV');

if ~isfolder(dir_salida),  mkdir(dir_salida);  end
if ~isfolder(dir_figuras), mkdir(dir_figuras); end
if ~isfolder(dir_csv),     mkdir(dir_csv);     end

assert(isfile(archivo_bitacora), ...
    'No se encontró "%s" en la carpeta actual (%s).', archivo_bitacora, pwd);

% Diseño de filtros Butterworth de 4.º orden en secciones de segundo orden (SOS)
[z_ppg, p_ppg, k_ppg] = butter(orden_bp, banda_ppg / (fs/2), 'bandpass');
[sos_ppg, g_ppg]      = zp2sos(z_ppg, p_ppg, k_ppg);

[z_ecg, p_ecg, k_ecg] = butter(orden_bp, banda_ecg / (fs/2), 'bandpass');
[sos_ecg, g_ecg]      = zp2sos(z_ecg, p_ecg, k_ecg);

% Lectura de bitácora maestra
bitacora = readtable(archivo_bitacora, 'CommentStyle', '#', 'VariableNamingRule', 'preserve');
N_suj    = height(bitacora);

fprintf('=========================================================================\n');
fprintf('  PROCESAMIENTO EN LOTE — PROYECTO FINAL DUAL-PPG (N = %d sujetos)\n', N_suj);
fprintf('=========================================================================\n\n');

%% 1. PROCESAMIENTO POR SUJETO Y POR ETAPA (SECCIÓN 5.1, 5.2 y 5.3)
filas_calidad    = {};
filas_metricas   = {};
filas_integridad = {};
datos_suj        = struct([]);

for s = 1:N_suj
    id_suj    = string(bitacora.ID_Sujeto(s));
    sexo_suj  = string(bitacora.Sexo(s));
    L_brazo_m = bitacora.Long_Brazo_cm(s) / 100.0;
    L_oreja_m = bitacora.Long_Oreja_cm(s) / 100.0;
    dL_m      = L_brazo_m - L_oreja_m;

    archivo_csv = sprintf('%s.csv', id_suj);
    assert(isfile(archivo_csv), 'No se encontró el archivo crudo "%s".', archivo_csv);

    fprintf('[%d/%d] Procesando %s (dL = %.3f m) ... ', s, N_suj, id_suj, dL_m);

    % Lectura de datos crudos
    raw      = readtable(archivo_csv, 'CommentStyle', '#', 'VariableNamingRule', 'preserve');

    t_us     = double(raw.Tiempo_us);
    etapa_r  = double(raw.Etapa);
    ecg_r    = double(raw.ECG);
    oreja_r  = double(raw.PPG_OREJA_IR);
    dedo_r   = double(raw.PPG_DEDO_IR);

    % Monotonicidad temporal y vector en segundos
    t_raw = (t_us - t_us(1)) * 1e-6;
    [t_raw, idx_u] = unique(t_raw, 'stable');
    etapa_r = etapa_r(idx_u);
    ecg_r   = ecg_r(idx_u);
    oreja_r = oreja_r(idx_u);
    dedo_r  = dedo_r(idx_u);

    fs_real = (numel(t_raw) - 1) / t_raw(end);

    % --- 5.1 Reconstrucción ZOH obligatoria a rejilla uniforme 1000 Hz ---
    t_uni = (0 : 1/fs : t_raw(end))';

    idx_oreja = [true; diff(oreja_r) ~= 0];
    idx_dedo  = [true; diff(dedo_r)  ~= 0];

    fs_oreja_eff = sum(idx_oreja) / t_raw(end);
    fs_dedo_eff  = sum(idx_dedo)  / t_raw(end);

    ppg_oreja_uni = interp1(t_raw(idx_oreja), oreja_r(idx_oreja), t_uni, 'spline');
    ppg_dedo_uni  = interp1(t_raw(idx_dedo),  dedo_r(idx_dedo),   t_uni, 'spline');
    ecg_uni       = interp1(t_raw, ecg_r, t_uni, 'pchip');
    etapa_uni     = round(interp1(t_raw, etapa_r, t_uni, 'nearest'));

    dc_oreja_pct = 100 * median(oreja_r) / max_adc_18bit;
    dc_dedo_pct  = 100 * median(dedo_r)  / max_adc_18bit;

    filas_integridad(end+1, :) = { ...
        id_suj, sexo_suj, bitacora.Edad(s), bitacora.Estatura_cm(s), ...
        bitacora.Peso_kg(s), bitacora.Long_Brazo_cm(s), bitacora.Long_Oreja_cm(s), ...
        dL_m, numel(t_raw), t_raw(end), fs_real, fs_oreja_eff, fs_dedo_eff, ...
        dc_oreja_pct, dc_dedo_pct}; %#ok<SAGROW>

    % --- 5.2 Inversión óptica (-PPG) y filtrado fase cero SOS (señal continua) ---
    ppg_oreja_inv  = -(ppg_oreja_uni - median(ppg_oreja_uni));
    ppg_dedo_inv   = -(ppg_dedo_uni  - median(ppg_dedo_uni));
    ecg_cent       =  (ecg_uni       - median(ecg_uni));

    ppg_oreja_filt = filtfilt(sos_ppg, g_ppg, ppg_oreja_inv);
    ppg_dedo_filt  = filtfilt(sos_ppg, g_ppg, ppg_dedo_inv);
    ecg_filt       = filtfilt(sos_ecg, g_ecg, ecg_cent);

    % Primera derivada temporal (dPPG/dt) sobre la señal continua filtrada
    dppg_oreja = gradient(ppg_oreja_filt, 1/fs);
    dppg_dedo  = gradient(ppg_dedo_filt,  1/fs);

    % Almacenamiento de datos resumidos por sujeto
    datos_suj(s).ID    = id_suj;
    datos_suj(s).dL_m  = dL_m;
    datos_suj(s).etapa = struct([]);

    SBP_vec = [bitacora.SBP1(s), bitacora.SBP2(s), bitacora.SBP3(s)];
    DBP_vec = [bitacora.DBP1(s), bitacora.DBP2(s), bitacora.DBP3(s)];
    FC_vec  = [bitacora.FC1(s),  bitacora.FC2(s),  bitacora.FC3(s)];

    for e = 1:3
        idx_e_raw = find(etapa_uni == e);
        assert(~isempty(idx_e_raw), 'Etapa %d vacía en %s.', e, id_suj);
        idx_e = (idx_e_raw(1) : idx_e_raw(end))';

        % Segmento de calidad/SNR: en E2 descartar primeros 20 s posturales
        if e == 2
            offset_e2 = round(descarte_e2_s * fs);
            idx_cal   = idx_e(min(offset_e2 + 1, numel(idx_e)) : end);
        else
            idx_cal   = idx_e;
        end

        % Cálculo espectral Welch (Hanning 4 s, 50% traslape) sobre reconstrucción ZOH
        [snr_oreja, ~]          = calcular_snr_welch(ppg_oreja_uni(idx_cal), fs, [0.5 12], [15 35]);
        [snr_dedo, ~]           = calcular_snr_welch(ppg_dedo_uni(idx_cal),  fs, [0.5 12], [15 35]);
        [snr_ecg, pot_60hz_pct] = calcular_snr_welch(ecg_uni(idx_cal),       fs, [0.5 35], [40 100]);

        % Periodicidad cardíaca R_ac en señales PPG filtradas
        rac_oreja = calcular_rac(ppg_oreja_filt(idx_cal), fs);
        rac_dedo  = calcular_rac(ppg_dedo_filt(idx_cal),  fs);

        % --- 5.3 Ventana hemodinámica: estrictamente últimos 40 s de la etapa ---
        n40     = min(round(ventana_hemo_s * fs), numel(idx_e));
        idx_w40 = idx_e(end - n40 + 1 : end);

        ecg_raw_w = ecg_uni(idx_w40);
        ecg_f_w   = ecg_filt(idx_w40);
        ppg_o_w   = ppg_oreja_filt(idx_w40);
        ppg_d_w   = ppg_dedo_filt(idx_w40);
        dppg_o_w  = dppg_oreja(idx_w40);
        dppg_d_w  = dppg_dedo(idx_w40);

        % Detección estricta de picos R POSITIVOS (resguarda SUJ03 ante ondas S profundas)
        sat_mask = (ecg_raw_w >= sat_ecg_hi) | (ecg_raw_w <= sat_ecg_lo);
        locs_R   = detectar_picos_R_positivos(ecg_f_w, sat_mask, fs);

        % Correlación cruzada dPPG_dedo vs dPPG_oreja en los 40 s (verificación auxiliar)
        [r_xc, lag_xc_ms] = calcular_xcorr_dppg(dppg_o_w, dppg_d_w, fs);

        % Extracción latido a latido de fiduciales y rechazo trazable de artefactos
        res_lat = extraer_metricas_latidos(locs_R, dppg_o_w, dppg_d_w, ...
            sat_mask, fs, dL_m, k_mad);

        % Frecuencia cardíaca ECG en últimos 40 s (usando RR válidos sin artefactos)
        fc_ecg_lpm = res_lat.fc_ecg_lpm;
        delta_fc   = fc_ecg_lpm - FC_vec(e);

        % Dictamen de calidad SNR (>= 12 dB en ambos canales PPG)
        if snr_oreja >= umbral_snr_dB && snr_dedo >= umbral_snr_dB
            dictamen = "ACEPTADO";
        else
            dictamen = "RECHAZADO";
        end

        et_str = string(sprintf('E%d', e));

        filas_calidad(end+1, :) = { ...
            id_suj, et_str, numel(idx_cal)/fs, ...
            snr_ecg, pot_60hz_pct, snr_oreja, snr_dedo, ...
            rac_oreja, rac_dedo, r_xc, lag_xc_ms, ...
            res_lat.n_brutos, res_lat.n_rech_sat, res_lat.n_rech_fisio, ...
            res_lat.n_rech_mad, res_lat.n_validos, res_lat.pct_retenidos, ...
            dictamen}; %#ok<SAGROW>

        filas_metricas(end+1, :) = { ...
            id_suj, e, et_str, dL_m, ...
            res_lat.n_validos, res_lat.pct_retenidos, ...
            res_lat.pat_oreja_med,  res_lat.pat_oreja_de, ...
            res_lat.pat_dedo_med,   res_lat.pat_dedo_de, ...
            res_lat.dptt_med,       res_lat.dptt_de, ...
            res_lat.pwv_med,        res_lat.pwv_de, ...
            SBP_vec(e), DBP_vec(e), FC_vec(e), fc_ecg_lpm, delta_fc}; %#ok<SAGROW>

        % Guardar resumen de etapa
        datos_suj(s).etapa(e).snr_oreja = snr_oreja;
        datos_suj(s).etapa(e).snr_dedo  = snr_dedo;
        datos_suj(s).etapa(e).snr_ecg   = snr_ecg;
        datos_suj(s).etapa(e).rac_oreja = rac_oreja;
        datos_suj(s).etapa(e).rac_dedo  = rac_dedo;
        datos_suj(s).etapa(e).res_lat   = res_lat;
        datos_suj(s).etapa(e).SBP       = SBP_vec(e);
        datos_suj(s).etapa(e).DBP       = DBP_vec(e);
        datos_suj(s).etapa(e).FC_OMRON  = FC_vec(e);
        datos_suj(s).etapa(e).FC_ECG    = fc_ecg_lpm;

        % Guardar señales de E1 para eventual gráfica representativa (solo últimos 40 s)
        if e == 1
            datos_suj(s).e1_t_w      = t_uni(idx_w40) - t_uni(idx_w40(1));
            datos_suj(s).e1_ecg_w    = ecg_f_w;
            datos_suj(s).e1_ppg_o_w  = ppg_o_w;
            datos_suj(s).e1_ppg_d_w  = ppg_d_w;
            datos_suj(s).e1_dppg_o_w = dppg_o_w;
            datos_suj(s).e1_dppg_d_w = dppg_d_w;
            datos_suj(s).e1_res_lat  = res_lat;
        end
    end

    % Puntaje compuesto de limpieza para selección automática del sujeto representativo
    snrs_min = min([[datos_suj(s).etapa.snr_oreja], [datos_suj(s).etapa.snr_dedo]]);
    racs_min = min([[datos_suj(s).etapa.rac_oreja], [datos_suj(s).etapa.rac_dedo]]);
    rets_min = min(arrayfun(@(x) x.res_lat.pct_retenidos, datos_suj(s).etapa));
    sats_tot = sum(arrayfun(@(x) x.res_lat.n_rech_sat,    datos_suj(s).etapa));
    datos_suj(s).score_limpieza = snrs_min + 25*racs_min + 0.5*rets_min - 5*sats_tot;

    fprintf('OK (SNR min = %.1f dB, retención E1-E3 = %.1f%% / %.1f%% / %.1f%%)\n', ...
        snrs_min, datos_suj(s).etapa(1).res_lat.pct_retenidos, ...
        datos_suj(s).etapa(2).res_lat.pct_retenidos, ...
        datos_suj(s).etapa(3).res_lat.pct_retenidos);
end

% Conversión a tablas estructuradas
T_Integridad = cell2table(filas_integridad, 'VariableNames', { ...
    'ID_Sujeto','Sexo','Edad','Estatura_cm','Peso_kg','Long_Brazo_cm', ...
    'Long_Oreja_cm','Delta_L_m','N_Muestras','Duracion_s','fs_ECG_Hz', ...
    'fs_Oreja_Eff_Hz','fs_Dedo_Eff_Hz','DC_Oreja_pct','DC_Dedo_pct'});

T_Calidad = cell2table(filas_calidad, 'VariableNames', { ...
    'ID_Sujeto','Etapa','Duracion_Calidad_s','SNR_ECG_dB','Pot_60Hz_ECG_pct', ...
    'SNR_PPG_Oreja_dB','SNR_PPG_Dedo_dB','Rac_Oreja','Rac_Dedo', ...
    'R_xcorr_dPPG','Lag_xcorr_ms','Latidos_Brutos','Rech_Saturacion', ...
    'Rech_Fisiologico','Rech_MAD','Latidos_Validos','Pct_Retenidos','Dictamen'});

T_Metricas = cell2table(filas_metricas, 'VariableNames', { ...
    'ID_Sujeto','Etapa_Num','Etapa','Delta_L_m','N_Latidos','Pct_Retenidos', ...
    'PAT_Oreja_Med_ms','PAT_Oreja_DE_ms','PAT_Dedo_Med_ms','PAT_Dedo_DE_ms', ...
    'dPTT_Dual_Med_ms','dPTT_Dual_DE_ms','PWV_Dual_Med_ms','PWV_Dual_DE_ms', ...
    'SBP_mmHg','DBP_mmHg','FC_OMRON_lpm','FC_ECG_lpm','Delta_FC_lpm'});

%% 2. ANÁLISIS DE DESACOPLO DE PEP (ETAPA 2 vs. ETAPA 1) Y RESPUESTA EN ETAPA 3
M_PAT_oreja = zeros(N_suj, 3);
M_PAT_dedo  = zeros(N_suj, 3);
M_dPTT      = zeros(N_suj, 3);
M_PWV       = zeros(N_suj, 3);
M_SBP       = zeros(N_suj, 3);
M_DBP       = zeros(N_suj, 3);

for s = 1:N_suj
    for e = 1:3
        M_PAT_oreja(s, e) = datos_suj(s).etapa(e).res_lat.pat_oreja_med;
        M_PAT_dedo(s, e)  = datos_suj(s).etapa(e).res_lat.pat_dedo_med;
        M_dPTT(s, e)      = datos_suj(s).etapa(e).res_lat.dptt_med;
        M_PWV(s, e)       = datos_suj(s).etapa(e).res_lat.pwv_med;
        M_SBP(s, e)       = datos_suj(s).etapa(e).SBP;
        M_DBP(s, e)       = datos_suj(s).etapa(e).DBP;
    end
end

filas_pep = {};
for s = 1:N_suj
    dPAT_o_E21   = M_PAT_oreja(s,2) - M_PAT_oreja(s,1);
    dPAT_d_E21   = M_PAT_dedo(s,2)  - M_PAT_dedo(s,1);
    ddPTT_E21    = M_dPTT(s,2)      - M_dPTT(s,1);
    dPWV_E21     = M_PWV(s,2)       - M_PWV(s,1);
    dSBP_E21     = M_SBP(s,2)       - M_SBP(s,1);
    dDBP_E21     = M_DBP(s,2)       - M_DBP(s,1);

    pct_PAT_E21  = 100 * dPAT_d_E21 / M_PAT_dedo(s,1);
    pct_dPTT_E21 = 100 * ddPTT_E21  / M_dPTT(s,1);

    dPAT_d_E31   = M_PAT_dedo(s,3) - M_PAT_dedo(s,1);
    ddPTT_E31    = M_dPTT(s,3)     - M_dPTT(s,1);
    dPWV_E31     = M_PWV(s,3)      - M_PWV(s,1);
    dSBP_E31     = M_SBP(s,3)      - M_SBP(s,1);
    dDBP_E31     = M_DBP(s,3)      - M_DBP(s,1);

    filas_pep(end+1, :) = { ...
        datos_suj(s).ID, dPAT_o_E21, dPAT_d_E21, pct_PAT_E21, ...
        ddPTT_E21, pct_dPTT_E21, dPWV_E21, dSBP_E21, dDBP_E21, ...
        dPAT_d_E31, ddPTT_E31, dPWV_E31, dSBP_E31, dDBP_E31}; %#ok<SAGROW>
end

T_Desacoplo_PEP = cell2table(filas_pep, 'VariableNames', { ...
    'ID_Sujeto','dPAT_Oreja_E21_ms','dPAT_Dedo_E21_ms','Pct_PAT_Dedo_E21', ...
    'ddPTT_Dual_E21_ms','Pct_dPTT_Dual_E21','dPWV_E21_ms','dSBP_E21_mmHg', ...
    'dDBP_E21_mmHg','dPAT_Dedo_E31_ms','ddPTT_Dual_E31_ms','dPWV_E31_ms', ...
    'dSBP_E31_mmHg','dDBP_E31_mmHg'});

% Resumen grupal (N = 6) y pruebas t pareadas (E2 vs E1 y E3 vs E1)
vars_grupo   = {'PAT_Oreja_ms','PAT_Dedo_ms','dPTT_Dual_ms','PWV_Dual_ms','SBP_mmHg','DBP_mmHg'};
mats_grupo   = {M_PAT_oreja, M_PAT_dedo, M_dPTT, M_PWV, M_SBP, M_DBP};
filas_grp_et = {};

for v = 1:numel(vars_grupo)
    X = mats_grupo{v};
    [t21, p21] = prueba_t_pareada(X(:,2), X(:,1));
    [t31, p31] = prueba_t_pareada(X(:,3), X(:,1));
    d21 = X(:,2) - X(:,1);
    d31 = X(:,3) - X(:,1);
    filas_grp_et(end+1, :) = { ...
        string(vars_grupo{v}), ...
        mean(X(:,1)), std(X(:,1)), ...
        mean(X(:,2)), std(X(:,2)), ...
        mean(X(:,3)), std(X(:,3)), ...
        mean(d21), std(d21), t21, p21, ...
        mean(d31), std(d31), t31, p31}; %#ok<SAGROW>
end

T_Resumen_Etapas_Grupo = cell2table(filas_grp_et, 'VariableNames', { ...
    'Variable','E1_Med','E1_DE','E2_Med','E2_DE','E3_Med','E3_DE', ...
    'Delta_E21_Med','Delta_E21_DE','t_E21','p_E21', ...
    'Delta_E31_Med','Delta_E31_DE','t_E31','p_E31'});

%% 3. MODELADO DE REGRESIÓN OLS — 8 MODELOS (SECCIÓN 5.4, PREDICTORES EN ms)
% Notación literal del instructivo (Sección 5.4):
%   SBP = a_i * x + b_i   (lineal)  |  SBP_log = a_i * ln(x) + b_i
%   DBP = c_i * x + d_i   (lineal)  |  DBP_log = c_i * ln(x) + d_i
% Donde a_i, c_i son las pendientes y b_i, d_i los interceptos.
espec_modelos = { ...
    'M1_SBP_Lin_dPTT', 'SBP', 'dPTT_Dual_ms', 'lin', 'a1', 'b1'; ...
    'M2_SBP_Log_dPTT', 'SBP', 'dPTT_Dual_ms', 'log', 'a2', 'b2'; ...
    'M3_SBP_Lin_PAT',  'SBP', 'PAT_Dedo_ms',  'lin', 'a3', 'b3'; ...
    'M4_SBP_Log_PAT',  'SBP', 'PAT_Dedo_ms',  'log', 'a4', 'b4'; ...
    'M5_DBP_Lin_dPTT', 'DBP', 'dPTT_Dual_ms', 'lin', 'c1', 'd1'; ...
    'M6_DBP_Log_dPTT', 'DBP', 'dPTT_Dual_ms', 'log', 'c2', 'd2'; ...
    'M7_DBP_Lin_PAT',  'DBP', 'PAT_Dedo_ms',  'lin', 'c3', 'd3'; ...
    'M8_DBP_Log_PAT',  'DBP', 'PAT_Dedo_ms',  'log', 'c4', 'd4'};
n_mod = size(espec_modelos, 1);

% --- 3A. Regresión Individual (M = 3 puntos por sujeto -> 6 x 8 = 48 ajustes) ---
filas_reg_ind = {};
for s = 1:N_suj
    for m = 1:n_mod
        cod_m = string(espec_modelos{m,1});
        obj_m = string(espec_modelos{m,2});
        prd_m = string(espec_modelos{m,3});
        tip_m = espec_modelos{m,4};
        sp_m  = string(espec_modelos{m,5});
        si_m  = string(espec_modelos{m,6});

        if obj_m == "SBP", y_v = M_SBP(s,:)'; else, y_v = M_DBP(s,:)'; end
        if prd_m == "dPTT_Dual_ms", x_v = M_dPTT(s,:)'; else, x_v = M_PAT_dedo(s,:)'; end

        fit_i = ajustar_ols(x_v, y_v, tip_m);
        filas_reg_ind(end+1, :) = { ...
            datos_suj(s).ID, cod_m, obj_m, prd_m, string(tip_m), sp_m, si_m, 3, ...
            fit_i.pendiente, fit_i.intercepto, fit_i.R2, fit_i.RMSE, fit_i.MAE, fit_i.r}; %#ok<SAGROW>
    end
end

T_Reg_Individual = cell2table(filas_reg_ind, 'VariableNames', { ...
    'ID_Sujeto','Modelo','Objetivo','Predictor','Forma','Simb_Pend','Simb_Inter','M', ...
    'Pendiente_a_c','Intercepto_b_d','R2','RMSE_mmHg','MAE_mmHg','r_Pearson'});

% Resumen inter-sujeto (N = 6) de los 8 modelos individuales
filas_ind_res = {};
for m = 1:n_mod
    cod_m = string(espec_modelos{m,1});
    sub   = T_Reg_Individual(T_Reg_Individual.Modelo == cod_m, :);
    filas_ind_res(end+1, :) = { ...
        cod_m, string(espec_modelos{m,2}), string(espec_modelos{m,3}), ...
        string(espec_modelos{m,4}), string(espec_modelos{m,5}), string(espec_modelos{m,6}), ...
        mean(sub.R2,'omitnan'), std(sub.R2,'omitnan'), median(sub.R2,'omitnan'), ...
        mean(sub.RMSE_mmHg,'omitnan'), std(sub.RMSE_mmHg,'omitnan'), ...
        median(sub.RMSE_mmHg,'omitnan'), ...
        mean(sub.Pendiente_a_c,'omitnan'), std(sub.Pendiente_a_c,'omitnan'), ...
        mean(sub.Intercepto_b_d,'omitnan'), std(sub.Intercepto_b_d,'omitnan')}; %#ok<SAGROW>
end

T_Reg_Ind_Resumen = cell2table(filas_ind_res, 'VariableNames', { ...
    'Modelo','Objetivo','Predictor','Forma','Simb_Pend','Simb_Inter', ...
    'R2_Med','R2_DE','R2_Mediana', ...
    'RMSE_Med_mmHg','RMSE_DE_mmHg','RMSE_Mediana_mmHg', ...
    'Pendiente_a_c_Med','Pendiente_a_c_DE','Intercepto_b_d_Med','Intercepto_b_d_DE'});

% --- 3B. Regresión Grupal (N = 6, M = 18 pares de puntos totales) ---
x_dPTT_all = T_Metricas.dPTT_Dual_Med_ms;
x_PAT_all  = T_Metricas.PAT_Dedo_Med_ms;
y_SBP_all  = T_Metricas.SBP_mmHg;
y_DBP_all  = T_Metricas.DBP_mmHg;

filas_reg_grp = {};
fits_grupales = struct([]);
T_Residuales  = T_Metricas(:, {'ID_Sujeto','Etapa','PAT_Dedo_Med_ms', ...
    'dPTT_Dual_Med_ms','PWV_Dual_Med_ms','SBP_mmHg','DBP_mmHg'});

for m = 1:n_mod
    cod_m = espec_modelos{m,1};
    obj_m = espec_modelos{m,2};
    prd_m = espec_modelos{m,3};
    tip_m = espec_modelos{m,4};
    sp_m  = string(espec_modelos{m,5});
    si_m  = string(espec_modelos{m,6});

    if strcmp(obj_m, 'SBP'), y_v = y_SBP_all; else, y_v = y_DBP_all; end
    if strcmp(prd_m, 'dPTT_Dual_ms'), x_v = x_dPTT_all; else, x_v = x_PAT_all; end

    fit_g = ajustar_ols(x_v, y_v, tip_m);
    fits_grupales(m).codigo = cod_m;
    fits_grupales(m).fit    = fit_g;

    filas_reg_grp(end+1, :) = { ...
        string(cod_m), string(obj_m), string(prd_m), string(tip_m), sp_m, si_m, numel(y_v), ...
        fit_g.pendiente, fit_g.SE_pend, fit_g.intercepto, fit_g.R2, fit_g.R2_adj, ...
        fit_g.RMSE, fit_g.MAE, fit_g.r, fit_g.p_val}; %#ok<SAGROW>

    T_Residuales.(sprintf('Pred_%s', cod_m)) = fit_g.y_hat;
    T_Residuales.(sprintf('Res_%s',  cod_m)) = fit_g.res;
end

T_Reg_Grupal = cell2table(filas_reg_grp, 'VariableNames', { ...
    'Modelo','Objetivo','Predictor','Forma','Simb_Pend','Simb_Inter','M', ...
    'Pendiente_a_c','SE_Pendiente','Intercepto_b_d','R2','R2_adj', ...
    'RMSE_mmHg','MAE_mmHg','r_Pearson','p_valor'});

%% 4. EXPORTACIÓN A EXCEL, CSV Y .MAT
archivo_xlsx = fullfile(dir_salida, 'Resultados_Lote_ProyectoFinal.xlsx');
if isfile(archivo_xlsx), delete(archivo_xlsx); end

writetable(T_Calidad,              archivo_xlsx, 'Sheet', '01_Calidad_SNR');
writetable(T_Metricas,             archivo_xlsx, 'Sheet', '02_Metricas_Etapas');
writetable(T_Resumen_Etapas_Grupo, archivo_xlsx, 'Sheet', '03_Resumen_Etapas_N6');
writetable(T_Desacoplo_PEP,        archivo_xlsx, 'Sheet', '04_Desacoplo_PEP');
writetable(T_Reg_Individual,       archivo_xlsx, 'Sheet', '05_Regresion_Ind_M3');
writetable(T_Reg_Ind_Resumen,      archivo_xlsx, 'Sheet', '06_Regresion_Ind_Resumen');
writetable(T_Reg_Grupal,           archivo_xlsx, 'Sheet', '07_Regresion_Grupal_M18');
writetable(T_Residuales,           archivo_xlsx, 'Sheet', '08_Residuales_M18');
writetable(T_Integridad,           archivo_xlsx, 'Sheet', '09_Integridad_Digital');

writetable(T_Calidad,              fullfile(dir_csv, '01_Calidad_SNR.csv'));
writetable(T_Metricas,             fullfile(dir_csv, '02_Metricas_Etapas.csv'));
writetable(T_Resumen_Etapas_Grupo, fullfile(dir_csv, '03_Resumen_Etapas_N6.csv'));
writetable(T_Desacoplo_PEP,        fullfile(dir_csv, '04_Desacoplo_PEP.csv'));
writetable(T_Reg_Individual,       fullfile(dir_csv, '05_Regresion_Ind_M3.csv'));
writetable(T_Reg_Ind_Resumen,      fullfile(dir_csv, '06_Regresion_Ind_Resumen.csv'));
writetable(T_Reg_Grupal,           fullfile(dir_csv, '07_Regresion_Grupal_M18.csv'));
writetable(T_Residuales,           fullfile(dir_csv, '08_Residuales_M18.csv'));
writetable(T_Integridad,           fullfile(dir_csv, '09_Integridad_Digital.csv'));

save(fullfile(dir_salida, 'Resultados_Lote_ProyectoFinal.mat'), ...
    'T_Calidad','T_Metricas','T_Resumen_Etapas_Grupo','T_Desacoplo_PEP', ...
    'T_Reg_Individual','T_Reg_Ind_Resumen','T_Reg_Grupal','T_Residuales', ...
    'T_Integridad','fits_grupales','fs');

%% 5. GENERACIÓN DE FIGURAS DE CALIDAD DE PUBLICACIÓN (300 DPI, FORMATO IEEE)
fprintf('\nGenerando figuras a 300 dpi en "%s" ...\n', dir_figuras);

col_azul   = [0.00 0.35 0.65];
col_rojo   = [0.80 0.18 0.18];
col_verde  = [0.12 0.56 0.32];
col_naran  = [0.85 0.45 0.05];
col_gris   = [0.40 0.40 0.40];
etiq_suj   = arrayfun(@(k) sprintf('SUJ%02d', k), 1:N_suj, 'UniformOutput', false);

% --- FIGURA 1: Calidad espectral SNR (dB) por sujeto y etapa ---
fig1 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 4.2]);
tiledlayout(1, 3, 'TileSpacing','compact', 'Padding','compact');
nombres_et = {'Etapa 1 (Reposo)','Etapa 2 (Elevación piernas)','Etapa 3 (Prensión manual)'};

for e = 1:3
    nexttile;
    sub_e = T_Calidad(strcmp(string(T_Calidad.Etapa), sprintf('E%d', e)), :);
    Y_snr = [sub_e.SNR_ECG_dB, sub_e.SNR_PPG_Oreja_dB, sub_e.SNR_PPG_Dedo_dB];
    b_h   = bar(Y_snr, 'grouped');
    b_h(1).FaceColor = col_gris;
    b_h(2).FaceColor = col_azul;
    b_h(3).FaceColor = col_rojo;
    hold on;
    yline(0, '-k', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    h_umb = yline(umbral_snr_dB, '--k', 'LineWidth', 1.3);
    ylim([-8 58]);
    set(gca, 'XTick', 1:N_suj, 'XTickLabel', etiq_suj, 'XTickLabelRotation', 35, 'FontSize', 8.5);
    if e == 1, ylabel('SNR (dB)', 'FontWeight','bold'); end
    title(nombres_et{e}, 'FontSize', 9.5, 'FontWeight','bold');
    grid on; box on;
end
lg1 = legend([b_h(1) b_h(2) b_h(3) h_umb], ...
    {'ECG crudo (AD8232)','PPG Oreja (Prox.)','PPG Dedo (Dist.)','Umbral 12 dB'}, ...
    'Orientation','horizontal','FontSize',8.5);
lg1.Layout.Tile = 'south';
exportgraphics(fig1, fullfile(dir_figuras, 'Fig1_Calidad_SNR_N6.png'), 'Resolution', 300);
close(fig1);

% --- FIGURA 2: Señales en el tiempo y puntos fiduciales (sujeto más limpio) ---
[~, idx_rep] = max([datos_suj.score_limpieza]);
rep          = datos_suj(idx_rep);
rl           = rep.e1_res_lat;
fprintf('  -> Sujeto representativo seleccionado automáticamente: %s\n', rep.ID);

% Elegir ventana limpia de 4.0 s centrada alrededor del latido válido más cercano a la mediana
[~, idx_med_lat] = min(abs(rl.dptt_valid - median(rl.dptt_valid)));
t_centro = rl.idx_R_valid(idx_med_lat) / fs;
t_ini    = max(0, min(t_centro - 1.5, rep.e1_t_w(end) - 4.0));
t_fin    = t_ini + 4.0;
m_win    = (rep.e1_t_w >= t_ini) & (rep.e1_t_w <= t_fin);

t_seg    = rep.e1_t_w(m_win) - t_ini;
ecg_seg  = rep.e1_ecg_w(m_win);
po_seg   = normalizar_z(rep.e1_ppg_o_w(m_win));
pd_seg   = normalizar_z(rep.e1_ppg_d_w(m_win));
dpo_seg  = normalizar_z(rep.e1_dppg_o_w(m_win));
dpd_seg  = normalizar_z(rep.e1_dppg_d_w(m_win));

% Fiduciales dentro de [t_ini, t_fin]
tR_v  = rl.idx_R_valid / fs;
tPo_v = rl.idx_prox_valid / fs;
tPd_v = rl.idx_dist_valid / fs;
en_v  = (tR_v >= t_ini) & (tPd_v <= t_fin);

fig2 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 5.4]);
tiledlayout(3, 1, 'TileSpacing','compact', 'Padding','compact');

% Panel (a): ECG filtrado y picos R positivos
nexttile;
h_ecg = plot(t_seg, ecg_seg, 'Color', [0.15 0.15 0.15], 'LineWidth', 1.1); hold on;
idx_R_loc = round((tR_v(en_v) - t_ini)*fs) + 1;
idx_R_loc = max(1, min(numel(t_seg), idx_R_loc));
h_r = plot(t_seg(idx_R_loc), ecg_seg(idx_R_loc), 'ro', 'MarkerFaceColor','r', 'MarkerSize', 5);
for k = 1:numel(idx_R_loc)
    xline(t_seg(idx_R_loc(k)), ':r', 'Alpha', 0.45, 'HandleVisibility', 'off');
end
xlim([0 4]);
ylim([min(ecg_seg)*1.15, max(ecg_seg)*1.75]);
grid on; box on;
ylabel('ECG (cuentas)', 'FontWeight','bold', 'FontSize', 8.5);
title(sprintf('(a) ECG Derivación I filtrado (0.5-35 Hz) y picos R — %s (Etapa 1)', ...
    strrep(char(rep.ID),'_','\_')), 'FontSize', 9.5, 'FontWeight','bold');
legend([h_ecg h_r], {'ECG filtrado','Pico R (t_R)'}, ...
    'Orientation','horizontal', 'Location','north', 'FontSize', 8);

% Panel (b): PPG invertidas y filtradas
nexttile;
h_po = plot(t_seg, po_seg, 'Color', col_azul, 'LineWidth', 1.25); hold on;
h_pd = plot(t_seg, pd_seg, 'Color', col_rojo, 'LineWidth', 1.25);
xlim([0 4]);
ylim([-2.6 2.85]);
grid on; box on;
ylabel('PPG norm. (u.a.)', 'FontWeight','bold', 'FontSize', 8.5);
title('(b) Fotopletismografía invertida (-IR) y filtrada (0.5-15 Hz): Oreja vs. Dedo', ...
    'FontSize', 9.5, 'FontWeight','bold');
legend([h_po h_pd], {'PPG_{oreja} (Proximal)','PPG_{dedo} (Distal)'}, ...
    'Orientation','horizontal', 'Location','north', 'FontSize', 8);

% Panel (c): Derivadas dPPG/dt y fiduciales
nexttile;
h_dpo = plot(t_seg, dpo_seg, 'Color', col_azul, 'LineWidth', 1.2); hold on;
h_dpd = plot(t_seg, dpd_seg, 'Color', col_rojo, 'LineWidth', 1.2);
idx_Po_loc = max(1, min(numel(t_seg), round((tPo_v(en_v) - t_ini)*fs) + 1));
idx_Pd_loc = max(1, min(numel(t_seg), round((tPd_v(en_v) - t_ini)*fs) + 1));
h_fo = plot(t_seg(idx_Po_loc), dpo_seg(idx_Po_loc), '^', 'Color', col_azul, 'MarkerFaceColor', col_azul, 'MarkerSize', 6);
h_fd = plot(t_seg(idx_Pd_loc), dpd_seg(idx_Pd_loc), 's', 'Color', col_rojo, 'MarkerFaceColor', col_rojo, 'MarkerSize', 6);

ylim([-2.1 6.6]);
if ~isempty(idx_R_loc)
    k0 = min(2, numel(idx_R_loc));
    yl = ylim;
    fill([t_seg(idx_Po_loc(k0)) t_seg(idx_Pd_loc(k0)) t_seg(idx_Pd_loc(k0)) t_seg(idx_Po_loc(k0))], ...
         [yl(1) yl(1) yl(2) yl(2)], col_verde, 'FaceAlpha', 0.14, 'EdgeColor', 'none', ...
         'HandleVisibility', 'off');
    text(mean([t_seg(idx_Po_loc(k0)) t_seg(idx_Pd_loc(k0))]), yl(1) + 0.10*(yl(2)-yl(1)), ...
        sprintf('\\DeltaPTT = %.0f ms', 1000*(t_seg(idx_Pd_loc(k0)) - t_seg(idx_Po_loc(k0)))), ...
        'HorizontalAlignment','center','FontSize',8,'FontWeight','bold','Color',col_verde, ...
        'BackgroundColor',[1 1 1]);
end
xlim([0 4]); grid on; box on;
xlabel('Tiempo relativo en ventana (s)', 'FontWeight','bold', 'FontSize', 9);
ylabel('dPPG/dt norm.', 'FontWeight','bold', 'FontSize', 8.5);
title('(c) Primera derivada temporal y detección de pie de onda (argmax dPPG/dt)', ...
    'FontSize', 9.5, 'FontWeight','bold');
legend([h_dpo h_dpd h_fo h_fd], {'dPPG_{oreja}/dt','dPPG_{dedo}/dt','t_{PPG,prox}','t_{PPG,dist}'}, ...
    'Orientation','horizontal', 'Location','north', 'FontSize', 7.8);

exportgraphics(fig2, fullfile(dir_figuras, 'Fig2_Senales_Fiduciales_Rep.png'), 'Resolution', 300);
close(fig2);

% --- FIGURA 3: Evolución hemodinámica por etapa y desacoplo de PEP ---
fig3 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 5.4]);
tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');
x_et  = 1:3;
m_sym = {'o','s','^','d','v','p'};
col_s = lines(N_suj);

% (a) PAT_dedo por etapa
nexttile; hold on;
for s = 1:N_suj
    plot(x_et, M_PAT_dedo(s,:), '-', 'Marker', m_sym{s}, 'Color', [col_s(s,:) 0.55], ...
        'LineWidth', 1.0, 'MarkerSize', 4.5);
end
errorbar(x_et, mean(M_PAT_dedo,1), std(M_PAT_dedo,0,1), '-k', 'LineWidth', 2.0, ...
    'Marker','o', 'MarkerFaceColor','k', 'MarkerSize', 5.5, 'CapSize', 8);
set(gca, 'XTick', 1:3, 'XTickLabel', {'E1 Reposo','E2 Piernas','E3 Handgrip'}, 'FontSize', 8.5);
ylabel('PAT_{dedo} (ms)', 'FontWeight','bold');
title('(a) Tiempo de llegada de pulso (PAT_{dedo})', 'FontSize', 9.5, 'FontWeight','bold');
xlim([0.7 3.3]); grid on; box on;

% (b) Delta_PTT_dual por etapa
nexttile; hold on;
for s = 1:N_suj
    plot(x_et, M_dPTT(s,:), '-', 'Marker', m_sym{s}, 'Color', [col_s(s,:) 0.55], ...
        'LineWidth', 1.0, 'MarkerSize', 4.5);
end
errorbar(x_et, mean(M_dPTT,1), std(M_dPTT,0,1), '-k', 'LineWidth', 2.0, ...
    'Marker','s', 'MarkerFaceColor','k', 'MarkerSize', 5.5, 'CapSize', 8);
set(gca, 'XTick', 1:3, 'XTickLabel', {'E1 Reposo','E2 Piernas','E3 Handgrip'}, 'FontSize', 8.5);
ylabel('\DeltaPTT_{dual} (ms)', 'FontWeight','bold');
title('(b) Tiempo de tránsito diferencial (\DeltaPTT_{dual})', 'FontSize', 9.5, 'FontWeight','bold');
xlim([0.7 3.3]); grid on; box on;

% (c) PWV_dual por etapa
nexttile; hold on;
for s = 1:N_suj
    plot(x_et, M_PWV(s,:), '-', 'Marker', m_sym{s}, 'Color', [col_s(s,:) 0.55], ...
        'LineWidth', 1.0, 'MarkerSize', 4.5);
end
errorbar(x_et, mean(M_PWV,1), std(M_PWV,0,1), '-k', 'LineWidth', 2.0, ...
    'Marker','d', 'MarkerFaceColor','k', 'MarkerSize', 5.5, 'CapSize', 8);
set(gca, 'XTick', 1:3, 'XTickLabel', {'E1 Reposo','E2 Piernas','E3 Handgrip'}, 'FontSize', 8.5);
ylabel('PWV_{dual} (m/s)', 'FontWeight','bold');
title('(c) Velocidad de onda de pulso (PWV_{dual})', 'FontSize', 9.5, 'FontWeight','bold');
xlim([0.7 3.3]); grid on; box on;

% (d) Desacoplo de PEP en Etapa 2: cambio E2 - E1 por sujeto
nexttile; hold on;
Y_e21 = [T_Desacoplo_PEP.dPAT_Dedo_E21_ms, T_Desacoplo_PEP.ddPTT_Dual_E21_ms];
b_pep = bar(Y_e21, 'grouped');
b_pep(1).FaceColor = col_rojo;
b_pep(2).FaceColor = col_azul;
yline(0, '-k', 'LineWidth', 1.0, 'HandleVisibility', 'off');
ylim([-32 42]);
set(gca, 'XTick', 1:N_suj, 'XTickLabel', etiq_suj, 'FontSize', 8.5);
ylabel('Cambio E2 - E1 (ms)', 'FontWeight','bold');
title('(d) Desacoplo de PEP (E2 - E1): PAT_{dedo} vs. \DeltaPTT_{dual}', ...
    'FontSize', 9.5, 'FontWeight','bold');
legend([b_pep(1) b_pep(2)], {'\DeltaPAT_{dedo} (incluye PEP)','\Delta(\DeltaPTT_{dual}) (sin PEP)'}, ...
    'Location','southwest', 'FontSize', 7.3);
grid on; box on;

exportgraphics(fig3, fullfile(dir_figuras, 'Fig3_Desacoplo_PEP_Etapas.png'), 'Resolution', 300);
close(fig3);

% --- FIGURA 4: Dispersión y curvas OLS grupales (N = 6, M = 18) ---
fig4 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 5.6]);
tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');

pares_fig4 = { ...
    1, 2, x_dPTT_all, y_SBP_all, '\DeltaPTT_{dual} (ms)', 'SBP (mmHg)', '(a) SBP vs. \DeltaPTT_{dual}'; ...
    3, 4, x_PAT_all,  y_SBP_all, 'PAT_{dedo} (ms)',       'SBP (mmHg)', '(b) SBP vs. PAT_{dedo}'; ...
    5, 6, x_dPTT_all, y_DBP_all, '\DeltaPTT_{dual} (ms)', 'DBP (mmHg)', '(c) DBP vs. \DeltaPTT_{dual}'; ...
    7, 8, x_PAT_all,  y_DBP_all, 'PAT_{dedo} (ms)',       'DBP (mmHg)', '(d) DBP vs. PAT_{dedo}'};

col_et = {col_azul, col_verde, col_rojo};
mk_et  = {'o', '^', 's'};

for p = 1:4
    nexttile; hold on;
    m_lin = pares_fig4{p,1};
    m_log = pares_fig4{p,2};
    xv    = pares_fig4{p,3};
    yv    = pares_fig4{p,4};

    h_sc = gobjects(3,1);
    for e = 1:3
        idx_pe = (T_Metricas.Etapa_Num == e);
        h_sc(e) = scatter(xv(idx_pe), yv(idx_pe), 38, col_et{e}, mk_et{e}, 'filled', ...
            'MarkerEdgeColor','k', 'LineWidth', 0.5);
    end

    xg   = linspace(min(xv)*0.95, max(xv)*1.05, 100)';
    flin = fits_grupales(m_lin).fit;
    flog = fits_grupales(m_log).fit;
    hl1  = plot(xg, flin.pendiente * xg      + flin.intercepto, '-k',  'LineWidth', 1.6);
    hl2  = plot(xg, flog.pendiente * log(xg) + flog.intercepto, '--', 'Color', col_naran, 'LineWidth', 1.6);

    xlabel(pares_fig4{p,5}, 'FontWeight','bold', 'FontSize', 8.5);
    ylabel(pares_fig4{p,6}, 'FontWeight','bold', 'FontSize', 8.5);
    title(pares_fig4{p,7},  'FontWeight','bold', 'FontSize', 9.5);
    grid on; box on;

    yl = ylim;
    ylim([yl(1) - 0.05*(yl(2)-yl(1)), yl(2) + 0.24*(yl(2)-yl(1))]);
    txt_box = sprintf('Lin: R^2=%.3f, RMSE=%.2f mmHg\nLog: R^2=%.3f, RMSE=%.2f mmHg', ...
        flin.R2, flin.RMSE, flog.R2, flog.RMSE);
    text(0.03, 0.96, txt_box, 'Units','normalized', 'VerticalAlignment','top', ...
        'FontSize', 7.5, 'BackgroundColor', [1 1 1], 'EdgeColor', [0.7 0.7 0.7]);

    if p == 4
        lg4 = legend([h_sc(1) h_sc(2) h_sc(3) hl1 hl2], ...
            {'E1 Reposo','E2 Piernas','E3 Handgrip','Ajuste Lineal','Ajuste Logarítmico'}, ...
            'Orientation','horizontal', 'FontSize', 8);
        lg4.Layout.Tile = 'south';
    end
end
exportgraphics(fig4, fullfile(dir_figuras, 'Fig4_Dispersion_OLS_Grupal.png'), 'Resolution', 300);
close(fig4);

% --- FIGURA 5: Gráficas de residuales OLS grupales (N = 6, M = 18) ---
fig5 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 5.6]);
tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');

tit_res = { ...
    '(a) Residuales SBP — \DeltaPTT_{dual}', ...
    '(b) Residuales SBP — PAT_{dedo}', ...
    '(c) Residuales DBP — \DeltaPTT_{dual}', ...
    '(d) Residuales DBP — PAT_{dedo}'};

for p = 1:4
    nexttile; hold on;
    flin = fits_grupales(pares_fig4{p,1}).fit;
    flog = fits_grupales(pares_fig4{p,2}).fit;

    h1 = scatter(flin.y_hat, flin.res, 38, col_azul, 'o', 'filled', 'MarkerEdgeColor','k', 'LineWidth',0.4);
    h2 = scatter(flog.y_hat, flog.res, 42, col_naran, 'd', 'LineWidth', 1.2);
    yline(0, '-k', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    sd_r = std(flin.res);
    yline( 1.96*sd_r, '--', 'Color', col_gris, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    yline(-1.96*sd_r, '--', 'Color', col_gris, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    xlabel('Presión predicha (mmHg)', 'FontWeight','bold', 'FontSize', 8.5);
    ylabel('Residual y - y_{est} (mmHg)', 'FontWeight','bold', 'FontSize', 8.5);
    title(tit_res{p}, 'FontWeight','bold', 'FontSize', 9.5);
    grid on; box on;

    yl = ylim;
    max_abs = max(abs(yl)) * 1.18;
    ylim([-max_abs max_abs]);
    text(0.97, 0.95, sprintf('\\pm1.96 DE = \\pm%.1f mmHg', 1.96*sd_r), ...
        'Units','normalized', 'HorizontalAlignment','right', 'VerticalAlignment','top', ...
        'FontSize', 7.5, 'BackgroundColor',[1 1 1], 'EdgeColor',[0.75 0.75 0.75]);

    if p == 4
        lg5 = legend([h1 h2], {'Modelo Lineal','Modelo Logarítmico'}, ...
            'Orientation','horizontal', 'FontSize', 8.5);
        lg5.Layout.Tile = 'south';
    end
end
exportgraphics(fig5, fullfile(dir_figuras, 'Fig5_Residuales_OLS_Grupal.png'), 'Resolution', 300);
close(fig5);

% --- FIGURA 6: Comparativa RMSE (mmHg) Individual (M=3) vs. Grupal (M=18) ---
fig6 = figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 3.8]);
Y_rmse = [T_Reg_Ind_Resumen.RMSE_Med_mmHg, T_Reg_Grupal.RMSE_mmHg];
b6 = bar(Y_rmse, 'grouped'); hold on;
b6(1).FaceColor = col_verde;
b6(2).FaceColor = col_azul;

x_ind = b6(1).XEndPoints;
errorbar(x_ind, T_Reg_Ind_Resumen.RMSE_Med_mmHg, T_Reg_Ind_Resumen.RMSE_DE_mmHg, ...
    'k', 'LineStyle','none', 'LineWidth', 1.1, 'CapSize', 5, 'HandleVisibility', 'off');

etiq_m = {'SBP Lin\newline(\DeltaPTT)','SBP Log\newline(\DeltaPTT)', ...
          'SBP Lin\newline(PAT)','SBP Log\newline(PAT)', ...
          'DBP Lin\newline(\DeltaPTT)','DBP Log\newline(\DeltaPTT)', ...
          'DBP Lin\newline(PAT)','DBP Log\newline(PAT)'};
set(gca, 'XTick', 1:8, 'XTickLabel', etiq_m, 'FontSize', 8);
ylim([0 10.5]);
ylabel('RMSE (mmHg)', 'FontWeight','bold', 'FontSize', 9);
title('Comparación de error cuadrático medio (RMSE): Calibración Individual (M=3) vs. Grupal (M=18)', ...
    'FontWeight','bold', 'FontSize', 9.5);
legend([b6(1) b6(2)], {'Individual (media \pm DE, N=6)','Grupal global (M=18)'}, ...
    'Location','northwest', 'FontSize', 8.5);
grid on; box on;
exportgraphics(fig6, fullfile(dir_figuras, 'Fig6_Comparativa_RMSE_Ind_vs_Grupal.png'), 'Resolution', 300);
close(fig6);

%% 6. RESUMEN DE AUDITORÍA EN CONSOLA
fprintf('\n=========================================================================\n');
fprintf('  RESUMEN CONSOLIDADO — PROCESAMIENTO EN LOTE COMPLETADO\n');
fprintf('=========================================================================\n');
fprintf('Registros aceptados (SNR >= 12 dB en ambos PPG): %d / %d\n', ...
    sum(T_Calidad.Dictamen == "ACEPTADO"), height(T_Calidad));
fprintf('Retención global de latidos: %.1f%% +/- %.1f%% (min = %.1f%%)\n\n', ...
    mean(T_Calidad.Pct_Retenidos), std(T_Calidad.Pct_Retenidos), min(T_Calidad.Pct_Retenidos));

disp('--- TABLA RESUMEN POR ETAPA (N = 6) Y PRUEBAS t PAREADAS ---');
disp(T_Resumen_Etapas_Grupo);

disp('--- TABLA DE LOS 8 MODELOS OLS GRUPALES (N = 6, M = 18, PREDICTOR EN ms) ---');
disp(T_Reg_Grupal);

disp('--- RESUMEN INTER-SUJETO DE LOS 8 MODELOS OLS INDIVIDUALES (M = 3) ---');
disp(T_Reg_Ind_Resumen);

fprintf('Excel exportado en: %s\n', archivo_xlsx);
fprintf('Tablas CSV en:      %s\n', dir_csv);
fprintf('Figuras 300 dpi en: %s\n', dir_figuras);
fprintf('=========================================================================\n');

%% ========================================================================
%  FUNCIONES LOCALES AUXILIARES (100% MATLAB BASE + SIGNAL PROCESSING)
% =========================================================================

function [snr_dB, pot_60hz_pct] = calcular_snr_welch(x, fs, banda_sig, banda_ruido)
    x = double(x(:));
    x = detrend(x, 'linear');
    win_len = min(4 * fs, numel(x));
    if mod(win_len, 2) ~= 0, win_len = win_len - 1; end
    noverlap = floor(win_len / 2);
    nfft     = max(4096, 2^nextpow2(win_len));
    [Pxx, f] = pwelch(x, hann(win_len), noverlap, nfft, fs);
    p_sig    = bandpower(Pxx, f, banda_sig,   'psd');
    p_ruido  = bandpower(Pxx, f, banda_ruido, 'psd');
    snr_dB   = 10 * log10(max(p_sig, eps) / max(p_ruido, eps));
    p_60     = bandpower(Pxx, f, [58 62],     'psd');
    p_tot    = bandpower(Pxx, f, [0.5 100],   'psd');
    pot_60hz_pct = 100 * p_60 / max(p_tot, eps);
end

function rac = calcular_rac(x_filt, fs)
    x = double(x_filt(:)) - mean(x_filt);
    if std(x) < eps
        rac = 0;
        return;
    end
    max_lag = round(1.50 * fs);
    min_lag = round(0.35 * fs); % 40 a 171 lpm
    [r, lags] = xcorr(x, max_lag, 'coeff');
    mask = (lags >= min_lag) & (lags <= max_lag);
    rac  = max(r(mask));
end

function [r_max, lag_ms] = calcular_xcorr_dppg(d_prox, d_dist, fs)
    a = d_prox(:) - mean(d_prox);
    b = d_dist(:) - mean(d_dist);
    max_lag = round(0.25 * fs); % +/- 250 ms
    [r, lags] = xcorr(b, a, max_lag, 'coeff');
    mask = (lags >= round(0.020 * fs)) & (lags <= round(0.220 * fs));
    r_sub    = r(mask);
    lags_sub = lags(mask);
    [r_max, idx_m] = max(r_sub);
    lag_ms = lags_sub(idx_m) / fs * 1000.0;
end

function locs_R = detectar_picos_R_positivos(ecg_f, sat_mask, fs)
    ecg_limpio = ecg_f;
    ecg_limpio(sat_mask) = 0;

    blk_len = 2 * fs;
    n_blk   = floor(numel(ecg_limpio) / blk_len);
    blk_max = zeros(n_blk, 1);
    for b = 1:n_blk
        i1 = (b - 1)*blk_len + 1;
        i2 = b * blk_len;
        if ~any(sat_mask(i1:i2))
            blk_max(b) = max(ecg_limpio(i1:i2));
        else
            blk_max(b) = NaN;
        end
    end
    blk_max = blk_max(~isnan(blk_max) & blk_max > 0);
    if isempty(blk_max)
        R_ref = my_prctile(ecg_limpio(ecg_limpio > 0), 98);
    else
        R_ref = median(blk_max);
    end

    min_h    = 0.45 * R_ref;
    min_prom = 0.38 * R_ref;
    min_dist = round(0.38 * fs); % Periodo refractario 380 ms (~158 lpm máx)

    [~, locs_R] = findpeaks(ecg_f, ...
        'MinPeakHeight',     min_h, ...
        'MinPeakProminence', min_prom, ...
        'MinPeakDistance',   min_dist);
end

function out = extraer_metricas_latidos(locs_R, dppg_o, dppg_d, sat_mask, fs, dL_m, k_mad)
    N_sig = numel(dppg_o);
    nR    = numel(locs_R);

    o_min = round(0.080 * fs);  o_max = round(0.320 * fs);
    d_min = round(0.130 * fs);  d_max = round(0.460 * fs);
    marg_sat_pre  = round(0.150 * fs);
    marg_sat_post = round(0.450 * fs);

    rr_all = diff(locs_R);
    rr_med = median(rr_all);

    pat_o_b    = nan(nR, 1);
    pat_d_b    = nan(nR, 1);
    dptt_b     = nan(nR, 1);
    idx_prox_b = nan(nR, 1);
    idx_dist_b = nan(nR, 1);
    flag_sat   = false(nR, 1);
    flag_fisio = false(nR, 1);
    flag_comp  = true(nR, 1);

    for k = 1:nR
        iR = locs_R(k);
        if k < nR
            rr_sig = locs_R(k+1) - iR;
        else
            rr_sig = rr_med;
        end

        lim_d_fin = min([iR + d_max, iR + rr_sig - round(0.060*fs), N_sig]);
        lim_o_fin = min([iR + o_max, iR + rr_sig - round(0.100*fs), N_sig]);
        if (iR + d_min >= lim_d_fin) || (iR + o_min >= lim_o_fin)
            flag_comp(k) = false;
            continue;
        end

        s1 = max(1, iR - marg_sat_pre);
        s2 = min(N_sig, iR + marg_sat_post);
        if any(sat_mask(s1:s2))
            flag_sat(k) = true;
            continue;
        end

        [~, rel_o] = max(dppg_o(iR + o_min : lim_o_fin));
        [~, rel_d] = max(dppg_d(iR + d_min : lim_d_fin));

        i_prox = iR + o_min + rel_o - 1;
        i_dist = iR + d_min + rel_d - 1;

        po_ms   = (i_prox - iR) / fs * 1000.0;
        pd_ms   = (i_dist - iR) / fs * 1000.0;
        dptt_ms = (i_dist - i_prox) / fs * 1000.0;

        idx_prox_b(k) = i_prox;
        idx_dist_b(k) = i_dist;
        pat_o_b(k)    = po_ms;
        pat_d_b(k)    = pd_ms;
        dptt_b(k)     = dptt_ms;

        if (dptt_ms <= 25) || (dptt_ms >= 220) || ...
           (po_ms <= 85)   || (po_ms >= 315)   || ...
           (pd_ms <= 135)  || (pd_ms >= 455)
            flag_fisio(k) = true;
        end
    end

    idx_brutos = find(flag_comp);
    n_brutos   = numel(idx_brutos);
    n_rech_sat = sum(flag_sat(idx_brutos));
    n_rech_fis = sum(~flag_sat(idx_brutos) & flag_fisio(idx_brutos));

    cand = flag_comp & ~flag_sat & ~flag_fisio;

    flag_mad = false(nR, 1);
    if sum(cand) >= 5
        out_o = es_atipico_mad(pat_o_b(cand), k_mad, 3.0);
        out_d = es_atipico_mad(pat_d_b(cand), k_mad, 3.0);
        out_p = es_atipico_mad(dptt_b(cand),  k_mad, 3.0);
        idx_cand = find(cand);
        flag_mad(idx_cand(out_o | out_d | out_p)) = true;
    end

    n_rech_mad = sum(flag_mad);
    valid      = cand & ~flag_mad;

    pat_o_v = pat_o_b(valid);
    pat_d_v = pat_d_b(valid);
    dptt_v  = dptt_b(valid);
    pwv_v   = dL_m ./ (dptt_v / 1000.0);

    rr_valid_s = [];
    for k = 1:(nR - 1)
        if ~flag_sat(k) && ~flag_sat(k+1)
            dt_s = (locs_R(k+1) - locs_R(k)) / fs;
            if dt_s >= 0.38 && dt_s <= 1.50
                rr_valid_s(end+1, 1) = dt_s; %#ok<AGROW>
            end
        end
    end
    if isempty(rr_valid_s)
        fc_lpm = NaN;
    else
        fc_lpm = 60.0 / mean(rr_valid_s);
    end

    out.n_brutos       = n_brutos;
    out.n_rech_sat     = n_rech_sat;
    out.n_rech_fisio   = n_rech_fis;
    out.n_rech_mad     = n_rech_mad;
    out.n_validos      = sum(valid);
    out.pct_retenidos  = 100.0 * out.n_validos / max(n_brutos, 1);
    out.pat_oreja_med  = mean(pat_o_v);
    out.pat_oreja_de   = std(pat_o_v);
    out.pat_dedo_med   = mean(pat_d_v);
    out.pat_dedo_de    = std(pat_d_v);
    out.dptt_med       = mean(dptt_v);
    out.dptt_de        = std(dptt_v);
    out.pwv_med        = mean(pwv_v);
    out.pwv_de         = std(pwv_v);
    out.fc_ecg_lpm     = fc_lpm;
    out.idx_R_valid    = locs_R(valid);
    out.idx_prox_valid = idx_prox_b(valid);
    out.idx_dist_valid = idx_dist_b(valid);
    out.dptt_valid     = dptt_v;
end

function es_out = es_atipico_mad(v, k_umbral, piso_sigma)
    med_v   = median(v);
    mad_v   = median(abs(v - med_v));
    sigma_r = max(1.4826 * mad_v, piso_sigma);
    es_out  = abs(v - med_v) > (k_umbral * sigma_r);
end

function fit = ajustar_ols(x, y, tipo)
    x = double(x(:));
    y = double(y(:));
    M = numel(y);
    if strcmpi(tipo, 'log')
        z = log(x);
    else
        z = x;
    end

    % Modelo y = pendiente * z + intercepto (convención Sección 5.4: a_i/c_i y b_i/d_i)
    X          = [z, ones(M, 1)];
    beta       = X \ y;
    pendiente  = beta(1);
    intercepto = beta(2);
    y_hat      = X * beta;
    res        = y - y_hat;

    SS_res = sum(res.^2);
    SS_tot = sum((y - mean(y)).^2);
    if SS_tot > eps
        R2 = 1.0 - SS_res / SS_tot;
    else
        R2 = NaN;
    end
    RMSE = sqrt(mean(res.^2));
    MAE  = mean(abs(res));

    C = corrcoef(z, y);
    r_p = C(1, 2);

    if M > 2
        df      = M - 2;
        R2_adj  = 1.0 - (1.0 - R2) * (M - 1) / df;
        s2      = SS_res / df;
        Szz     = sum((z - mean(z)).^2);
        SE_pend = sqrt(s2 / max(Szz, eps));
        t_pend  = pendiente / max(SE_pend, eps);
        if ~isfinite(t_pend)
            p_val = NaN;
        elseif t_pend == 0
            p_val = 1.0;
        else
            p_val = betainc(df / (df + t_pend^2), df / 2, 0.5);
        end
    else
        R2_adj = NaN; SE_pend = NaN; p_val = NaN;
    end

    fit.pendiente  = pendiente;
    fit.intercepto = intercepto;
    fit.SE_pend    = SE_pend;
    fit.R2     = R2;
    fit.R2_adj = R2_adj;
    fit.RMSE   = RMSE;
    fit.MAE    = MAE;
    fit.r      = r_p;
    fit.p_val  = p_val;
    fit.y_hat  = y_hat;
    fit.res    = res;
end

function [t_val, p_val] = prueba_t_pareada(x2, x1)
    d  = double(x2(:)) - double(x1(:));
    n  = numel(d);
    df = n - 1;
    sd = std(d);
    if sd < eps || df < 1
        t_val = 0; p_val = 1.0;
        return;
    end
    t_val = mean(d) / (sd / sqrt(n));
    p_val = betainc(df / (df + t_val^2), df / 2, 0.5);
end

function q = my_prctile(x, p)
    x = sort(double(x(:)));
    n = numel(x);
    if n == 0, q = NaN; return; end
    if n == 1, q = x(1); return; end
    pos = 1 + (n - 1) * (p / 100.0);
    i_lo = floor(pos);
    i_hi = ceil(pos);
    q = x(i_lo) + (pos - i_lo) * (x(i_hi) - x(i_lo));
end

function z = normalizar_z(x)
    s = std(x);
    if s < eps, z = zeros(size(x)); else, z = (x - mean(x)) / s; end
end
