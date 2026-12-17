function archivo = guardar_ProyectoFinal(puerto, nombre, modo)
% =========================================================================
%  PROYECTO FINAL: Adquisición Serial Asistida y Blindada (Dual-PPG + ECG)
%  Compatible con Firmware_DualPPG_P2.ino (original y versión blindada)
% =========================================================================
%  Ejemplos de uso en Command Window:
%    guardar_ProyectoFinal("COM4", "Piloto_00", "P")       % Piloto de 10 s (calibración LED y acoplamiento)
%    guardar_ProyectoFinal("COM4", "P2_ACM_SUJ01", "S")    % Protocolo completo (500 s)
%
%  Controles de calidad integrados:
%    - Monitor en vivo: alerta inmediata si PPG Oreja o Dedo se congela >= 2 s
%      y reporta en tiempo real cualquier auto-recuperación (# WARN,RECUP_...).
%    - Auditoría de telemetría # QC (9 u 11 campos), huecos ópticos máximos
%      y verificación inmediata de SNR (Welch), % 60 Hz en ECG y periodicidad
%      cardíaca R_ac (detecta falsos positivos de SNR por deriva lenta).
% =========================================================================

    puerto = string(puerto);
    nombre = string(nombre);
    modo   = upper(string(modo));

    assert(any(modo == ["P","S"]), 'Usa "P" para piloto (10 s) o "S" para protocolo completo (500 s).');
    assert(~isempty(regexp(char(nombre), '^[A-Za-z0-9_-]+$', 'once')), ...
        'Escribe el nombre sin extensión, espacios ni ruta (ej. "P2_ACM_SUJ01").');

    carpeta = fileparts(mfilename('fullpath'));
    if isempty(carpeta)
        carpeta = pwd;
    end
    archivo = fullfile(carpeta, nombre + ".csv");

    if isfile(archivo)
        error('Ya existe %s. Usa otro nombre para conservar la toma.', archivo);
    end

    if modo == "P"
        segundos = 10;
    else
        % Etapa 0 (60 s) + Etapa 1 (120 s) + Etapa 2 (20 s estab. + 120 s = 140 s)
        % + Recuperación '0' (60 s) + Etapa 3 (120 s) = 500 s totales
        segundos = 500;
    end

    fprintf('Abriendo %s a 460800 baudios...\n', puerto);
    placa = serialport(puerto, 460800, 'Timeout', 7);
    configureTerminator(placa, "LF");
    cleanupObj = onCleanup(@() cerrarSeguro(placa));
    pause(2.5); % Espera a que el ESP32 reinicie e inicialice ambos buses I2C

    % Leer mensajes de arranque para detectar # ERROR_CRITICO desde el inicio
    if placa.NumBytesAvailable > 0
        arranque = string(char(read(placa, placa.NumBytesAvailable, "uint8")));
        if contains(arranque, "# ERROR_CRITICO")
            error('Fallo de hardware al iniciar el ESP32 en %s:\n%s', puerto, strtrim(arranque));
        end
    end

    if modo == "P"
        fprintf('Coloca electrodos ECG, sensor en oreja derecha (GPIO 18/19/26) y dedo índice derecho (GPIO 21/22/27).\n');
    else
        fprintf('Voluntario sentado en reposo, sensores cubiertos con material opaco y baumanómetro en brazo izquierdo.\n');
        fprintf('RECORDATORIO: Verifica que la laptop opere únicamente con BATERÍA (aislamiento galvánico y menor 60 Hz).\n');
    end
    input('Presiona ENTER para iniciar la captura: ', 's');

    flush(placa, "input");
    writeline(placa, "S"); % Inicia captura en Etapa = 0
    reloj = tic;

    if modo == "P"
        fprintf('Capturando piloto de 10 segundos...\n');
    else
        fprintf('\n[000 s] ETAPA 0 iniciada: Reposo inicial (60 s)...\n');
    end

    % Buffer prealojado (~45 KB/s -> ~23.2 MB para 500 s; margen ~1.5x)
    buffer = zeros(1, (segundos + 15) * 45000, 'uint8');
    usados = 0;

    % Banderas de transición de etapas y alertas para modo "S"
    etapa_enviada = 0;
    alerta_bp1    = false;
    alerta_bp2    = false;
    alerta_hg     = false;
    enviado_X     = false;
    ultimo_aviso  = -1;

    % Estado del monitor en vivo de congelamiento PPG (alerta en 2 s)
    ult_oreja      = -1;
    ult_dedo       = -1;
    t_cambio_oreja = 0;
    t_cambio_dedo  = 0;
    t_aviso_oreja  = -10;
    t_aviso_dedo   = -10;
    t_ult_check    = 0;
    ult_warn_txt   = "";

    while true
        t_elap = toc(reloj);

        if t_elap > segundos + 15
            if usados == 0
                error('No llegó ningún dato desde %s. Verifica el puerto y que Firmware_DualPPG_P2.ino esté cargado.', puerto);
            end
            error('Faltó el mensaje de cierre %% FIN CAPTURA en %s. Revisa la conexión USB.', puerto);
        end

        % Control automático de etapas (sin pausas bloqueantes)
        if modo == "P"
            if t_elap >= 10 && ~enviado_X
                writeline(placa, "X");
                enviado_X = true;
            end
        else
            if t_elap >= 60 && etapa_enviada == 0
                writeline(placa, "1");
                etapa_enviada = 1;
                beep;
                fprintf('\n>>> [060 s] ETAPA 1: Línea Base en Reposo (120 s). Disparar baumanómetro a los 140 s.\n');
            end

            if t_elap >= 140 && ~alerta_bp1
                beep;
                fprintf('*** [140 s] ALERTA ETAPA 1: DISPARAR BAUMANÓMETRO AHORA (Anotar SBP1, DBP1, FC1) ***\n');
                alerta_bp1 = true;
            end

            if t_elap >= 180 && etapa_enviada == 1
                writeline(placa, "2");
                etapa_enviada = 2;
                beep;
                fprintf('\n>>> [180 s] ETAPA 2: ELEVAR AMBAS PIERNAS AHORA (45-90 grados). Esperar 20 s estabilización.\n');
            end

            if t_elap >= 280 && ~alerta_bp2
                beep;
                fprintf('*** [280 s] ALERTA ETAPA 2: DISPARAR BAUMANÓMETRO AHORA (Anotar SBP2, DBP2, FC2) ***\n');
                alerta_bp2 = true;
            end

            if t_elap >= 320 && etapa_enviada == 2
                writeline(placa, "0");
                etapa_enviada = 4;
                beep;
                fprintf('\n>>> [320 s] RECUPERACIÓN POSTURAL: Bajar pies al suelo y descansar 60 s.\n');
            end

            if t_elap >= 380 && etapa_enviada == 4
                writeline(placa, "3");
                etapa_enviada = 3;
                beep;
                fprintf('\n>>> [380 s] ETAPA 3: COMENZAR HANDGRIP AHORA (Esfuerzo 5-6/10 Borg por 75 s).\n');
            end

            if t_elap >= 455 && ~alerta_hg
                beep;
                fprintf('*** [455 s] ALERTA ETAPA 3: SOLTAR HANDGRIP Y DISPARAR BAUMANÓMETRO (SBP3, DBP3, FC3) ***\n');
                alerta_hg = true;
            end

            if t_elap >= 500 && ~enviado_X
                writeline(placa, "X");
                enviado_X = true;
                fprintf('\n>>> [500 s] FIN DE PROTOCOLO: Deteniendo ESP32 y auditando integridad...\n');
            end

            seg_int = floor(t_elap);
            if mod(seg_int, 15) == 0 && seg_int ~= ultimo_aviso && seg_int < 500
                fprintf('    Progreso: %3d / 500 s\n', seg_int);
                ultimo_aviso = seg_int;
            end
        end

        disponibles = placa.NumBytesAvailable;
        if disponibles == 0
            pause(0.005);
            continue;
        end

        anterior = usados;
        usados   = usados + disponibles;
        assert(usados <= numel(buffer), 'Se excedió el tamaño del buffer en memoria.');

        bloque = read(placa, disponibles, "uint8");
        buffer(anterior+1:usados) = bloque(:).';

        cola = char(buffer(max(1, anterior-220):usados));

        % Reportar en vivo si el ESP32 ejecutó una auto-recuperación de bus/sensor
        w_tok = regexp(cola, '# WARN,(RECUP_(?:OREJA|DEDO),\d+)\r?\n', 'tokens');
        if ~isempty(w_tok)
            w_str = string(w_tok{end}{1});
            if w_str ~= ult_warn_txt
                ult_warn_txt = w_str;
                fprintf('    [%03.0f s] AVISO ESP32: Auto-recuperación ejecutada (%s)\n', t_elap, w_str);
            end
        end

        % Monitor en vivo cada 0.25 s para alertar si algún PPG queda congelado >= 2 s
        if (t_elap - t_ult_check) >= 0.25 && usados > 100
            t_ult_check = t_elap;
            tail_str = char(buffer(max(1, usados-250):usados));
            tok_num = regexp(tail_str, '\d+,[0-3],\d+,(\d+),(\d+)\r?\n', 'tokens');
            if ~isempty(tok_num)
                val_o = str2double(tok_num{end}{1});
                val_d = str2double(tok_num{end}{2});

                if val_o ~= ult_oreja
                    ult_oreja = val_o;
                    t_cambio_oreja = t_elap;
                elseif (t_elap - t_cambio_oreja) >= 2.0 && (t_elap - t_aviso_oreja) >= 5.0
                    beep;
                    fprintf('!!! [%03.0f s] ALERTA EN VIVO: PPG OREJA CONGELADO (%.0f) >= %.1f s. Revisa cable o cancela (Ctrl+C) !!!\n', ...
                            t_elap, val_o, t_elap - t_cambio_oreja);
                    t_aviso_oreja = t_elap;
                end

                if val_d ~= ult_dedo
                    ult_dedo = val_d;
                    t_cambio_dedo = t_elap;
                elseif (t_elap - t_cambio_dedo) >= 2.0 && (t_elap - t_aviso_dedo) >= 5.0
                    beep;
                    fprintf('!!! [%03.0f s] ALERTA EN VIVO: PPG DEDO CONGELADO (%.0f) >= %.1f s. Revisa cable o cancela (Ctrl+C) !!!\n', ...
                            t_elap, val_d, t_elap - t_cambio_dedo);
                    t_aviso_dedo = t_elap;
                end
            end
        end

        if ~isempty(regexp(cola, '(% FIN CAPTURA|# ERROR_CRITICO[^\r\n]*)\r?\n', 'once'))
            break;
        end
    end

    clear cleanupObj; % Cierra y libera el puerto serial inmediatamente

    % --- PARSEO DE TRAMAS Y TELEMETRÍA # QC ---
    texto  = erase(string(char(buffer(1:usados))), char(13));
    lineas = splitlines(strip(texto));

    fallo = lineas(startsWith(lineas, "# ERROR_CRITICO"));
    if ~isempty(fallo)
        error('El ESP32 reportó un fallo de hardware: %s', fallo(1));
    end

    encabezado = "Tiempo_us,Etapa,ECG,PPG_OREJA_IR,PPG_DEDO_IR";
    inicio = find(lineas == encabezado, 1);
    assert(~isempty(inicio), 'No se recibió el encabezado CSV esperado.');

    % Extraer telemetría # QC (compatible con 9 campos o 11 campos con recuperaciones)
    lineas_qc = lineas(startsWith(lineas, "# QC,"));
    tiene_qc  = ~isempty(lineas_qc);
    qc_vals   = nan(1, 11);
    if tiene_qc
        qc_parse = sscanf(char(lineas_qc(end)), '# QC,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f');
        if numel(qc_parse) >= 9
            qc_vals(1:numel(qc_parse)) = qc_parse(:).';
            if numel(qc_parse) == 9
                qc_vals(10:11) = [0, 0];
            end
        else
            tiene_qc = false;
        end
    end

    % Filtrar cuerpo numérico y cuantificar filas corruptas/descartadas
    cuerpo = lineas(inicio+1:end);
    cuerpo = cuerpo(~startsWith(cuerpo, "%") & ~startsWith(cuerpo, "#") & strlength(cuerpo) > 0);
    n_brutas = numel(cuerpo);

    filas_cell = cellstr(cuerpo);
    formatoOK  = regexp(filas_cell, '^\d+,[0-3],\d+,\d+,\d+$', 'once');
    es_valida  = ~cellfun('isempty', formatoOK);
    filas_ok   = filas_cell(es_valida);
    n_descartadas = n_brutas - numel(filas_ok);
    n = numel(filas_ok);
    assert(n > 100, 'Se recibieron muy pocas muestras válidas (%d).', n);

    datos = sscanf(sprintf('%s\n', filas_ok{:}), '%f,%f,%f,%f,%f', [5 Inf]).';

    t_us    = datos(:,1);
    etapa_v = datos(:,2);
    ecg_v   = datos(:,3);
    oreja_v = datos(:,4);
    dedo_v  = datos(:,5);

    dt_us         = diff(t_us);
    n_no_crec     = sum(dt_us <= 0);
    n_huecos_2ms5 = sum(dt_us > 2500);
    fuera_ecg     = sum(ecg_v > 4095);
    fuera_ppg     = sum(oreja_v > 262143) + sum(dedo_v > 262143);

    % Exportación con tipos enteros exactos (sin decimales ni notación científica)
    tabla = table( ...
        uint32(t_us), ...
        uint8(etapa_v), ...
        uint16(ecg_v), ...
        uint32(oreja_v), ...
        uint32(dedo_v), ...
        'VariableNames', {'Tiempo_us', 'Etapa', 'ECG', 'PPG_OREJA_IR', 'PPG_DEDO_IR'});
    writetable(tabla, archivo, 'Delimiter', ',');

    % --- DIAGNÓSTICO DE INTEGRIDAD, HUECOS ÓPTICOS, SNR Y PERIODICIDAD R_ac ---
    t_s       = (t_us - t_us(1)) / 1e6;
    fs_real   = (n - 1) / t_s(end);
    pct_oreja = 100 * median(oreja_v) / 262143;
    pct_dedo  = 100 * median(dedo_v)  / 262143;

    % Hueco máximo real (ms) en cada canal óptico (incluyendo congelamiento al final)
    idx_o = [true; diff(oreja_v) ~= 0];
    idx_d = [true; diff(dedo_v)  ~= 0];
    t_o   = t_s(idx_o);
    t_d   = t_s(idx_d);
    max_gap_o_ms = max([0; diff(t_o); t_s(end) - t_o(end)]) * 1000;
    max_gap_d_ms = max([0; diff(t_d); t_s(end) - t_d(end)]) * 1000;

    fprintf('\n====================================================================\n');
    fprintf(' CSV GUARDADO: %s\n', archivo);
    fprintf('====================================================================\n');
    fprintf(' Muestras válidas CSV : %d (Duración: %.2f s | fs ECG: %.2f Hz)\n', n, t_s(end), fs_real);
    fprintf(' Paso temporal dt     : min=%.0f us | med=%.0f us | max=%.0f us (huecos >2.5 ms: %d)\n', ...
            min(dt_us), median(dt_us), max(dt_us), n_huecos_2ms5);
    fprintf(' Filas descartadas PC : %d | Tiempos no crecientes: %d\n', n_descartadas, n_no_crec);
    fprintf(' Nivel DC Oreja IR    : %.1f %% (Objetivo: 40%%-75%%) | Hueco máx: %.1f ms\n', pct_oreja, max_gap_o_ms);
    fprintf(' Nivel DC Dedo IR     : %.1f %% (Objetivo: 40%%-75%%) | Hueco máx: %.1f ms\n', pct_dedo,  max_gap_d_ms);

    if modo == "S"
        fprintf(' Muestras por Etapa   : E0=%d | E1=%d | E2=%d | E3=%d\n', ...
                sum(etapa_v==0), sum(etapa_v==1), sum(etapa_v==2), sum(etapa_v==3));
    end

    fallo_critico = false;
    aviso_menor   = false;

    if tiene_qc
        dur_qc_s     = qc_vals(1) / 1e6;
        filas_tx     = qc_vals(2);
        ticks_perd   = qc_vals(3);
        cola_perd    = qc_vals(4);
        leidas_oreja = qc_vals(5);
        leidas_dedo  = qc_vals(6);
        err_oreja    = qc_vals(7);
        err_dedo     = qc_vals(8);
        sin_alinear  = qc_vals(9);
        recup_oreja  = qc_vals(10);
        recup_dedo   = qc_vals(11);
        diff_tx_rx   = abs(filas_tx - n);

        fprintf(' --- Telemetría Interna ESP32 (# QC) ---\n');
        fprintf(' Filas TX ESP32 vs PC : %d TX vs %d RX (diferencia: %d)\n', filas_tx, n, diff_tx_rx);
        fprintf(' ECG pérdidas         : ticksPerdidos=%d | colaPerdida=%d | sinAlineacion=%d\n', ...
                ticks_perd, cola_perd, sin_alinear);
        fprintf(' PPG Oreja (400 Hz)   : %d muestras (%.2f Hz) | errores=%d | recup=%d\n', ...
                leidas_oreja, leidas_oreja / dur_qc_s, err_oreja, recup_oreja);
        fprintf(' PPG Dedo  (400 Hz)   : %d muestras (%.2f Hz) | errores=%d | recup=%d\n', ...
                leidas_dedo,  leidas_dedo  / dur_qc_s, err_dedo,  recup_dedo);

        if ticks_perd > 0 || cola_perd > 0 || diff_tx_rx > 0
            fallo_critico = true;
            warning(['FALLO CRITICO (# QC): Pérdida de tramas ECG/USB ' ...
                     '(ticks=%d, cola=%d, diffTX_RX=%d). Repetir toma.'], ...
                    ticks_perd, cola_perd, diff_tx_rx);
        elseif sin_alinear > 0 || recup_oreja > 0 || recup_dedo > 0 || err_oreja > 0 || err_dedo > 0
            aviso_menor = true;
            warning(['INCIDENCIA OPTICA (# QC): sinAlineacion=%d, errOreja=%d (recup=%d), ' ...
                     'errDedo=%d (recup=%d). Verifica Hueco máx y calidad por etapa.'], ...
                    sin_alinear, err_oreja, recup_oreja, err_dedo, recup_dedo);
        end
    else
        fallo_critico = true;
        warning('No se encontró la trama de telemetría # QC al final de la transmisión.');
    end

    if max_gap_o_ms > 100 || max_gap_d_ms > 100
        fallo_critico = true;
        warning('POSIBLE CONGELAMIENTO PPG: Hueco máximo Oreja = %.1f ms | Dedo = %.1f ms. Repetir toma.', ...
                max_gap_o_ms, max_gap_d_ms);
    end

    if n_descartadas > 0 || n_no_crec > 0 || n_huecos_2ms5 > 0 || fuera_ecg > 0 || fuera_ppg > 0
        fallo_critico = true;
        warning(['ALERTA EN CSV: descartadas=%d, no_crecientes=%d, huecos>2.5ms=%d, ' ...
                 'fuera_rango_ECG=%d, fuera_rango_PPG=%d.'], ...
                n_descartadas, n_no_crec, n_huecos_2ms5, fuera_ecg, fuera_ppg);
    end

    if modo == "S" && any([sum(etapa_v==0), sum(etapa_v==1), sum(etapa_v==2), sum(etapa_v==3)] == 0)
        fallo_critico = true;
        warning('Falta al menos una de las etapas (0, 1, 2 o 3) en el registro de protocolo completo.');
    end

    if pct_oreja < 40 || pct_oreja > 75
        aviso_menor = true;
        warning('Ajusta LED_OREJA en Firmware_DualPPG_P2.ino (0x1F a 0x3F) para centrar Oreja en 40%%-75%%.');
    end
    if pct_dedo < 40 || pct_dedo > 75
        aviso_menor = true;
        warning('Ajusta LED_DEDO en Firmware_DualPPG_P2.ino (0x1F a 0x3F) para centrar Dedo en 40%%-75%%.');
    end

    % --- VERIFICACIÓN DE SNR (WELCH), 60 Hz EN ECG Y PERIODICIDAD CARDÍACA (R_ac) ---
    rac_o_plot = NaN;
    rac_d_plot = NaN;
    UMBRAL_RAC = 0.40; % Periodicidad mínima para descartar falsos positivos de SNR por deriva

    try
        fprintf(' --- Calidad de Señal: SNR (PPG >= 12 dB) y Periodicidad Cardíaca (R_ac >= %.2f) ---\n', UMBRAL_RAC);
        if modo == "P"
            [se, p60, so, sd, ro, rd] = calcularCalidadRapida(t_s, ecg_v, oreja_v, dedo_v, false);
            rac_o_plot = ro;
            rac_d_plot = rd;
            fprintf(' Piloto (10 s)        : ECG=%.1f dB (60Hz=%.1f%%) | Oreja=%.1f dB (R_ac=%.2f) | Dedo=%.1f dB (R_ac=%.2f)\n', ...
                    se, p60, so, ro, sd, rd);
            if isnan(so) || isnan(sd) || so < 12 || sd < 12
                fallo_critico = true;
                warning('PILOTO RECHAZADO POR SNR (< 12 dB): Oreja=%.1f dB | Dedo=%.1f dB. Revisa contacto/luz.', so, sd);
            end
            if isnan(ro) || ro < UMBRAL_RAC
                fallo_critico = true;
                warning(['BAJA PERIODICIDAD EN OREJA (R_ac = %.2f < %.2f): Pulso enterrado en deriva/movimiento. ' ...
                         'Reacomoda el sensor en el lóbulo y fija el cable antes de iniciar modo "S".'], ro, UMBRAL_RAC);
            end
            if isnan(rd) || rd < UMBRAL_RAC
                fallo_critico = true;
                warning(['BAJA PERIODICIDAD EN DEDO (R_ac = %.2f < %.2f): Pulso con deriva/movimiento. ' ...
                         'Reacomoda el sensor del dedo índice antes de iniciar modo "S".'], rd, UMBRAL_RAC);
            end
        else
            etapas_eval = [1, 2, 3];
            for e = etapas_eval
                m_e = (etapa_v == e);
                if sum(m_e) >= 4000
                    t_e = t_s(m_e);
                    % En Etapa 2 omitir primeros 20 s de estabilización postural para evaluar SNR limpia
                    if e == 2 && (t_e(end) - t_e(1)) > 125
                        m_e = m_e & (t_s >= (t_e(1) + 20));
                    end
                    % SNR sobre etapa limpia completa; R_ac sobre últimos 40 s (ventana de análisis PAT/PTT)
                    [se, p60, so, sd, ro, rd] = calcularCalidadRapida(t_s(m_e), ecg_v(m_e), oreja_v(m_e), dedo_v(m_e), true);
                    if e == 3
                        rac_o_plot = ro;
                        rac_d_plot = rd;
                    end
                    fprintf(' Etapa %d (R_ac ult40s): ECG=%.1f dB (60Hz=%.1f%%) | Oreja=%.1f dB (R_ac=%.2f) | Dedo=%.1f dB (R_ac=%.2f)\n', ...
                            e, se, p60, so, ro, sd, rd);
                    if isnan(so) || isnan(sd) || so < 12 || sd < 12
                        fallo_critico = true;
                        warning('ETAPA %d RECHAZADA POR SNR (< 12 dB): Oreja=%.1f dB | Dedo=%.1f dB.', e, so, sd);
                    end
                    if isnan(ro) || ro < UMBRAL_RAC
                        fallo_critico = true;
                        warning(['ETAPA %d - OREJA SIN PULSO CLARO (R_ac = %.2f < %.2f en últimos 40 s): ' ...
                                 'Posible falso positivo de SNR por deriva lenta. Conviene repetir toma.'], e, ro, UMBRAL_RAC);
                    end
                    if isnan(rd) || rd < UMBRAL_RAC
                        fallo_critico = true;
                        warning(['ETAPA %d - DEDO SIN PULSO CLARO (R_ac = %.2f < %.2f en últimos 40 s): ' ...
                                 'Posible deriva o movimiento en dedo índice. Conviene repetir toma.'], e, rd, UMBRAL_RAC);
                    end
                end
            end
        end
    catch
        fprintf(' (Verificación rápida de SNR/R_ac omitida: requiere Signal Processing Toolbox.)\n');
    end

    if fallo_critico
        fprintf(' DICTAMEN FINAL       : REPETIR TOMA (ver advertencias críticas arriba).\n');
    elseif aviso_menor
        fprintf(' DICTAMEN FINAL       : ACEPTABLE CON AVISOS MENORES (SNR >= 12 dB y R_ac >= %.2f OK).\n', UMBRAL_RAC);
    else
        fprintf(' DICTAMEN FINAL       : OK (Cero pérdidas, SNR >= 12 dB y R_ac >= %.2f en ambos PPG).\n', UMBRAL_RAC);
    end
    fprintf('====================================================================\n');

    % --- VISTA PREVIA GRÁFICA (ÚLTIMOS 5 SEGUNDOS) ---
    ver = t_s >= max(0, t_s(end) - 5);
    figure('Name', ['Verificación: ' char(nombre)], 'Color', 'w');

    subplot(3,1,1);
    plot(t_s(ver), ecg_v(ver), 'k'); grid on;
    ylabel('ECG (ADC)');
    title(['ECG Derivación I — ' char(nombre)], 'Interpreter', 'none');

    subplot(3,1,2);
    plot(t_s(ver), oreja_v(ver) - median(oreja_v(ver)), 'b'); grid on;
    ylabel('\Delta IR Oreja');
    if ~isnan(rac_o_plot)
        title(sprintf('PPG Proximal Oreja (DC = %.1f%% | R_{ac} = %.2f)', pct_oreja, rac_o_plot));
    else
        title(sprintf('PPG Proximal Oreja (DC = %.1f%%)', pct_oreja));
    end

    subplot(3,1,3);
    plot(t_s(ver), dedo_v(ver) - median(dedo_v(ver)), 'r'); grid on;
    ylabel('\Delta IR Dedo'); xlabel('Tiempo (s)');
    if ~isnan(rac_d_plot)
        title(sprintf('PPG Distal Dedo (DC = %.1f%% | R_{ac} = %.2f)', pct_dedo, rac_d_plot));
    else
        title(sprintf('PPG Distal Dedo (DC = %.1f%%)', pct_dedo));
    end
end

function [snr_ecg, pct60, snr_o, snr_d, rac_o, rac_d] = calcularCalidadRapida(t_seg, ecg_seg, o_seg, d_seg, usar_ult40s_rac)
    fs  = 1000;
    t_u = (t_seg(1) : 1/fs : t_seg(end))';
    win = hanning(4000);

    % Filtro pasa-banda Butterworth 4.º orden (0.5 - 15 Hz) en SOS para evaluar periodicidad cardíaca
    [z_p, p_p, k_p] = butter(4, [0.5 15] / (fs/2), 'bandpass');
    [sos_ppg, g_ppg] = zp2sos(z_p, p_p, k_p);

    ecg_u = interp1(t_seg, double(ecg_seg), t_u, 'pchip');
    [Pe, f] = pwelch(detrend(ecg_u), win, 2000, 4000, fs);
    ps_e  = bandpower(Pe, f, [0.5 35], 'psd');
    pn_e  = bandpower(Pe, f, [40 100], 'psd');
    p60_e = bandpower(Pe, f, [59 61],  'psd');
    snr_ecg = 10 * log10(ps_e / pn_e);
    pct60   = 100 * p60_e / ps_e;

    io = [true; diff(o_seg) ~= 0];
    if sum(io) > 50
        o_u = interp1(t_seg(io), double(o_seg(io)), t_u, 'spline');
        [Po, ~] = pwelch(detrend(o_u), win, 2000, 4000, fs);
        snr_o = 10 * log10(bandpower(Po, f, [0.5 12], 'psd') / bandpower(Po, f, [15 35], 'psd'));
        if usar_ult40s_rac && (t_u(end) - t_u(1)) > 41
            o_rac_sig = o_u(t_u >= (t_u(end) - 40));
        else
            o_rac_sig = o_u;
        end
        rac_o = calcularPeriodicidadPPG(o_rac_sig, fs, sos_ppg, g_ppg);
    else
        snr_o = NaN;
        rac_o = NaN;
    end

    id = [true; diff(d_seg) ~= 0];
    if sum(id) > 50
        d_u = interp1(t_seg(id), double(d_seg(id)), t_u, 'spline');
        [Pd, ~] = pwelch(detrend(d_u), win, 2000, 4000, fs);
        snr_d = 10 * log10(bandpower(Pd, f, [0.5 12], 'psd') / bandpower(Pd, f, [15 35], 'psd'));
        if usar_ult40s_rac && (t_u(end) - t_u(1)) > 41
            d_rac_sig = d_u(t_u >= (t_u(end) - 40));
        else
            d_rac_sig = d_u;
        end
        rac_d = calcularPeriodicidadPPG(d_rac_sig, fs, sos_ppg, g_ppg);
    else
        snr_d = NaN;
        rac_d = NaN;
    end
end

function r_ac = calcularPeriodicidadPPG(sig_u, fs, sos_ppg, g_ppg)
% Calcula la mediana por bloques de 10 s del pico local de autocorrelación
% normalizada en el rango cardíaco fisiológico [0.40, 1.25] s (48 - 150 lpm).
    x = filtfilt(sos_ppg, g_ppg, detrend(sig_u));
    if numel(x) > 4 * fs
        x = x(round(0.5*fs)+1 : end-round(0.5*fs));
    end

    block_n = 10 * fs;
    n_blk   = floor(numel(x) / block_n);
    if n_blk == 0
        n_blk   = 1;
        block_n = numel(x);
    end

    max_lag = min(round(1.30 * fs), block_n - 1);
    lag_min = round(0.40 * fs);
    lag_max = round(1.25 * fs);
    lag_ini = round(0.35 * fs);

    r_vals = zeros(n_blk, 1);
    for k = 1:n_blk
        blk = x((k-1)*block_n + 1 : k*block_n);
        xc  = blk - mean(blk);
        if sum(xc.^2) <= 0 || max_lag <= lag_ini
            r_vals(k) = 0;
            continue;
        end
        [ac, lags] = xcorr(xc, max_lag, 'normalized');
        mask = (lags >= lag_ini) & (lags <= max_lag);
        ac_sub   = ac(mask);
        lags_sub = lags(mask);

        if numel(ac_sub) < 3
            r_vals(k) = 0;
            continue;
        end
        [pks, locs] = findpeaks(ac_sub);
        if isempty(pks)
            r_vals(k) = 0;
            continue;
        end
        en_rango = (lags_sub(locs) >= lag_min) & (lags_sub(locs) <= lag_max);
        if any(en_rango)
            r_vals(k) = max(0, max(pks(en_rango)));
        else
            r_vals(k) = 0;
        end
    end

    r_ac = median(r_vals);
end

function cerrarSeguro(placa)
    try
        if isvalid(placa)
            writeline(placa, "X");
            delete(placa);
        end
    catch
    end
end