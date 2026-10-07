clear;
clc;

fprintf('\n');
fprintf('===============================================\n');
fprintf('       EVALUACION DE 5 SEÑALES\n');
fprintf('===============================================\n');

%% =========================================================
% CONFIGURACION
% ==========================================================

URL = 'http://localhost:8001';

MACHINE_FILE = ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';

N = 5;

%% =========================================================
% INGRESAR STUDY IDs
% ==========================================================

study_ids = cell(N,1);

fprintf('\nIngrese los %d Study ID:\n\n', N);

for k = 1:N

    study_ids{k} = input( ...
        sprintf('Study ID %d: ', k), ...
        's');

end

%% =========================================================
% LEER MACHINE MEASUREMENTS
% ==========================================================

fprintf('\nLeyendo machine_measurements...\n');

machine = readtable( ...
    MACHINE_FILE, ...
    'VariableNamingRule', 'preserve');

%% =========================================================
% TABLA DE RESULTADOS
% ==========================================================

resultados_lote = table( ...
    cell(0,1), ...
    cell(0,1), ...
    cell(0,1), ...
    cell(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    zeros(0,1), ...
    'VariableNames', { ...
    'Study_ID', ...
    'Derivacion', ...
    'Filtro', ...
    'Filtering', ...
    'Duracion_ms', ...
    'Amplitud_max_mV', ...
    'Amplitud_min_mV', ...
    'Pico_pico_mV', ...
    'Tiempo_pico_ms', ...
    'Area_mV_s', ...
    'Energia_mV2_s', ...
    'Correlacion_original', ...
    'RMSE_mV', ...
    'Cambio_amplitud_porcentaje', ...
    'Diferencia_pico_ms'});

%% =========================================================
% BUCLE DE LAS 5 SEÑALES
% ==========================================================

for k = 1:N

    study_id = study_ids{k};

    fprintf('\n');
    fprintf('===============================================\n');
    fprintf('SEÑAL %d DE %d\n', k, N);
    fprintf('Study ID: %s\n', study_id);
    fprintf('===============================================\n');

    %% -----------------------------------------------------
    % OBTENER ECG
    % ------------------------------------------------------

    try

        respuesta = webread( ...
            [URL '/ecg?id=' study_id]);

    catch ME

        fprintf('\nERROR AL OBTENER ECG\n');
        fprintf('Study ID: %s\n', study_id);
        fprintf('Mensaje: %s\n', ME.message);
        fprintf('Se pasa a la siguiente señal.\n');

        continue;

    end

    %% -----------------------------------------------------
    % LEER DATOS
    % ------------------------------------------------------

    try

        fs = double(respuesta.fs);
        data = double(respuesta.data);
        sig_name = respuesta.sig_name;

        [n_muestras, n_canales] = size(data);

        fprintf('Fs: %d Hz\n', fs);
        fprintf('Canales: %d\n', n_canales);
        fprintf('Muestras: %d\n', n_muestras);

    catch ME

        fprintf('\nERROR AL LEER LOS DATOS\n');
        fprintf('Mensaje: %s\n', ME.message);
        fprintf('Se pasa a la siguiente señal.\n');

        continue;

    end

    %% -----------------------------------------------------
    % BUSCAR DERIVACION II
    % ------------------------------------------------------

    indice_derivacion = [];

    for c = 1:length(sig_name)

        nombre = char(sig_name{c});

        if strcmpi(strtrim(nombre), 'II')

            indice_derivacion = c;
            break;

        end

    end

    if isempty(indice_derivacion)

        fprintf('\nNo se encontro derivacion II.\n');
        fprintf('Se pasa a la siguiente señal.\n');

        continue;

    end

    nombre_derivacion = 'II';

    fprintf('Derivacion utilizada: II\n');

    %% -----------------------------------------------------
    % EXTRAER DERIVACION II
    % ------------------------------------------------------

    senal = data(:, indice_derivacion);

    t = (0:n_muestras-1)' / fs;

    %% -----------------------------------------------------
    % APLICAR FILTROS
    % ------------------------------------------------------

    try

        [ecg_butterworth, ...
         ecg_fir301, ...
         ecg_fir1001] = ...
            filtrar_ecg_1(senal, fs);

    catch ME

        fprintf('\nERROR AL APLICAR FILTROS\n');
        fprintf('Mensaje: %s\n', ME.message);
        fprintf('Se pasa a la siguiente señal.\n');

        continue;

    end

    fprintf('Filtros aplicados correctamente.\n');

    %% -----------------------------------------------------
    % BUSCAR FILTERING
    % ------------------------------------------------------

    filtering = 'No informado';

    try

        idx = find( ...
            machine.study_id == str2double(study_id), ...
            1);

        if ~isempty(idx)

            if ismember( ...
                    'filtering', ...
                    machine.Properties.VariableNames)

                valor = machine.filtering(idx);

                if iscell(valor)

                    filtering = char(valor{1});

                elseif isstring(valor)

                    filtering = char(valor(1));

                elseif ischar(valor)

                    filtering = valor;

                end

            end

        end

    catch

        filtering = 'No informado';

    end

    %% =====================================================
    % GRAFICO COMPLETO
    % ======================================================

    figure( ...
        'Name', ['ECG ' study_id], ...
        'NumberTitle', 'off', ...
        'Color', 'white');

    plot(t, senal, ...
        'DisplayName', 'Original');

    hold on;

    plot(t, ecg_butterworth, ...
        'DisplayName', 'Butterworth');

    plot(t, ecg_fir301, ...
        'DisplayName', 'FIR 301');

    plot(t, ecg_fir1001, ...
        'DisplayName', 'FIR 1001');

    hold off;

    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');

    title(['ECG ' study_id ' - Derivacion II']);

    legend('Location', 'best');

    grid on;

    %% =====================================================
    % SELECCIONAR ZONA DE ONDA P
    % ======================================================

    fprintf('\n');
    fprintf('Ingrese el tiempo inicial del zoom.\n');

    inicio_zoom = input( ...
        'Inicio del zoom (s): ');

    fin_zoom = inicio_zoom + 1;

    idx_zoom = ...
        t >= inicio_zoom & ...
        t <= fin_zoom;

    if sum(idx_zoom) < 20

        fprintf('\nZona de zoom invalida.\n');
        close all;
        continue;

    end

    t_zoom = t(idx_zoom);

    original_zoom = senal(idx_zoom);
    butter_zoom = ecg_butterworth(idx_zoom);
    fir301_zoom = ecg_fir301(idx_zoom);
    fir1001_zoom = ecg_fir1001(idx_zoom);

    %% =====================================================
    % GRAFICO AMPLIADO
    % ======================================================

    figure( ...
        'Name', ['Seleccion onda P - ' study_id], ...
        'NumberTitle', 'off', ...
        'Color', 'white');

    plot(t_zoom, original_zoom, ...
        'DisplayName', 'Original');

    hold on;

    plot(t_zoom, butter_zoom, ...
        'DisplayName', 'Butterworth');

    plot(t_zoom, fir301_zoom, ...
        'DisplayName', 'FIR 301');

    plot(t_zoom, fir1001_zoom, ...
        'DisplayName', 'FIR 1001');

    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');

    title(['Seleccione la onda P - ' study_id]);

    legend('Location', 'best');

    grid on;

    %% =====================================================
    % SELECCIONAR INICIO Y FIN DE P
    % ======================================================

    fprintf('\n');
    fprintf('Haga clic en el INICIO de la onda P.\n');
    fprintf('Haga clic en el FINAL de la onda P.\n');

    [x_click, ~] = ginput(2);

    inicio_P = min(x_click);
    fin_P = max(x_click);

    %% -----------------------------------------------------
    % MARCAR VENTANA
    % ------------------------------------------------------

    hold on;

    xline( ...
        inicio_P, ...
        '--', ...
        'Inicio P', ...
        'LineWidth', 1.2);

    xline( ...
        fin_P, ...
        '--', ...
        'Fin P', ...
        'LineWidth', 1.2);

    hold off;

    %% =====================================================
    % EXTRAER VENTANA P
    % ======================================================

    idx_P = ...
        t_zoom >= inicio_P & ...
        t_zoom <= fin_P;

    if sum(idx_P) < 5

        fprintf('\nVentana P demasiado pequena.\n');
        close all;
        continue;

    end

    t_P = t_zoom(idx_P);

    P_original = original_zoom(idx_P);
    P_butter = butter_zoom(idx_P);
    P_fir301 = fir301_zoom(idx_P);
    P_fir1001 = fir1001_zoom(idx_P);

    %% =====================================================
    % METRICAS
    % ======================================================

    duracion_P_ms = ...
        (fin_P - inicio_P) * 1000;

    % Amplitudes

    amplitud_max_original = max(P_original);
    amplitud_max_butter = max(P_butter);
    amplitud_max_fir301 = max(P_fir301);
    amplitud_max_fir1001 = max(P_fir1001);

    amplitud_min_original = min(P_original);
    amplitud_min_butter = min(P_butter);
    amplitud_min_fir301 = min(P_fir301);
    amplitud_min_fir1001 = min(P_fir1001);

    % Pico a pico

    pico_pico_original = ...
        amplitud_max_original - amplitud_min_original;

    pico_pico_butter = ...
        amplitud_max_butter - amplitud_min_butter;

    pico_pico_fir301 = ...
        amplitud_max_fir301 - amplitud_min_fir301;

    pico_pico_fir1001 = ...
        amplitud_max_fir1001 - amplitud_min_fir1001;

    % Tiempo de pico

    [~, i_original] = max(P_original);
    [~, i_butter] = max(P_butter);
    [~, i_fir301] = max(P_fir301);
    [~, i_fir1001] = max(P_fir1001);

    tiempo_pico_original = ...
        t_P(i_original);

    tiempo_pico_butter = ...
        t_P(i_butter);

    tiempo_pico_fir301 = ...
        t_P(i_fir301);

    tiempo_pico_fir1001 = ...
        t_P(i_fir1001);

    tiempo_pico_original_ms = ...
        (tiempo_pico_original - inicio_P) * 1000;

    tiempo_pico_butter_ms = ...
        (tiempo_pico_butter - inicio_P) * 1000;

    tiempo_pico_fir301_ms = ...
        (tiempo_pico_fir301 - inicio_P) * 1000;

    tiempo_pico_fir1001_ms = ...
        (tiempo_pico_fir1001 - inicio_P) * 1000;

    % Area

    area_original = ...
        trapz(t_P, abs(P_original));

    area_butter = ...
        trapz(t_P, abs(P_butter));

    area_fir301 = ...
        trapz(t_P, abs(P_fir301));

    area_fir1001 = ...
        trapz(t_P, abs(P_fir1001));

    % Energia

    energia_original = ...
        trapz(t_P, P_original.^2);

    energia_butter = ...
        trapz(t_P, P_butter.^2);

    energia_fir301 = ...
        trapz(t_P, P_fir301.^2);

    energia_fir1001 = ...
        trapz(t_P, P_fir1001.^2);

    % Correlacion

    corr_butter = corr( ...
        P_original, P_butter);

    corr_fir301 = corr( ...
        P_original, P_fir301);

    corr_fir1001 = corr( ...
        P_original, P_fir1001);

    % RMSE

    rmse_butter = sqrt(mean( ...
        (P_original - P_butter).^2));

    rmse_fir301 = sqrt(mean( ...
        (P_original - P_fir301).^2));

    rmse_fir1001 = sqrt(mean( ...
        (P_original - P_fir1001).^2));

    % Cambio de amplitud

    if pico_pico_original ~= 0

        cambio_amplitud_butter = ...
            abs(pico_pico_butter - pico_pico_original) ...
            / abs(pico_pico_original) * 100;

        cambio_amplitud_fir301 = ...
            abs(pico_pico_fir301 - pico_pico_original) ...
            / abs(pico_pico_original) * 100;

        cambio_amplitud_fir1001 = ...
            abs(pico_pico_fir1001 - pico_pico_original) ...
            / abs(pico_pico_original) * 100;

    else

        cambio_amplitud_butter = NaN;
        cambio_amplitud_fir301 = NaN;
        cambio_amplitud_fir1001 = NaN;

    end

    % Diferencia del pico

    diferencia_pico_butter = ...
        abs(tiempo_pico_butter - tiempo_pico_original) * 1000;

    diferencia_pico_fir301 = ...
        abs(tiempo_pico_fir301 - tiempo_pico_original) * 1000;

    diferencia_pico_fir1001 = ...
        abs(tiempo_pico_fir1001 - tiempo_pico_original) * 1000;

    %% =====================================================
    % TABLA DE RESULTADOS
    % ======================================================

    Filtro = {
        'Original'
        'Butterworth'
        'FIR 301'
        'FIR 1001'
        };

    Study_ID = repmat({study_id}, 4, 1);
    Derivacion = repmat({'II'}, 4, 1);
    Filtering = repmat({filtering}, 4, 1);

    Duracion_ms = [
        duracion_P_ms
        duracion_P_ms
        duracion_P_ms
        duracion_P_ms
        ];

    Amplitud_max_mV = [
        amplitud_max_original
        amplitud_max_butter
        amplitud_max_fir301
        amplitud_max_fir1001
        ];

    Amplitud_min_mV = [
        amplitud_min_original
        amplitud_min_butter
        amplitud_min_fir301
        amplitud_min_fir1001
        ];

    Pico_pico_mV = [
        pico_pico_original
        pico_pico_butter
        pico_pico_fir301
        pico_pico_fir1001
        ];

    Tiempo_pico_ms = [
        tiempo_pico_original_ms
        tiempo_pico_butter_ms
        tiempo_pico_fir301_ms
        tiempo_pico_fir1001_ms
        ];

    Area_mV_s = [
        area_original
        area_butter
        area_fir301
        area_fir1001
        ];

    Energia_mV2_s = [
        energia_original
        energia_butter
        energia_fir301
        energia_fir1001
        ];

    Correlacion_original = [
        1
        corr_butter
        corr_fir301
        corr_fir1001
        ];

    RMSE_mV = [
        0
        rmse_butter
        rmse_fir301
        rmse_fir1001
        ];

    Cambio_amplitud_porcentaje = [
        0
        cambio_amplitud_butter
        cambio_amplitud_fir301
        cambio_amplitud_fir1001
        ];

    Diferencia_pico_ms = [
        0
        diferencia_pico_butter
        diferencia_pico_fir301
        diferencia_pico_fir1001
        ];

    resultados = table( ...
        Study_ID, ...
        Derivacion, ...
        Filtro, ...
        Filtering, ...
        Duracion_ms, ...
        Amplitud_max_mV, ...
        Amplitud_min_mV, ...
        Pico_pico_mV, ...
        Tiempo_pico_ms, ...
        Area_mV_s, ...
        Energia_mV2_s, ...
        Correlacion_original, ...
        RMSE_mV, ...
        Cambio_amplitud_porcentaje, ...
        Diferencia_pico_ms);

    %% =====================================================
    % AGREGAR A RESULTADOS GENERALES
    % ======================================================

    resultados_lote = [
        resultados_lote
        resultados
        ];

    fprintf('\nAnalisis completado correctamente.\n');

    %% -----------------------------------------------------
    % CERRAR FIGURAS ANTES DE LA SIGUIENTE SEÑAL
    % ------------------------------------------------------

    close all;

end

%% =========================================================
% GUARDAR RESULTADOS
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('       EVALUACION FINALIZADA\n');
fprintf('===============================================\n');

fprintf('\nCantidad de filas obtenidas: %d\n', ...
    height(resultados_lote));

if height(resultados_lote) > 0

    writetable( ...
        resultados_lote, ...
        'resultados_5_ondaP.csv');

    fprintf('\nResultados guardados en:\n');
    fprintf('resultados_10_ondaP.csv\n');

end
%% =========================================================
% GUARDAR RESULTADOS
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('       EVALUACION FINALIZADA\n');
fprintf('===============================================\n');

fprintf('\nCantidad de filas obtenidas: %d\n', ...
    height(resultados_lote));

%% =========================================================
% MOSTRAR TABLA DE RESULTADOS EN LA TERMINAL
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('       TABLA DE RESULTADOS\n');
fprintf('===============================================\n');

disp(resultados_lote);

if height(resultados_lote) > 0

    writetable( ...
        resultados_lote, ...
        'resultados_5_ondaP.csv');

    fprintf('\nResultados guardados en:\n');
    fprintf('resultados_5_ondaP.csv\n');

end

%% =========================================================
% PROMEDIOS
% ==========================================================

if height(resultados_lote) > 0

    fprintf('\n');
    fprintf('===============================================\n');
    fprintf('       PROMEDIOS DE LOS FILTROS\n');
    fprintf('===============================================\n');

    filtros = {
        'Butterworth'
        'FIR 301'
        'FIR 1001'
        };

    for f = 1:3

        idx = strcmp( ...
            resultados_lote.Filtro, ...
            filtros{f});

        fprintf('\n%s:\n', filtros{f});

        fprintf('  Correlacion media: %.5f\n', ...
            mean( ...
            resultados_lote.Correlacion_original(idx), ...
            'omitnan'));

        fprintf('  RMSE medio: %.6f mV\n', ...
            mean( ...
            resultados_lote.RMSE_mV(idx), ...
            'omitnan'));

        fprintf('  Cambio de amplitud medio: %.2f %%\n', ...
            mean( ...
            resultados_lote.Cambio_amplitud_porcentaje(idx), ...
            'omitnan'));

        fprintf('  Diferencia de pico media: %.3f ms\n', ...
            mean( ...
            resultados_lote.Diferencia_pico_ms(idx), ...
            'omitnan'));

    end

end

fprintf('\n');
fprintf('===============================================\n');
fprintf('       FIN DEL ANALISIS\n');
fprintf('===============================================\n');