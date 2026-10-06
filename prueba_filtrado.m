clc;
clear;
close all;

% ============================================================
% PRUEBA DE FILTRADO SOBRE 4 ECG
% ============================================================

URL = 'http://localhost:8001';

MACHINE_FILE = ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\machine_measurements.csv';


% ============================================================
% IDS DE PRUEBA
% ============================================================

id_60 = '40000680';
id_none = '40001657';
id_50 = '40226728';
id_baseline = '40038055';


ids = {
    id_60
    id_none
    id_50
    id_baseline
};


% ============================================================
% CARGAR MACHINE MEASUREMENTS
% ============================================================

fprintf('\nCargando machine_measurements...\n');

opts = detectImportOptions(MACHINE_FILE);

opts.SelectedVariableNames = {'study_id', 'filtering'};

tabla_mm = readtable(MACHINE_FILE, opts);

ids_mm = string(tabla_mm.study_id);

fprintf('machine_measurements cargado correctamente.\n');


% ============================================================
% PROBAR LOS CUATRO CASOS
% ============================================================

for k = 1:length(ids)

    study_id = ids{k};

    fprintf('\n');
    fprintf('===============================================\n');
    fprintf('Procesando ECG %d de 4\n', k);
    fprintf('Study ID: %s\n', study_id);
    fprintf('===============================================\n');


    % ========================================================
    % OBTENER FILTERING DESDE MACHINE_MEASUREMENTS
    % ========================================================

    idx = ids_mm == string(study_id);

    if any(idx)

        filtering = string( ...
            tabla_mm.filtering(find(idx, 1)));

        if strlength(filtering) == 0
            filtering = "<not specified>";
        end

    else

        filtering = "<sin informacion>";

    end


    % ========================================================
    % SOLICITAR ECG AL CLUSTER
    % ========================================================

    respuesta = webread( ...
        [URL '/ecg?id=' study_id]);


    % ========================================================
    % OBTENER DATOS
    % ========================================================

    ecg = double(respuesta.data);

    fs = respuesta.fs;

    nombres = respuesta.sig_name;


    fprintf('Filtering: %s\n', filtering);
    fprintf('Fs: %.2f Hz\n', fs);
    fprintf('Muestras: %d\n', size(ecg,1));
    fprintf('Canales: %d\n', size(ecg,2));


    % ========================================================
    % FILTRAR
    % ========================================================

    [ecg_butterworth, ecg_equiripple] = ...
        filtrar_ecg(ecg, fs);


    % ========================================================
    % TIEMPO
    % ========================================================

    tiempo = (0:size(ecg,1)-1) / fs;


    % ========================================================
    % ELEGIR DERIVACIÓN
    % ========================================================

    canal = 1;


    % ========================================================
    % GRAFICAR
    %
    % Original + Butterworth + FIR
    % EN UNA SOLA GRÁFICA
    % ========================================================

    figure( ...
        'Name', ...
        ['ECG ' study_id ' - ' nombres{canal}], ...
        'NumberTitle', ...
        'off', ...
        'Color', ...
        'white');


    % ORIGINAL

    plot( ...
        tiempo, ...
        ecg(:,canal), ...
        'DisplayName', ...
        'Original');

    hold on;


    % BUTTERWORTH

    plot( ...
        tiempo, ...
        ecg_butterworth(:,canal), ...
        'DisplayName', ...
        'Butterworth orden 6 - 30 Hz');


    % FIR EQUIRIPPLE

    plot( ...
        tiempo, ...
        ecg_equiripple(:,canal), ...
        'DisplayName', ...
        'FIR equiripple - 301 coef.');


    hold off;


    % ========================================================
    % TÍTULOS Y EJES
    % ========================================================

    title([ ...
        'ECG - Study ID: ' study_id ...
        ' - Derivación: ' nombres{canal}]);


    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');


    legend('Location','best');


    % ========================================================
    % ESCALA ECG
    %
    % 25 mm = 1 segundo
    % 10 mm = 1 mV
    %
    % 1 mm = 0.04 s
    % 1 mm = 0.1 mV
    % ========================================================

    ax = gca;

    daspect(ax,[1 2.5 1]);


    % ========================================================
    % CUADRÍCULA TIPO ECG
    % ========================================================

    grid(ax,'on');

    ax.XGrid = 'on';
    ax.YGrid = 'on';

    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';

    ax.XMinorTick = 'on';
    ax.YMinorTick = 'on';


    % ========================================================
    % LÍMITES DEL EJE X
    % ========================================================

    xlim([tiempo(1) tiempo(end)]);


    % ========================================================
    % LÍMITES DEL EJE Y
    % ========================================================

    ymin = min([ ...
        ecg(:,canal); ...
        ecg_butterworth(:,canal); ...
        ecg_equiripple(:,canal)]);


    ymax = max([ ...
        ecg(:,canal); ...
        ecg_butterworth(:,canal); ...
        ecg_equiripple(:,canal)]);


    margen = 0.1 * (ymax-ymin);


    ylim([ ...
        ymin-margen ...
        ymax+margen]);


    % ========================================================
    % DIVISIONES PRINCIPALES
    %
    % 5 mm horizontal = 0.20 s
    % 5 mm vertical   = 0.50 mV
    % ========================================================

    xlim_actual = xlim;

    xticks( ...
        ceil(xlim_actual(1)/0.20)*0.20 : ...
        0.20 : ...
        floor(xlim_actual(2)/0.20)*0.20);


    ylim_actual = ylim;

    yticks( ...
        ceil(ylim_actual(1)/0.5)*0.5 : ...
        0.5 : ...
        floor(ylim_actual(2)/0.5)*0.5);


    % ========================================================
    % INFORMACIÓN
    % ========================================================

    fprintf('\n');
    fprintf('====================================================\n');
    fprintf('ECG procesado correctamente\n');
    fprintf('====================================================\n');

    fprintf('Study ID            : %s\n',study_id);
    fprintf('Derivación          : %s\n',nombres{canal});
    fprintf('Filtering           : %s\n',filtering);
    fprintf('Frecuencia muestreo : %.2f Hz\n',fs);
    fprintf('Muestras            : %d\n',size(ecg,1));
    fprintf('Duración            : %.2f segundos\n', ...
        size(ecg,1)/fs);

    fprintf('====================================================\n');

    fprintf('\nFiltrado realizado correctamente.\n');

end


fprintf('\n');
fprintf('===============================================\n');
fprintf('      PRUEBA FINALIZADA\n');
fprintf('===============================================\n');