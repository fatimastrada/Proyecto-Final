clc;
clear;
close all;

% ============================================================
% PRUEBA DE FILTRADO SOBRE 4 ECG
%
% Se comparan:
%   - Señal original
%   - Butterworth orden 6 - fc = 30 Hz
%   - FIR Equiripple - 301 coeficientes
%   - FIR Equiripple - 1001 coeficientes
% ============================================================

URL = 'http://localhost:8001';


% ============================================================
% IDs DE PRUEBA
% ============================================================

id_60 = '40000680';
id_none = '40001657';
id_50 = '40226728';
id_baseline = '40038055';


% ============================================================
% PROBAR LOS CUATRO CASOS
% ============================================================

ids = {
    id_60
    id_none
    id_50
    id_baseline
};


for k = 1:length(ids)

    study_id = ids{k};

    fprintf('\n');
    fprintf('===============================================\n');
    fprintf('Procesando ECG %d de 4\n', k);
    fprintf('Study ID: %s\n', study_id);
    fprintf('===============================================\n');


    % --------------------------------------------------------
    % Solicitar ECG al cluster
    % --------------------------------------------------------

    respuesta = webread( ...
        [URL '/ecg?id=' study_id]);


    % --------------------------------------------------------
    % Obtener datos
    % --------------------------------------------------------

    ecg = double(respuesta.data);

    fs = respuesta.fs;

    nombres = respuesta.sig_name;


    fprintf('Fs: %.2f Hz\n', fs);
    fprintf('Muestras: %d\n', size(ecg,1));
    fprintf('Canales: %d\n', size(ecg,2));


    % --------------------------------------------------------
    % Filtrar
    % --------------------------------------------------------

    [ecg_butterworth, ecg_fir301, ecg_fir1001] = ...
        filtrar_ecg( ...
        ecg, ...
        fs, ...
        '');


    fprintf('Filtros aplicados correctamente.\n');


    % --------------------------------------------------------
    % Tiempo
    % --------------------------------------------------------

    tiempo = (0:size(ecg,1)-1) / fs;


    % --------------------------------------------------------
    % Elegir derivación
    % --------------------------------------------------------

    canal = 1;


    % ========================================================
    % GRAFICA COMPLETA
    % ========================================================

    figure( ...
        'Name',['ECG ' study_id ' - ' nombres{canal}], ...
        'NumberTitle','off', ...
        'Color','white');


    % --------------------------------------------------------
    % Señal original
    % --------------------------------------------------------

    plot( ...
        tiempo, ...
        ecg(:,canal), ...
        'DisplayName','Original');

    hold on;


    % --------------------------------------------------------
    % Butterworth
    % --------------------------------------------------------

    plot( ...
        tiempo, ...
        ecg_butterworth(:,canal), ...
        'DisplayName', ...
        'Butterworth - orden 6 - fc = 30 Hz');


    % --------------------------------------------------------
    % FIR 301
    % --------------------------------------------------------

    plot( ...
        tiempo, ...
        ecg_fir301(:,canal), ...
        'DisplayName', ...
        'FIR Equiripple - 301 coeficientes');


    % --------------------------------------------------------
    % FIR 1001
    % --------------------------------------------------------

    plot( ...
        tiempo, ...
        ecg_fir1001(:,canal), ...
        'DisplayName', ...
        'FIR Equiripple - 1001 coeficientes');


    hold off;


    % --------------------------------------------------------
    % Título
    % --------------------------------------------------------

    title([ ...
        'ECG - Study ID: ' study_id ...
        ' - Derivación: ' nombres{canal}]);


    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');


    legend('Location','best');


    % --------------------------------------------------------
    % Escala estándar de ECG
    %
    % 25 mm/s
    % 10 mm/mV
    % --------------------------------------------------------

    ax = gca;

    daspect(ax,[1 2.5 1]);


    % --------------------------------------------------------
    % Cuadrícula
    % --------------------------------------------------------

    ax.XGrid = 'on';
    ax.YGrid = 'on';

    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';


    % --------------------------------------------------------
    % Límites automáticos
    % considerando las cuatro señales
    % --------------------------------------------------------

    xlim([tiempo(1) tiempo(end)]);


    ymin = min([ ...
        ecg(:,canal); ...
        ecg_butterworth(:,canal); ...
        ecg_fir301(:,canal); ...
        ecg_fir1001(:,canal)]);


    ymax = max([ ...
        ecg(:,canal); ...
        ecg_butterworth(:,canal); ...
        ecg_fir301(:,canal); ...
        ecg_fir1001(:,canal)]);


    margen = 0.1 * (ymax-ymin);


    if margen == 0
        margen = 0.1;
    end


    ylim([ ...
        ymin-margen ...
        ymax+margen]);


    % ========================================================
    % INFORMACION
    % ========================================================

    fprintf('\n');
    fprintf('====================================================\n');
    fprintf('ECG procesado correctamente\n');
    fprintf('====================================================\n');

    fprintf('Study ID            : %s\n',study_id);
    fprintf('Derivación          : %s\n',nombres{canal});
    fprintf('Frecuencia muestreo : %.2f Hz\n',fs);
    fprintf('Muestras            : %d\n',size(ecg,1));

    fprintf('Duración            : %.2f segundos\n', ...
        size(ecg,1)/fs);

    fprintf('====================================================\n');


% ============================================================
% AMPLIACION DE LA ZONA DE LA ONDA P
% ============================================================

    fprintf('\n');
    fprintf('AMPLIACION DE LA ONDA P\n');
    fprintf('----------------------------------------\n');

    inicio_P = input('Ingrese el tiempo de INICIO de la zona a amplificar (s): ');
    fin_P = input('Ingrese el tiempo de FIN de la zona a amplificar (s): ');

    % Verificar que los valores sean válidos
    if inicio_P < tiempo(1) || fin_P > tiempo(end) || inicio_P >= fin_P
        error('Los tiempos ingresados no son válidos.');
    end

    % Buscar las muestras correspondientes
    muestra_inicio = find(tiempo >= inicio_P, 1, 'first');
    muestra_fin = find(tiempo <= fin_P, 1, 'last');

    % Datos de la zona seleccionada
    tiempo_P = tiempo(muestra_inicio:muestra_fin);

    original_P = ecg(muestra_inicio:muestra_fin, canal);
    butter_P = ecg_butterworth(muestra_inicio:muestra_fin, canal);
    fir301_P = ecg_fir301(muestra_inicio:muestra_fin, canal);
    fir1001_P = ecg_fir1001(muestra_inicio:muestra_fin, canal);

    % Crear figura ampliada
    figure('Name',['AMPLIACION ONDA P - ECG ' study_id], ...
           'NumberTitle','off', ...
           'Color','white');

    plot(tiempo_P, original_P, ...
        'DisplayName','Original');
    hold on;

    plot(tiempo_P, butter_P, ...
        'DisplayName','Butterworth - orden 6 - fc = 30 Hz');

    plot(tiempo_P, fir301_P, ...
        'DisplayName','FIR Equiripple - 301 coeficientes');

    plot(tiempo_P, fir1001_P, ...
        'DisplayName','FIR Equiripple - 1001 coeficientes');

    hold off;

    title(['Ampliación de la onda P - ECG ' study_id]);
    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');
    legend('Location','best');

    ax = gca;
    daspect(ax,[1 2.5 1]);

    ax.XGrid = 'on';
    ax.YGrid = 'on';
    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';

    xlim([inicio_P fin_P]);

    % Ajustar automáticamente el eje Y solamente a la zona de P
    todos_P = [
        original_P;
        butter_P;
        fir301_P;
        fir1001_P
    ];

    ymin_P = min(todos_P);
    ymax_P = max(todos_P);

    margen_P = 0.1 * (ymax_P - ymin_P);

    if margen_P == 0
        margen_P = 0.1;
    end

    ylim([ymin_P - margen_P ymax_P + margen_P]);


    % ========================================================
    % GRAFICA AMPLIADA
    % ========================================================

    figure( ...
        'Name',['AMPLIACION ONDA P - ' study_id], ...
        'NumberTitle','off', ...
        'Color','white');


    % --------------------------------------------------------
    % Original
    % --------------------------------------------------------

    plot( ...
        tiempo(muestra_inicio:muestra_fin), ...
        ecg(muestra_inicio:muestra_fin,canal), ...
        'DisplayName','Original');

    hold on;


    % --------------------------------------------------------
    % Butterworth
    % --------------------------------------------------------

    plot( ...
        tiempo(muestra_inicio:muestra_fin), ...
        ecg_butterworth(muestra_inicio:muestra_fin,canal), ...
        'DisplayName', ...
        'Butterworth - orden 6 - fc = 30 Hz');


    % --------------------------------------------------------
    % FIR 301
    % --------------------------------------------------------

    plot( ...
        tiempo(muestra_inicio:muestra_fin), ...
        ecg_fir301(muestra_inicio:muestra_fin,canal), ...
        'DisplayName', ...
        'FIR Equiripple - 301 coeficientes');


    % --------------------------------------------------------
    % FIR 1001
    % --------------------------------------------------------

    plot( ...
        tiempo(muestra_inicio:muestra_fin), ...
        ecg_fir1001(muestra_inicio:muestra_fin,canal), ...
        'DisplayName', ...
        'FIR Equiripple - 1001 coeficientes');


    hold off;


    % --------------------------------------------------------
    % Título
    % --------------------------------------------------------

    title([ ...
        'Ampliación zona de onda P - Study ID: ' ...
        study_id ...
        ' - Derivación: ' nombres{canal}]);


    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');


    legend('Location','best');


    % --------------------------------------------------------
    % Escala estándar de ECG
    % --------------------------------------------------------

    ax = gca;

    daspect(ax,[1 2.5 1]);


    % --------------------------------------------------------
    % Cuadrícula
    % --------------------------------------------------------

    ax.XGrid = 'on';
    ax.YGrid = 'on';

    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'on';


    % --------------------------------------------------------
    % Límites de la ampliación
    % --------------------------------------------------------

    xlim([ ...
        tiempo(muestra_inicio) ...
        tiempo(muestra_fin)]);


    % Calcular límites verticales solamente para
    % la zona ampliada

    datos_zoom = [ ...
        ecg(muestra_inicio:muestra_fin,canal); ...
        ecg_butterworth(muestra_inicio:muestra_fin,canal); ...
        ecg_fir301(muestra_inicio:muestra_fin,canal); ...
        ecg_fir1001(muestra_inicio:muestra_fin,canal)];


    ymin_zoom = min(datos_zoom);

    ymax_zoom = max(datos_zoom);


    margen_zoom = ...
        0.15*(ymax_zoom-ymin_zoom);


    if margen_zoom == 0
        margen_zoom = 0.1;
    end


    ylim([ ...
        ymin_zoom-margen_zoom ...
        ymax_zoom+margen_zoom]);


end


fprintf('\n');
fprintf('===============================================\n');
fprintf('      PRUEBA FINALIZADA\n');
fprintf('===============================================\n');