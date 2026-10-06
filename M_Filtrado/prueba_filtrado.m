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


    % --------------------------------------------------------
    % Graficar las cuatro señales
    %
    % Original
    % Butterworth
    % FIR 301
    % FIR 1001
    % --------------------------------------------------------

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


    % --------------------------------------------------------
    % Información
    % --------------------------------------------------------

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

end


fprintf('\n');
fprintf('===============================================\n');
fprintf('      PRUEBA FINALIZADA\n');
fprintf('===============================================\n');
