clear;
clc;
close all;
%% =========================================================
% PARTE 1 - GRAFICACIÓN DE DIFERENTES FILTROS
% ==========================================================
%% Configuracion

URL = 'http://localhost:8001';

MACHINE_FILE = ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';


%% Ingresar study_id

study_id = input('Ingrese study_id: ', 's');


%% Obtener ECG desde el servidor

respuesta = webread([URL '/ecg?id=' study_id]);

ecg = double(respuesta.data);
fs = respuesta.fs;
nombres = respuesta.sig_name;


%% Obtener filtering desde machine_measurements local

fprintf('\nBuscando informacion de filtering...\n');

opts = detectImportOptions(MACHINE_FILE);

opts.SelectedVariableNames = {'study_id', 'filtering'};

tabla_mm = readtable(MACHINE_FILE, opts);

ids = string(tabla_mm.study_id);
idx = ids == string(study_id);

if any(idx)

    filtering = string(tabla_mm.filtering(find(idx, 1)));

    if strlength(filtering) == 0
        filtering = "<not specified>";
    end

else

    filtering = "<sin informacion>";

end


%% Mostrar informacion

fprintf('\n========================================\n');
fprintf('ECG %s\n', study_id);
fprintf('========================================\n');

fprintf('Frecuencia de muestreo: %d Hz\n', fs);
fprintf('Cantidad de muestras: %d\n', size(ecg,1));
fprintf('Cantidad de derivaciones: %d\n', size(ecg,2));

fprintf('Filtering informado: %s\n', filtering);

fprintf('\nDerivaciones disponibles:\n');

for i = 1:length(nombres)
    fprintf('%d - %s\n', i, nombres{i});
end


%% Seleccionar derivacion

derivacion = input('\nSeleccione el numero de derivacion: ');

if derivacion < 1 || derivacion > size(ecg,2)
    error('Numero de derivacion invalido.');
end

senal = ecg(:, derivacion);

nombre_derivacion = nombres{derivacion};


%% Aplicar filtros

fprintf('\nAplicando filtros...\n');

[ecg_butterworth, ecg_fir301, ecg_fir1001] = ...
    filtrar_ecg(senal, fs);

fprintf('Filtros aplicados correctamente.\n');


%% Tiempo

t = (0:length(senal)-1) / fs;


%% =========================================================
% ECG COMPLETO
% Original + Butterworth + FIR 301 + FIR 1001
% Escala ECG: 25 mm/s y 10 mm/mV
% ==========================================================

figure( ...
    'Name', ...
    ['ECG ' study_id ' - ' nombre_derivacion], ...
    'NumberTitle', ...
    'off', ...
    'Color', ...
    'white');

plot(t, senal, ...
    'DisplayName', 'Original');

hold on;

plot(t, ecg_butterworth, ...
    'DisplayName', 'Butterworth - orden 6 - fc = 30 Hz');

plot(t, ecg_fir301, ...
    'DisplayName', 'FIR Equiripple - 301 coeficientes');

plot(t, ecg_fir1001, ...
    'DisplayName', 'FIR Equiripple - 1001 coeficientes');

hold off;

title(['ECG ' study_id ' - ' nombre_derivacion]);

xlabel('Tiempo (s)');
ylabel('Amplitud (mV)');

legend('Location', 'best');


%% Escala visual del ECG
% 25 mm = 1 segundo
% 10 mm = 1 mV

ax = gca;

daspect(ax, [1 2.5 1]);


%% Cuadricula tipo ECG

grid(ax, 'on');

ax.XMinorGrid = 'on';
ax.YMinorGrid = 'on';

ax.XGrid = 'on';
ax.YGrid = 'on';


% 1 mm = 0.04 s
% 5 mm = 0.20 s

xlim_actual = xlim;

xticks( ...
    ceil(xlim_actual(1)/0.20)*0.20 : ...
    0.20 : ...
    floor(xlim_actual(2)/0.20)*0.20);

ax.XMinorTick = 'on';


% 1 mm = 0.1 mV
% 5 mm = 0.5 mV

ylim_actual = ylim;

yticks( ...
    ceil(ylim_actual(1)/0.5)*0.5 : ...
    0.5 : ...
    floor(ylim_actual(2)/0.5)*0.5);

ax.YMinorTick = 'on';


% Cantidad de subdivisiones entre líneas principales

ax.XMinorGrid = 'on';
ax.YMinorGrid = 'on';


%% =========================================================
% Seleccionar intervalo para observar onda P
% ==========================================================

inicio = input( ...
    '\nIngrese el tiempo de inicio del intervalo a observar (s): ');

duracion = 1;

fin = inicio + duracion;

idx_zoom = t >= inicio & t <= fin;

t_zoom = t(idx_zoom);

original_zoom = senal(idx_zoom);

butter_zoom = ecg_butterworth(idx_zoom);

fir301_zoom = ecg_fir301(idx_zoom);

fir1001_zoom = ecg_fir1001(idx_zoom);


%% =========================================================
% GRAFICO AMPLIADO DE LA ONDA P
% Original + Butterworth + FIR 301 + FIR 1001
% Escala ECG: 25 mm/s y 10 mm/mV
% ==========================================================

figure( ...
    'Name', ...
    ['Onda P - ECG ' study_id ' - ' nombre_derivacion], ...
    'NumberTitle', ...
    'off', ...
    'Color', ...
    'white');

plot(t_zoom, original_zoom, ...
    'DisplayName', 'Original');

hold on;

plot(t_zoom, butter_zoom, ...
    'DisplayName', 'Butterworth - orden 6 - fc = 30 Hz');

plot(t_zoom, fir301_zoom, ...
    'DisplayName', 'FIR Equiripple - 301 coeficientes');

plot(t_zoom, fir1001_zoom, ...
    'DisplayName', 'FIR Equiripple - 1001 coeficientes');

hold off;


title(['Onda P - ECG ' study_id ' - ' nombre_derivacion]);

xlabel('Tiempo (s)');
ylabel('Amplitud (mV)');

legend('Location', 'best');


%% Escala visual del ECG
% 25 mm = 1 segundo
% 10 mm = 1 mV

ax = gca;

daspect(ax, [1 2.5 1]);


%% Cuadricula tipo ECG

grid(ax, 'on');

ax.XMinorGrid = 'on';
ax.YMinorGrid = 'on';

ax.XGrid = 'on';
ax.YGrid = 'on';


% En el eje X:
% 1 mm = 0.04 s
% 5 mm = 0.20 s

xlim_actual = xlim;

xticks( ...
    ceil(xlim_actual(1)/0.20)*0.20 : ...
    0.20 : ...
    floor(xlim_actual(2)/0.20)*0.20);

ax.XMinorTick = 'on';


% En el eje Y:
% 1 mm = 0.1 mV
% 5 mm = 0.5 mV

ylim_actual = ylim;

yticks( ...
    ceil(ylim_actual(1)/0.5)*0.5 : ...
    0.5 : ...
    floor(ylim_actual(2)/0.5)*0.5);

ax.YMinorTick = 'on';


%% Final

fprintf('\nProceso finalizado.\n');
fprintf('Escala utilizada: 25 mm/s y 10 mm/mV.\n');
fprintf('Filtros comparados:\n');
fprintf('  - Butterworth orden 6 - fc = 30 Hz\n');
fprintf('  - FIR Equiripple - 301 coeficientes\n');
fprintf('  - FIR Equiripple - 1001 coeficientes\n');

%% =========================================================
% PARTE 2 - MEDICION DE LA ONDA P
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('       MEDICION DE LA ONDA P\n');
fprintf('===============================================\n');

fprintf('\nEn la figura ampliada de la onda P:\n');
fprintf('1. Haga clic en el inicio de la onda P.\n');
fprintf('2. Haga clic en el final de la onda P.\n');
fprintf('\n');


%% =========================================================
% SELECCIONAR UNA UNICA VENTANA DE LA ONDA P
% ==========================================================

figure(gcf);

[x_click, ~] = ginput(2);

inicio_P = min(x_click);
fin_P = max(x_click);


%% =========================================================
% MOSTRAR MARCAS SOBRE EL GRAFICO
% ==========================================================

hold on;

xline( ...
    inicio_P, ...
    '--', ...
    'Inicio P', ...
    'LineWidth', 1.2, ...
    'DisplayName', 'Inicio P');

xline( ...
    fin_P, ...
    '--', ...
    'Fin P', ...
    'LineWidth', 1.2, ...
    'DisplayName', 'Fin P');

hold off;


%% =========================================================
% INDICES CORRESPONDIENTES A LA MISMA VENTANA
% PARA LAS CUATRO SEÑALES
% ==========================================================

idx_P = ...
    t_zoom >= inicio_P & ...
    t_zoom <= fin_P;

t_P = t_zoom(idx_P);

P_original = original_zoom(idx_P);
P_butter = butter_zoom(idx_P);
P_fir301 = fir301_zoom(idx_P);
P_fir1001 = fir1001_zoom(idx_P);


%% =========================================================
% DURACION DE LA VENTANA DE ANALISIS
% ==========================================================

duracion_P = fin_P - inicio_P;

duracion_P_ms = duracion_P * 1000;


%% =========================================================
% AMPLITUD MAXIMA
% ==========================================================

amplitud_max_original = max(P_original);

amplitud_max_butter = max(P_butter);

amplitud_max_fir301 = max(P_fir301);

amplitud_max_fir1001 = max(P_fir1001);


%% =========================================================
% AMPLITUD MINIMA
% ==========================================================

amplitud_min_original = min(P_original);

amplitud_min_butter = min(P_butter);

amplitud_min_fir301 = min(P_fir301);

amplitud_min_fir1001 = min(P_fir1001);


%% =========================================================
% AMPLITUD PICO A PICO
% ==========================================================

pico_pico_original = ...
    amplitud_max_original - amplitud_min_original;

pico_pico_butter = ...
    amplitud_max_butter - amplitud_min_butter;

pico_pico_fir301 = ...
    amplitud_max_fir301 - amplitud_min_fir301;

pico_pico_fir1001 = ...
    amplitud_max_fir1001 - amplitud_min_fir1001;


%% =========================================================
% TIEMPO DEL PICO MAXIMO
% ==========================================================

[~, indice_max_original] = max(P_original);

[~, indice_max_butter] = max(P_butter);

[~, indice_max_fir301] = max(P_fir301);

[~, indice_max_fir1001] = max(P_fir1001);


tiempo_pico_original = ...
    t_P(indice_max_original);

tiempo_pico_butter = ...
    t_P(indice_max_butter);

tiempo_pico_fir301 = ...
    t_P(indice_max_fir301);

tiempo_pico_fir1001 = ...
    t_P(indice_max_fir1001);


tiempo_pico_original_ms = ...
    (tiempo_pico_original - inicio_P) * 1000;

tiempo_pico_butter_ms = ...
    (tiempo_pico_butter - inicio_P) * 1000;

tiempo_pico_fir301_ms = ...
    (tiempo_pico_fir301 - inicio_P) * 1000;

tiempo_pico_fir1001_ms = ...
    (tiempo_pico_fir1001 - inicio_P) * 1000;


%% =========================================================
% AREA
% ==========================================================

area_original = ...
    trapz(t_P, abs(P_original));

area_butter = ...
    trapz(t_P, abs(P_butter));

area_fir301 = ...
    trapz(t_P, abs(P_fir301));

area_fir1001 = ...
    trapz(t_P, abs(P_fir1001));


%% =========================================================
% ENERGIA
% ==========================================================

energia_original = ...
    trapz(t_P, P_original.^2);

energia_butter = ...
    trapz(t_P, P_butter.^2);

energia_fir301 = ...
    trapz(t_P, P_fir301.^2);

energia_fir1001 = ...
    trapz(t_P, P_fir1001.^2);


%% =========================================================
% CORRELACION CON LA SEÑAL ORIGINAL
% ==========================================================

corr_butter = ...
    corr(P_original, P_butter);

corr_fir301 = ...
    corr(P_original, P_fir301);

corr_fir1001 = ...
    corr(P_original, P_fir1001);


%% =========================================================
% RMSE RESPECTO A LA SEÑAL ORIGINAL
% ==========================================================

rmse_butter = ...
    sqrt(mean((P_original - P_butter).^2));

rmse_fir301 = ...
    sqrt(mean((P_original - P_fir301).^2));

rmse_fir1001 = ...
    sqrt(mean((P_original - P_fir1001).^2));


%% =========================================================
% CAMBIO DE AMPLITUD PICO A PICO
% ==========================================================

cambio_amplitud_butter = ...
    abs(pico_pico_butter - pico_pico_original) ...
    / abs(pico_pico_original) * 100;

cambio_amplitud_fir301 = ...
    abs(pico_pico_fir301 - pico_pico_original) ...
    / abs(pico_pico_original) * 100;

cambio_amplitud_fir1001 = ...
    abs(pico_pico_fir1001 - pico_pico_original) ...
    / abs(pico_pico_original) * 100;


%% =========================================================
% DIFERENCIA EN TIEMPO DEL PICO
% ==========================================================

diferencia_pico_butter = ...
    abs(tiempo_pico_butter - tiempo_pico_original) * 1000;

diferencia_pico_fir301 = ...
    abs(tiempo_pico_fir301 - tiempo_pico_original) * 1000;

diferencia_pico_fir1001 = ...
    abs(tiempo_pico_fir1001 - tiempo_pico_original) * 1000;


%% =========================================================
% TABLA DE RESULTADOS
% ==========================================================

Filtro = {
    'Original'
    'Butterworth'
    'FIR 301'
    'FIR 1001'
    };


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
    Filtro, ...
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


%% =========================================================
% MOSTRAR RESULTADOS
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('        RESULTADOS DE LA ONDA P\n');
fprintf('===============================================\n');

fprintf('\nInicio de P: %.4f s\n', inicio_P);

fprintf('Fin de P   : %.4f s\n', fin_P);

fprintf('Duracion de la ventana: %.2f ms\n', duracion_P_ms);

fprintf('\n');

disp(resultados);


%% =========================================================
% RESUMEN DE COMPARACION
% ==========================================================

fprintf('\n');
fprintf('===============================================\n');
fprintf('        COMPARACION DE FILTROS\n');
fprintf('===============================================\n');


fprintf('\nButterworth:\n');

fprintf('  Correlacion: %.5f\n', corr_butter);

fprintf('  RMSE: %.6f mV\n', rmse_butter);

fprintf('  Cambio de amplitud: %.2f %%\n', ...
    cambio_amplitud_butter);

fprintf('  Diferencia del pico: %.3f ms\n', ...
    diferencia_pico_butter);


fprintf('\nFIR 301:\n');

fprintf('  Correlacion: %.5f\n', corr_fir301);

fprintf('  RMSE: %.6f mV\n', rmse_fir301);

fprintf('  Cambio de amplitud: %.2f %%\n', ...
    cambio_amplitud_fir301);

fprintf('  Diferencia del pico: %.3f ms\n', ...
    diferencia_pico_fir301);


fprintf('\nFIR 1001:\n');

fprintf('  Correlacion: %.5f\n', corr_fir1001);

fprintf('  RMSE: %.6f mV\n', rmse_fir1001);

fprintf('  Cambio de amplitud: %.2f %%\n', ...
    cambio_amplitud_fir1001);

fprintf('  Diferencia del pico: %.3f ms\n', ...
    diferencia_pico_fir1001);


%% =========================================================
% GUARDAR RESULTADOS
% ==========================================================

nombre_archivo = ...
    ['resultados_ondaP_' study_id '_' nombre_derivacion '.mat'];


save( ...
    nombre_archivo, ...
    'resultados', ...
    'inicio_P', ...
    'fin_P', ...
    'study_id', ...
    'nombre_derivacion', ...
    'filtering');


fprintf('\nResultados guardados en:\n');

fprintf('%s\n', nombre_archivo);


fprintf('\n');
fprintf('===============================================\n');
fprintf('       MEDICION FINALIZADA\n');
fprintf('===============================================\n');