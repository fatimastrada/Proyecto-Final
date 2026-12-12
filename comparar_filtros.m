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

[ecg_butterworth, ecg_fir301, ecg_fir501] = ...
    filtrar_ecg(senal, fs);

fprintf('Filtros aplicados correctamente.\n');


%% Tiempo

t = (0:length(senal)-1) / fs;


%% =========================================================
% ECG COMPLETO
% Original + Butterworth + FIR 301 + FIR 501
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
    'DisplayName', 'Butterworth (orden 4, fc = 20 Hz)');

plot(t, ecg_fir301, ...
    'DisplayName', 'FIR 301 coef. (fir2, coseno elevado 10-40 Hz)');

plot(t, ecg_fir501, ...
    'DisplayName', 'FIR 501 coef. (fir2, coseno elevado 10-35 Hz)');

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

fir501_zoom = ecg_fir501(idx_zoom);


%% =========================================================
% GRAFICO AMPLIADO DE LA ONDA P
% Original + Butterworth + FIR 301 + FIR 501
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
    'DisplayName', 'Butterworth (orden 4, fc = 20 Hz)');

plot(t_zoom, fir301_zoom, ...
    'DisplayName', 'FIR 301 coef. (fir2, coseno elevado 10-40 Hz)');

plot(t_zoom, fir501_zoom, ...
    'DisplayName', 'FIR 501 coef. (fir2, coseno elevado 10-35 Hz)');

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
fprintf('  - Butterworth orden 4 - fc = 20 Hz (filtfilt)\n');
fprintf('  - FIR 301 coeficientes (fir2, ventana de Blackman, coseno elevado 10-40 Hz)\n');
fprintf('  - FIR 501 coeficientes (fir2, ventana de Blackman, coseno elevado 10-35 Hz)\n');

%% Exportar la figura ampliada (recortada y en alta resolucion)
fig_zoom = gcf;                                  % la figura ampliada es la ultima abierta
legend(gca, 'Location', 'northeast');            % leyenda dentro del grafico, no encima del titulo
nombre_img = ['OndaP_ECG_' study_id '_' nombre_derivacion];
exportgraphics(fig_zoom, [nombre_img '.png'], 'Resolution', 600);   % imagen para Word
exportgraphics(fig_zoom, [nombre_img '.pdf'], 'ContentType', 'vector');   % vectorial, sin perder calidad al ampliar
fprintf('Figura guardada: %s.png y %s.pdf\n', nombre_img, nombre_img);

%% =========================================================
% FIGURA CON MAS ZOOM SOBRE LA ONDA P (sin escala de ECG)
% ==========================================================
ini_P = input('\nInicio de la ventana de la onda P (s): ');
fin_P = input('Fin de la ventana de la onda P (s): ');

idx_P = t >= ini_P & t <= fin_P;
tP    = t(idx_P) * 1000;                    % en ms, mas facil de leer

figP = figure('Name', ['Zoom onda P - ECG ' study_id], 'Color', 'white', ...
    'Units', 'centimeters', 'Position', [2 2 16 9]);   % tamano pensado para una hoja A4
plot(tP, senal(idx_P),           'Color', [0.65 0.65 0.65], 'LineWidth', 1.0, 'DisplayName', 'Original'); hold on;
plot(tP, ecg_butterworth(idx_P), 'LineWidth', 1.6, 'DisplayName', 'Butterworth (orden 4, fc = 20 Hz)');
plot(tP, ecg_fir301(idx_P),      'LineWidth', 1.6, 'DisplayName', 'FIR 301 coef. (fir2, coseno elevado 10-40 Hz)');
plot(tP, ecg_fir501(idx_P),      'LineWidth', 1.6, 'DisplayName', 'FIR 501 coef. (fir2, coseno elevado 10-35 Hz)');
hold off; grid on; box on;
xlim([tP(1) tP(end)]);
xlabel('Tiempo (ms)'); ylabel('Amplitud (mV)');
title(['Onda P - ECG ' study_id ' - ' nombre_derivacion]);
legend('Location', 'best');
set(gca, 'FontSize', 11);

nombre_img = ['ZoomP_ECG_' study_id '_' nombre_derivacion];
exportgraphics(figP, [nombre_img '.png'], 'Resolution', 600);
exportgraphics(figP, [nombre_img '.pdf'], 'ContentType', 'vector');
fprintf('Figura guardada: %s.png y %s.pdf\n', nombre_img, nombre_img);