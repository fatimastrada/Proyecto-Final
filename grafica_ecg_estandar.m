function grafica_ecg_estandar(tiempo, ecg, ecg_filtrado, fs, study_id, nombre_derivacion)

% ============================================================
% GRÁFICA ECG CON ESCALA ESTÁNDAR
%
% 25 mm = 1 segundo
% 10 mm = 1 mV
%
% 1 mm = 0.04 s
% 1 mm = 0.1 mV
% ============================================================


figure( ...
    'Name', ['ECG ' study_id], ...
    'NumberTitle', 'off', ...
    'Color', 'white');


% ============================================================
% SELECCIONAR UN SEGMENTO
% ============================================================

% Mostrar los primeros 5 segundos

duracion = 5;

muestras = min( ...
    round(duracion * fs), ...
    length(tiempo));


t = tiempo(1:muestras);

original = ecg(1:muestras);

filtrado = ecg_filtrado(1:muestras);


% ============================================================
% RANGO VERTICAL
% ============================================================

ymin = min([original(:); filtrado(:)]);

ymax = max([original(:); filtrado(:)]);

margen = 0.1 * (ymax - ymin);

ymin = ymin - margen;

ymax = ymax + margen;


% ============================================================
% GRAFICAR
% ============================================================

plot( ...
    t, ...
    original, ...
    'DisplayName', 'Original');

hold on;

plot( ...
    t, ...
    filtrado, ...
    'DisplayName', 'Filtrado');


grid on;

box on;


xlabel('Tiempo (s)');

ylabel('Amplitud (mV)');


title({ ...
    ['Study ID: ' study_id], ...
    ['Derivación: ' nombre_derivacion] ...
    });


legend( ...
    'Location', ...
    'best');


xlim([t(1) t(end)]);

ylim([ymin ymax]);


% ============================================================
% ESCALA ECG
% ============================================================

ax = gca;


% ------------------------------------------------------------
% Relación física
%
% 25 mm / segundo
% 10 mm / mV
%
% Por lo tanto:
%
% 1 segundo = 25 mm
% 1 mV     = 10 mm
%
% Para que 1 mm horizontal tenga la misma dimensión visual
% que 1 mm vertical:
%
% dy/dx = 10/25 = 0.4 mV/s
% ------------------------------------------------------------

pbaspect(ax, [25 10 1]);


% ============================================================
% CONFIGURACIÓN DE LOS EJES
% ============================================================

% Líneas de cuadrícula principales cada 0.2 s y 0.5 mV

xticks( ...
    t(1):0.2:t(end));

yticks( ...
    ceil(ymin/0.5)*0.5 : ...
    0.5 : ...
    floor(ymax/0.5)*0.5);


end