clc;
clear;
close all;

% ============================================================
% PUENTE MATLAB <-> CLUSTER UNER
% VISUALIZACIÓN DE ECG FILTRADOS
% ============================================================

URL = 'http://localhost:8000';

fprintf('\n');
fprintf('====================================================\n');
fprintf('       VISUALIZACION DE ECG FILTRADOS\n');
fprintf('              PUENTE MATLAB <-> CLUSTER\n');
fprintf('====================================================\n\n');

% ------------------------------------------------------------
% 1. Obtener lista de ECG filtrados disponibles
% ------------------------------------------------------------

fprintf('Solicitando lista de ECG filtrados al cluster...\n');

try

    respuesta = webread([URL '/lista']);

catch ME

    error([ ...
        '\nNo se pudo conectar con el servidor del cluster.\n\n' ...
        'Verifique que:\n' ...
        '1. El servidor Python esté ejecutándose.\n' ...
        '2. El túnel SSH esté abierto en el puerto 8000.\n\n' ...
        'Error:\n%s'], ME.message);

end

% ------------------------------------------------------------
% 2. Obtener IDs
% ------------------------------------------------------------

ids = respuesta.ids;

if isstring(ids)

    ids = cellstr(ids);

elseif isnumeric(ids)

    ids = cellstr(string(ids));

end

cantidad = length(ids);

fprintf('\n');
fprintf('Conexión exitosa.\n');
fprintf('ECG filtrados encontrados en el cluster: %d\n', cantidad);

% ------------------------------------------------------------
% 3. Pedir Study ID
% ------------------------------------------------------------

fprintf('\n');

study_id = input( ...
    'Ingrese el Study ID que desea visualizar: ','s');

% ------------------------------------------------------------
% 4. Buscar el Study ID
% ------------------------------------------------------------

posicion = find(strcmp(ids,study_id),1);

if isempty(posicion)

    error([ ...
        '\nEl Study ID %s no se encuentra entre los ECG filtrados disponibles.\n\n' ...
        'Verifique que el ID esté escrito correctamente.'], ...
        study_id);

end

fprintf('\nStudy ID encontrado.\n');
fprintf('Posición en la lista: %d\n',posicion);

% ------------------------------------------------------------
% 5. Obtener ECG FILTRADO
% ------------------------------------------------------------

fprintf('Solicitando señal filtrada al cluster...\n');

[ecg,fs,nombres,tiempo] = ...
    leer_ecg_cluster(study_id);

fprintf('\nECG filtrado recibido correctamente.\n');

% ------------------------------------------------------------
% 6. Mostrar derivaciones disponibles
% ------------------------------------------------------------

cantidadCanales = size(ecg,2);

fprintf('\n');
fprintf('====================================================\n');
fprintf('        DERIVACIONES DISPONIBLES\n');
fprintf('====================================================\n');

for k = 1:cantidadCanales

    fprintf('   %d - %s\n',k,nombres{k});

end

fprintf('====================================================\n');

% ------------------------------------------------------------
% 7. Elegir derivación
% ------------------------------------------------------------

derivacion = input( ...
    '\nIngrese el número de la derivación que desea graficar: ');

if derivacion < 1 || derivacion > cantidadCanales

    error('La derivación seleccionada no es válida.');

end

% ------------------------------------------------------------
% 8. Graficar derivación seleccionada
%    Escala ECG estándar:
%    25 mm/s
%    10 mm/mV
% ------------------------------------------------------------

figure( ...
    'Name',['ECG FILTRADO ' study_id ' - ' nombres{derivacion}], ...
    'NumberTitle','off', ...
    'Color','white');

plot(tiempo,ecg(:,derivacion),'k');

grid on;

xlabel('Tiempo (s)');
ylabel('Amplitud (mV)');

title([ ...
    'ECG FILTRADO - Study ID: ' study_id ...
    ' - Derivación: ' nombres{derivacion}]);

% ------------------------------------------------------------
% Escala estándar de ECG
% 25 mm/s  -> 1 mm = 0.04 s
% 10 mm/mV -> 1 mm = 0.1 mV
% ------------------------------------------------------------

ax = gca;

daspect(ax,[1 2.5 1]);

ax.XGrid = 'on';
ax.YGrid = 'on';

xlim([tiempo(1) tiempo(end)]);

ymin = min(ecg(:,derivacion));
ymax = max(ecg(:,derivacion));

margen = 0.1 * (ymax-ymin);

ylim([ymin-margen ymax+margen]);

% ------------------------------------------------------------
% 9. Información
% ------------------------------------------------------------

fprintf('\n');
fprintf('====================================================\n');
fprintf('        ECG FILTRADO CARGADO CORRECTAMENTE\n');
fprintf('====================================================\n');

fprintf('Study ID            : %s\n',study_id);
fprintf('Derivación          : %s\n',nombres{derivacion});
fprintf('Frecuencia muestreo : %.2f Hz\n',fs);
fprintf('Muestras            : %d\n',size(ecg,1));
fprintf('Duración            : %.2f segundos\n', ...
    size(ecg,1)/fs);

fprintf('Fuente              : filtered_files\n');

fprintf('====================================================\n');
