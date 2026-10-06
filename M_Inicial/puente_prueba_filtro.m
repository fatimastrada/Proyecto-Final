clc;
clear;

URL = 'http://localhost:8001';

respuesta = webread([URL '/filtros']);

estudios = respuesta.estudios;

id_60 = '';
id_none = '';
id_50 = '';
id_baseline = '';

for k = 1:length(estudios)

    id = estudios(k).study_id;
    filtro = estudios(k).filtering;

    if isempty(id_60) && strcmp(filtro, ...
            '60 Hz notch Baseline filter')

        id_60 = id;

    elseif isempty(id_none) && strcmp(filtro, ...
            '<not specified>')

        id_none = id;

    elseif isempty(id_50) && strcmp(filtro, ...
            '50 Hz notch Baseline filter')

        id_50 = id;

    elseif isempty(id_baseline) && strcmp(filtro, ...
            'Baseline filter')

        id_baseline = id;

    end

end

fprintf('\n===============================================\n');
fprintf('           ECG DE PRUEBA\n');
fprintf('===============================================\n');

fprintf('60 Hz notch + Baseline : %s\n', id_60);
fprintf('<not specified>        : %s\n', id_none);
fprintf('50 Hz notch + Baseline : %s\n', id_50);
fprintf('Baseline                : %s\n', id_baseline);

fprintf('===============================================\n');
