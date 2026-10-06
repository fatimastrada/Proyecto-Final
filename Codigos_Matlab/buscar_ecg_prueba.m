clc;
clear;

URL = 'http://localhost:8001';

% ============================================================
% OBTENER INFORMACIÓN DE FILTERING
% ============================================================

respuesta = webread([URL '/filtros']);

estudios = respuesta.estudios;


% ============================================================
% CATEGORÍAS QUE QUEREMOS
% ============================================================

categorias = {
    '60 Hz notch Baseline filter'
    '<not specified>'
    '50 Hz notch Baseline filter'
    'Baseline filter'
};


nombres_categorias = {
    '60 Hz + Baseline'
    'Sin especificar'
    '50 Hz + Baseline'
    'Baseline'
};


cantidad_deseada = 10;


% ============================================================
% BUSCAR ECG
% ============================================================

fprintf('\n');
fprintf('===============================================================\n');
fprintf('             ECG DE PRUEBA ENCONTRADOS\n');
fprintf('===============================================================\n');


for c = 1:length(categorias)

    contador = 0;

    fprintf('\n');
    fprintf('--- %s ---\n', nombres_categorias{c});


    for k = 1:length(estudios)

        filtro = char(estudios(k).filtering);
        id = char(estudios(k).study_id);


        if strcmp(filtro, categorias{c})

            contador = contador + 1;

            fprintf('%2d - %s\n', contador, id);


            if contador >= cantidad_deseada
                break;
            end

        end

    end

end


fprintf('\n');
fprintf('===============================================================\n');