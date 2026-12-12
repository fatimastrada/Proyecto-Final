%% RESUMEN DE DATOS PARA LA TESIS
% Imprime en la consola los numeros de cada etapa (cohortes, medicacion,
% filtrado y configuracion final del detector). No modifica ningun archivo.
% Copiar TODA la salida de la consola y pegarla en el chat.

clear; clc;
DIR_TESIS = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_EXCEL = fullfile(DIR_TESIS, 'Excel');
DIR_MED   = fullfile(DIR_EXCEL, 'Medicación_ecg');
DIR_FIR   = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');

fprintf('MATLAB: %s\n\n', version);

%% 1) Cohortes y medicacion: filas de cada lista
fprintf('===== LISTAS (cantidad de filas) =====\n');
listas = {
    fullfile(DIR_EXCEL, 'pacientes_filtrados_subject_id.csv'), 'Pacientes con ACV (subject_id)'
    fullfile(DIR_EXCEL, 'study_id_ACV_sinusal.csv'),            'ECG sinusales ACV (antes de medicacion)'
    fullfile(DIR_EXCEL, 'ecg_medicacion_por_ecg.csv'),          'ECG ACV evaluados por medicacion'
    fullfile(DIR_MED,   'study_id_ACV_sinusal_limpios'),        'ECG ACV limpios (sin medicacion)'
    fullfile(DIR_MED,   'ecg_solo_sinus_rhythm_limpios'),       'ECG FA limpios (sin medicacion)'
    fullfile(DIR_MED,   'study_ids_conservar_FA.txt'),          'Lista FA enviada al cluster'
    };
for k = 1:size(listas, 1)
    try
        f = buscar(listas{k,1});
        if endsWith(f, '.txt')
            n = nnz(strtrim(readlines(f)) ~= "");
        else
            n = height(readtable(f, 'VariableNamingRule', 'preserve'));
        end
        fprintf('  %-45s %7d   (%s)\n', listas{k,2}, n, f);
    catch ME
        fprintf('  %-45s  no se pudo leer: %s\n', listas{k,2}, ME.message);
    end
end

%% 2) Estado de medicacion de los ECG de ACV
try
    T = readtable(fullfile(DIR_EXCEL, 'ecg_medicacion_por_ecg.csv'), 'VariableNamingRule', 'preserve');
    fprintf('\n===== MEDICACION ACV (Estado) =====\n');
    [g, est] = findgroups(string(T.Estado));
    disp(table(est, splitapply(@numel, g, g), 'VariableNames', {'Estado', 'ECG'}));
    cats = {'Onda_P_conduccion', 'Electrolitos', 'Frecuencia', 'QT'};
    for c = cats
        if ismember(c{1}, T.Properties.VariableNames)
            fprintf('  %-20s %6d ECG\n', c{1}, nnz(logical(T.(c{1}))));
        end
    end
catch ME
    fprintf('\nMedicacion ACV: %s\n', ME.message);
end

%% 3) Señales filtradas con el FIR 501 y errores
fprintf('\n===== SEÑALES FILTRADAS (FIR 501) =====\n');
for gr = {'FA', 'ACV'}
    d = dir(fullfile(DIR_FIR, gr{1}, '*.mat'));
    fe = fullfile(DIR_FIR, gr{1}, ['errores_filtrado_' gr{1} '.csv']);
    ne = 0;
    if isfile(fe), ne = height(readtable(fe)); end
    fprintf('  %-4s %6d .mat filtrados | %4d con error\n', gr{1}, numel(d), ne);
end
d = [dir(fullfile(DIR_TESIS, 'validacion_sin_p', '**', '*.mat')); ...
     dir(fullfile(DIR_TESIS, 'validacion_sin_p', '**', '*.hea'))];
fprintf('  Registros sin onda P (validacion_sin_p): %d archivos\n', numel(d));

%% 4) Configuracion final de la delineacion
fprintf('\n===== CONFIGURACION FINAL (CFG) =====\n');
try
    S = load(fullfile(DIR_FIR, 'evaluacion', 'mejora_P_configuracion.mat'));
    disp(S.CFG);
    otros = setdiff(fieldnames(S), {'CFG'});
    if ~isempty(otros), fprintf('Otras variables en el .mat: %s\n', strjoin(otros, ', ')); end
catch ME
    fprintf('  %s\n', ME.message);
end

%% 5) Registros de ajuste
fprintf('\n===== REGISTROS DE AJUSTE =====\n');
for f = {'registros_ajuste.csv', 'evaluacion_detectores_filtros.csv'}
    r = dir(fullfile(DIR_TESIS, '**', f{1}));
    if isempty(r)
        fprintf('  %s: no encontrado\n', f{1});
    else
        n = height(readtable(fullfile(r(1).folder, r(1).name), 'VariableNamingRule', 'preserve'));
        fprintf('  %s: %d filas (%s)\n', f{1}, n, r(1).folder);
    end
end


function f = buscar(base)
% Acepta la ruta con o sin extension (.csv, .xlsx, .xls, .txt).
    if isfile(base), f = base; return, end
    for e = {'.csv', '.xlsx', '.xls', '.txt'}
        if isfile([base e{1}]), f = [base e{1}]; return, end
    end
    error('no encontrado');
end