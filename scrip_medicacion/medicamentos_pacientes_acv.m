%% MEDICAMENTOS DE LOS PACIENTES CON ACV
% ==========================================================
% Cruza la lista de pacientes con ACV (pacientes_filtrados_subject_id.csv)
% con emar.csv y devuelve, para cada paciente, los medicamentos
% registrados en la columna "medication".
%
% emar.csv de MIMIC-IV es muy grande (decenas de millones de filas),
% por eso se lee POR BLOQUES con un datastore, solo con las columnas
% necesarias. Nunca se carga el archivo completo en memoria.
%
% Salidas (en la misma carpeta de los CSV):
%   medicamentos_pacientes_acv.csv
%       una fila por paciente y medicamento:
%       subject_id | medication | cantidad_registros
%   medicamentos_pacientes_acv_resumen.csv
%       medicamentos ordenados por cantidad de pacientes
% ==========================================================

clear; clc;

%% ==========================================================
% CONFIGURACION
% ==========================================================

CARPETA = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';

ARCHIVO_PACIENTES = fullfile(CARPETA, 'pacientes_filtrados_subject_id.csv');
ARCHIVO_EMAR      = fullfile(CARPETA, 'emar.csv');

ARCHIVO_SALIDA    = fullfile(CARPETA, 'medicamentos_pacientes_acv.csv');
ARCHIVO_RESUMEN   = fullfile(CARPETA, 'medicamentos_pacientes_acv_resumen.csv');

FILAS_POR_BLOQUE  = 2e6;     % bajar a 5e5 si MATLAB se queda sin memoria

%% ==========================================================
% LEER LOS SUBJECT_ID DE LOS PACIENTES CON ACV
% ==========================================================

fprintf('Leyendo pacientes con ACV...\n');

pacientes = readtable(ARCHIVO_PACIENTES, 'VariableNamingRule', 'preserve');

% Columna subject_id (si no existe con ese nombre, se usa la primera)
col = find(strcmpi(pacientes.Properties.VariableNames, 'subject_id'), 1);
if isempty(col)
    col = 1;
    fprintf('No se encontro la columna "subject_id"; se usa "%s".\n', ...
        pacientes.Properties.VariableNames{1});
end

ids_acv = pacientes{:, col};
if iscell(ids_acv) || isstring(ids_acv)
    ids_acv = str2double(string(ids_acv));
end
ids_acv = unique(ids_acv(~isnan(ids_acv)));

fprintf('Pacientes con ACV: %d\n', numel(ids_acv));

%% ==========================================================
% LEER EMAR.CSV POR BLOQUES Y FILTRAR
% ==========================================================

fprintf('\nLeyendo emar.csv por bloques (puede tardar varios minutos)...\n');

ds = tabularTextDatastore(ARCHIVO_EMAR, ...
    'SelectedVariableNames', {'subject_id', 'medication'}, ...
    'ReadSize', FILAS_POR_BLOQUE);

ds.SelectedFormats = {'%f', '%q'};     % subject_id numerico, medication texto

bloques = {};
filas_leidas = 0;
n_bloque = 0;

while hasdata(ds)

    t = read(ds);

    n_bloque = n_bloque + 1;
    filas_leidas = filas_leidas + height(t);

    t = t(ismember(t.subject_id, ids_acv), :);

    if ~isempty(t)
        bloques{end+1} = t; %#ok<SAGROW>
    end

    fprintf('  Bloque %d | filas leidas: %d | filas de pacientes con ACV acumuladas: %d\n', ...
        n_bloque, filas_leidas, sum(cellfun(@height, bloques)));
end

if isempty(bloques)
    error('Ningun paciente de la lista aparece en emar.csv.');
end

emar_acv = vertcat(bloques{:});

%% ==========================================================
% LIMPIEZA Y AGRUPACION POR PACIENTE Y MEDICAMENTO
% ==========================================================

% Quitar registros sin medicamento y normalizar espacios
emar_acv.medication = strtrim(string(emar_acv.medication));
emar_acv = emar_acv(strlength(emar_acv.medication) > 0 & ...
                    ~ismissing(emar_acv.medication), :);

% Una fila por paciente y medicamento, con cantidad de registros
[grupos, subject_id, medication] = findgroups(emar_acv.subject_id, ...
                                              emar_acv.medication);
cantidad_registros = splitapply(@numel, emar_acv.subject_id, grupos);

resultado = table(subject_id, medication, cantidad_registros);
resultado = sortrows(resultado, {'subject_id', 'medication'});

writetable(resultado, ARCHIVO_SALIDA);

%% ==========================================================
% RESUMEN: MEDICAMENTOS MAS FRECUENTES
% ==========================================================

[g2, medicamento] = findgroups(resultado.medication);
cantidad_pacientes = splitapply(@numel, resultado.subject_id, g2);
porcentaje_pacientes = 100 * cantidad_pacientes / numel(unique(resultado.subject_id));

resumen = table(medicamento, cantidad_pacientes, porcentaje_pacientes);
resumen = sortrows(resumen, 'cantidad_pacientes', 'descend');

writetable(resumen, ARCHIVO_RESUMEN);

%% ==========================================================
% INFORMACION FINAL
% ==========================================================

sin_registros = setdiff(ids_acv, resultado.subject_id);

fprintf('\n===============================================\n');
fprintf('RESULTADO\n');
fprintf('===============================================\n');
fprintf('Pacientes con ACV en la lista        : %d\n', numel(ids_acv));
fprintf('Pacientes con medicamentos en emar   : %d\n', numel(unique(resultado.subject_id)));
fprintf('Pacientes sin registros en emar      : %d\n', numel(sin_registros));
fprintf('Medicamentos distintos               : %d\n', height(resumen));
fprintf('Filas paciente-medicamento           : %d\n', height(resultado));

fprintf('\n15 medicamentos mas frecuentes:\n\n');
disp(resumen(1:min(15, height(resumen)), :));

fprintf('Guardado:\n  %s\n  %s\n', ARCHIVO_SALIDA, ARCHIVO_RESUMEN);