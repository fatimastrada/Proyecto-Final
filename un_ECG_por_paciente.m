%% un_ECG_por_paciente.m
% Arma la tabla final con un ECG por paciente, cada paciente en un solo grupo,
% una distancia minima al evento y solo entre ECG con senal filtrada disponible.
% Correr despues de crear_grupo_FA_ACV.m
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
RUTA_GRUPOS   = fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_grupos_finales.csv');
RUTA_FA_ACV   = fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_FA_ACV.csv');

CARPETA_SENALES = ['C:\Users\Fatim\Desktop\Facultad\Tesis\Se' char(241) 'ales_filtradas_FIR501'];
ORIGEN = {'ACV',    fullfile(CARPETA_SENALES, 'ACV'); ...
          'FA',     fullfile(CARPETA_SENALES, 'FA'); ...
          'FA,ACV', fullfile(CARPETA_SENALES, 'FA,ACV')};

MIN_DIAS = 365;   % distancia minima entre el ECG y el evento (dias)
RUTA_SALIDA = fullfile(CARPETA_DATOS, 'ECG_previos', ...
                       sprintf('study_id_grupos_finales_1xpac_min%ddias.csv', MIN_DIAS));
%% =============================================================

if ~isfile(RUTA_GRUPOS), error('No existe el archivo: %s', RUTA_GRUPOS); end
if ~isfile(RUTA_FA_ACV), error('No existe el archivo: %s', RUTA_FA_ACV); end
for k = 1:size(ORIGEN, 1)
    if ~isfolder(ORIGEN{k, 2}), error('No existe la carpeta: %s', ORIGEN{k, 2}); end
end

g    = readtable(RUTA_GRUPOS);
comp = readtable(RUTA_FA_ACV);

%% 1) en el grupo FA,ACV, la distancia se mide al PRIMERO de los dos eventos
if ~isdatetime(comp.ecg_time), comp.ecg_time = datetime(comp.ecg_time); end
if ~isdatetime(comp.t_ACV),    comp.t_ACV    = datetime(comp.t_ACV);    end
if ~isdatetime(comp.t_FA),     comp.t_FA     = datetime(comp.t_FA);     end
comp.dias_primer_evento = days(min(comp.t_ACV, comp.t_FA) - comp.ecg_time);

esFA_ACV = strcmp(g.grupo, 'FA,ACV');
[esta, pos] = ismember(g.study_id, comp.study_id);
g.dias_al_evento(esFA_ACV & esta) = comp.dias_primer_evento(pos(esFA_ACV & esta));

%% 2) los pacientes del grupo FA,ACV no se usan en los grupos ACV ni FA
pacFA_ACV = unique(g.subject_id(esFA_ACV));
quitar = ismember(g.subject_id, pacFA_ACV) & ~esFA_ACV;
fprintf('ECG de pacientes FA,ACV quitados de los grupos ACV y FA: %d\n', sum(quitar));
g = g(~quitar, :);

%% 3) solo ECG con senal filtrada en la carpeta de su grupo
g.tiene_archivo = false(height(g), 1);
for k = 1:size(ORIGEN, 1)
    arch = dir(fullfile(ORIGEN{k, 2}, '**', '*.mat'));
    arch = arch(~contains({arch.folder}, 'posteriores_al_evento') & ...
                ~contains({arch.folder}, 'copia_desde_FA') & ...
                ~contains({arch.folder}, 'Seleccion_final'));
    sid = str2double(erase({arch.name}, '.mat'));
    enGrupo = strcmp(g.grupo, ORIGEN{k, 1});
    g.tiene_archivo(enGrupo) = ismember(g.study_id(enGrupo), sid);
    fprintf('%-7s ECG previos: %6d | con senal filtrada: %6d | sin senal: %d\n', ORIGEN{k, 1}, ...
            sum(enGrupo), sum(g.tiene_archivo(enGrupo)), sum(enGrupo & ~g.tiene_archivo));
end
g = g(g.tiene_archivo, :);
g.tiene_archivo = [];

%% 4) tabla de umbrales (para documentar la eleccion)
umbrales = unique([0 7 30 90 180 365 MIN_DIAS]);
fprintf('\nPacientes por grupo segun distancia minima al evento:\n');
fprintf('%10s %8s %8s %8s   %s\n', 'min dias', 'ACV', 'FA', 'FA,ACV', ...
        'mediana dias ACV / FA / FA,ACV');
for u = umbrales
    gu = elegir(g, u);
    fprintf('%10d %8d %8d %8d   %.0f / %.0f / %.0f\n', u, ...
        sum(strcmp(gu.grupo, 'ACV')), sum(strcmp(gu.grupo, 'FA')), sum(strcmp(gu.grupo, 'FA,ACV')), ...
        median(gu.dias_al_evento(strcmp(gu.grupo, 'ACV'))), ...
        median(gu.dias_al_evento(strcmp(gu.grupo, 'FA'))), ...
        median(gu.dias_al_evento(strcmp(gu.grupo, 'FA,ACV'))));
end

%% 5) seleccion final con MIN_DIAS
g1 = elegir(g, MIN_DIAS);
if numel(unique(g1.subject_id)) ~= height(g1)
    warning('Hay pacientes repetidos en la tabla final');
end
writetable(g1, RUTA_SALIDA);

fprintf('\n=== SELECCION FINAL (minimo %d dias) ===\n', MIN_DIAS);
disp(groupcounts(g1, 'grupo'));
fprintf('Dias al evento por grupo (mediana e IQR):\n');
grupos = unique(g1.grupo);
for k = 1:numel(grupos)
    d = g1.dias_al_evento(strcmp(g1.grupo, grupos{k}));
    fprintf('   %-7s %5.0f (%.0f-%.0f)\n', grupos{k}, median(d), prctile(d, 25), prctile(d, 75));
end
fprintf('\nGuardado en: %s\n', RUTA_SALIDA);

%% ======================= FUNCIONES =======================
function out = elegir(g, minDias)
    % de los ECG a minDias o mas del evento, el mas cercano de cada paciente
    out = g(g.dias_al_evento >= minDias, :);
    out = sortrows(out, {'subject_id','dias_al_evento'});
    [~, idx] = unique(out.subject_id, 'first');
    out = out(idx, :);
end