%% crear_grupo_FA_ACV.m
% Mueve a un grupo aparte los ECG previos tanto al ACV como a la FA.
% Correr despues de seleccionar_ECG_previos_al_evento.m y corregir_por_grupo.m
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
RUTA_PREVIOS    = fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_previos_ACV_FA.csv');

CARPETA_SENALES = ['C:\Users\Fatim\Desktop\Facultad\Tesis\Se' char(241) 'ales_filtradas_FIR501'];
CARPETA_ACV     = fullfile(CARPETA_SENALES, 'ACV');   % <- ajustar si tu carpeta se llama distinto
CARPETA_FA      = fullfile(CARPETA_SENALES, 'FA');    % <- ajustar si tu carpeta se llama distinto
NOMBRE_GRUPO    = 'FA,ACV';
CARPETA_NUEVA   = fullfile(CARPETA_SENALES, NOMBRE_GRUPO);

SIMULAR = false;   % true: solo muestra. false: mueve
%% =============================================================

if ~isfolder(CARPETA_SENALES), error('No existe la carpeta: %s', CARPETA_SENALES); end
if ~isfolder(CARPETA_ACV),     error('No existe la carpeta: %s', CARPETA_ACV); end
if ~isfolder(CARPETA_FA),      error('No existe la carpeta: %s', CARPETA_FA); end
if ~isfile(RUTA_PREVIOS),      error('No existe el archivo: %s', RUTA_PREVIOS); end

%% 1) ECG previos a ambos eventos, comprobando las fechas
prev = readtable(RUTA_PREVIOS);
if ~isdatetime(prev.ecg_time), prev.ecg_time = datetime(prev.ecg_time); end
if ~isdatetime(prev.t_evento), prev.t_evento = datetime(prev.t_evento); end

a = prev(strcmp(prev.grupo, 'ACV'), {'study_id','subject_id','ecg_time','t_evento'});
f = prev(strcmp(prev.grupo, 'FA'),  {'study_id','t_evento'});
a.Properties.VariableNames{'t_evento'} = 't_ACV';
f.Properties.VariableNames{'t_evento'} = 't_FA';
comp = innerjoin(a, f, 'Keys', 'study_id');

ok = comp.ecg_time < comp.t_ACV & comp.ecg_time < comp.t_FA;
fprintf('ECG en ambas listas de previos: %d\n', height(comp));
fprintf('Comprobados como previos a ACV y a FA: %d\n', sum(ok));
if any(~ok), warning('%d no son previos a ambos eventos: no se mueven', sum(~ok)); end
comp = comp(ok, :);
ids  = comp.study_id;

comp.FA_antes_que_ACV = comp.t_FA < comp.t_ACV;
fprintf('   FA antes que el ACV: %d | ACV antes que la FA: %d\n', ...
        sum(comp.FA_antes_que_ACV), sum(~comp.FA_antes_que_ACV));
fprintf('   pacientes: %d\n\n', numel(unique(comp.subject_id)));

%% 2) mover los archivos
[nA, faltA] = mover(CARPETA_ACV, ids, CARPETA_NUEVA, SIMULAR, 'ACV');
[nF, faltF] = mover(CARPETA_FA,  ids, fullfile(CARPETA_NUEVA, 'copia_desde_FA'), SIMULAR, 'FA');

fprintf('\nDesde ACV: %d archivos (%d study_id sin archivo)\n', nA, numel(faltA));
fprintf('Desde FA:  %d archivos (%d study_id sin archivo)\n', nF, numel(faltF));
if SIMULAR
    fprintf('\nSimulacion: no se movio nada. Poner SIMULAR = false para moverlos.\n');
end

%% 3) tabla de grupos finales
if ~SIMULAR
    g = prev(:, {'grupo','subject_id','study_id','ecg_time','t_evento','dias_al_evento'});
    g = g(~(ismember(g.study_id, ids) & strcmp(g.grupo, 'FA')), :);   % una fila por ECG compartido
    g.grupo(ismember(g.study_id, ids)) = {NOMBRE_GRUPO};
    writetable(g,    fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_grupos_finales.csv'));
    writetable(comp, fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_FA_ACV.csv'));

    fprintf('\nECG por grupo final:\n');
    disp(groupcounts(g, 'grupo'));

    % pacientes del grupo FA,ACV que tienen otros ECG en los grupos ACV o FA
    pacFA_ACV = unique(comp.subject_id);
    otros = g(ismember(g.subject_id, pacFA_ACV) & ~strcmp(g.grupo, NOMBRE_GRUPO), :);
    fprintf('Pacientes de %s con otros ECG en ACV o FA: %d (%d ECG)\n', NOMBRE_GRUPO, ...
            numel(unique(otros.subject_id)), height(otros));
end

%% ======================= FUNCIONES =======================
function [n, faltan] = mover(base, ids, destino, simular, nombre)
    arch = dir(fullfile(base, '**', '*.mat'));
    arch = arch(~contains({arch.folder}, 'posteriores_al_evento'));
    if isempty(arch)
        warning('No hay archivos .mat en %s', base);
        n = 0; faltan = ids; return;
    end
    sid = str2double(erase({arch.name}, '.mat'));
    sel = find(ismember(sid, ids));
    faltan = setdiff(ids, sid(sel));
    n = numel(sel);
    if ~simular && ~isfolder(destino), mkdir(destino); end
    for k = 1:n
        src = fullfile(arch(sel(k)).folder, arch(sel(k)).name);
        if simular
            if k <= 3, fprintf('  [%s] moveria: %s\n', nombre, src); end
        else
            movefile(src, fullfile(destino, arch(sel(k)).name));
        end
    end
end
