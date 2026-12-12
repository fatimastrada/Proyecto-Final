%% GENERAR LA DESCARGA DE ECG SIN ONDA P (validacion de la precision)
% ==========================================================
% En el cluster solo estan los ECG de la seleccion (af_results/files), no
% toda MIMIC-IV-ECG. Este script:
%   1) elige en machine_measurements.csv (en la PC) N_ECG ECG donde el
%      equipo NO informa onda P (p_onset y p_end = 29999, tipico de FA)
%   2) escribe descargar_sin_p.sh: los comandos wget para bajarlos de
%      PhysioNet (MIMIC-IV-ECG es de acceso abierto) directamente a
%      af_results/validacion_sin_p en el cluster. Cada ECG pesa ~120 KB
%      (40 ECG = ~5 MB). La seleccion de af_results/files NO se toca.
%   3) guarda la lista elegida en ids_sin_p.txt (para documentarla)
%
% Despues, en el cluster:
%     bash descargar_sin_p.sh
% y levantar servidor_ecg_5.py (busca tambien en validacion_sin_p).
%
% Opcional: ARCHIVO_SUBJECTS restringe la eleccion a ciertos pacientes
% (por ejemplo, los del estudio). Dejar '' para no filtrar.
% ==========================================================

clear; clc;

CARPETA          = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
MACHINE_FILE     = fullfile(CARPETA, 'machine_measurements.csv');
ARCHIVO_SUBJECTS = '';      % ej.: fullfile(CARPETA, 'pacientes_filtrados_subject_id.csv')
N_ECG            = 40;
SEMILLA          = 2;       % 1 = los 30 sin P ya usados | 2 = registros NUEVOS para validar

DESTINO_CLUSTER  = '/home/fstrada/physionet.org/codig/af_results/validacion_sin_p';
BASE_URL         = 'https://physionet.org/files/mimic-iv-ecg/1.0/files';

if SEMILLA == 1
    SALIDA_IDS = fullfile(CARPETA, 'ids_sin_p.txt');
    SALIDA_SH  = fullfile(CARPETA, 'descargar_sin_p.sh');
else
    SALIDA_IDS = fullfile(CARPETA, sprintf('ids_sin_p_%d.txt', SEMILLA));
    SALIDA_SH  = fullfile(CARPETA, sprintf('descargar_sin_p_%d.sh', SEMILLA));
end
% study_id ya elegidos antes (no se repiten)
YA_USADOS = fullfile(CARPETA, 'ids_sin_p.txt');

opts = detectImportOptions(MACHINE_FILE);
opts.SelectedVariableNames = {'subject_id','study_id','rr_interval','p_onset','p_end'};
opts = setvartype(opts, {'subject_id','study_id','rr_interval','p_onset','p_end'}, 'double');
mm = readtable(MACHINE_FILE, opts);

sin_p = mm.p_onset >= 29999 & mm.p_end >= 29999 & ...
        mm.rr_interval > 0 & mm.rr_interval < 29999;
fprintf('ECG sin P en machine_measurements: %d\n', nnz(sin_p));

if ~isempty(ARCHIVO_SUBJECTS)
    s = readtable(ARCHIVO_SUBJECTS);
    c = find(strcmpi(s.Properties.VariableNames, 'subject_id'), 1);
    if isempty(c), c = 1; end
    subj = s{:, c};
    if iscell(subj), subj = str2double(subj); end
    sin_p = sin_p & ismember(mm.subject_id, subj);
    fprintf('... de los pacientes de %s: %d\n', ARCHIVO_SUBJECTS, nnz(sin_p));
end

if SEMILLA ~= 1 && exist(YA_USADOS, 'file')
    usados = readmatrix(YA_USADOS);
    sin_p  = sin_p & ~ismember(mm.study_id, usados);
    fprintf('Excluidos los ya usados (%s): quedan %d candidatos\n', YA_USADOS, nnz(sin_p));
end

idx = find(sin_p);
rng(SEMILLA);
idx = idx(randperm(numel(idx), min(N_ECG, numel(idx))));

% Lista
fid = fopen(SALIDA_IDS, 'w');
fprintf(fid, '%d\n', mm.study_id(idx));
fclose(fid);

% Script de descarga (fin de linea Unix)
fid = fopen(SALIDA_SH, 'w');
fprintf(fid, '#!/bin/bash\n');
fprintf(fid, '# Descarga %d ECG sin onda P de MIMIC-IV-ECG para validar la precision\n', numel(idx));
fprintf(fid, 'DEST="%s"\nmkdir -p "$DEST"\ncd "$DEST" || exit 1\n', DESTINO_CLUSTER);
for k = idx(:)'
    subj = sprintf('%d', mm.subject_id(k));
    stud = sprintf('%d', mm.study_id(k));
    ruta = sprintf('%s/p%s/p%s/s%s/%s', BASE_URL, subj(1:4), subj, stud, stud);
    fprintf(fid, 'wget -q -nc %s.hea %s.dat || echo "fallo %s"\n', ruta, ruta, stud);
end
fprintf(fid, 'echo "ECG sin P en $DEST: $(ls "$DEST"/*.hea 2>/dev/null | wc -l)"\n');
fclose(fid);

fprintf('Guardados:\n  %s (%d study_id)\n  %s\n', SALIDA_IDS, numel(idx), SALIDA_SH);
[~, nom_sh, ext_sh] = fileparts(SALIDA_SH);
fprintf('Copiar %s%s al cluster y correr: bash %s%s\n', nom_sh, ext_sh, nom_sh, ext_sh);