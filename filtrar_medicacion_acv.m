% FILTRAR_MEDICACION_ACV
% 1) Deja en Señales_acv solo los study_id de study_id_ACV_sinusal_limpios.
%    Los demás se MUEVEN (no se borran) a Señales_acv_descartadas_medicacion.
% 2) Exporta study_ids_conservar_FA.txt (desde ecg_solo_sinus_rhythm_limpios)
%    para subirlo al cluster con WinSCP y usarlo con filtrar_medicacion_fa.py.
%
% Uso: primero correr con EJECUTAR = false (solo muestra lo que haría).
%      Revisar el resumen y, si está bien, cambiar a EJECUTAR = true.

clear; clc;
EJECUTAR = true;   % <-- false = simulación, true = mueve los archivos

dirExcel   = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\Medicación_ecg';
dirACV     = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_acv';
dirDescart = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_acv_descartadas_medicacion';

xlsACV = buscarExcel(dirExcel, 'study_id_ACV_sinusal_limpios');
xlsFA  = buscarExcel(dirExcel, 'ecg_solo_sinus_rhythm_limpios');

idsACV = leerStudyIds(xlsACV);
idsFA  = leerStudyIds(xlsFA);
fprintf('study_id a conservar -> ACV: %d | FA: %d\n', numel(idsACV), numel(idsFA));

% ---- Lista para el cluster (FA) ----
txtFA = fullfile(dirExcel, 'study_ids_conservar_FA.txt');
fid = fopen(txtFA, 'w'); fprintf(fid, '%s\n', idsFA); fclose(fid);
fprintf('Lista FA exportada en: %s\n\n', txtFA);

% ---- Señales ACV locales ----
archivos = dir(fullfile(dirACV, '**', '*'));
archivos = archivos(~[archivos.isdir]);

nConserv = 0; nMover = 0; sinId = {}; idsVistos = strings(0);
for k = 1:numel(archivos)
    rutaAbs = fullfile(archivos(k).folder, archivos(k).name);
    sid = extraerStudyId(rutaAbs);
    if sid == ""
        sinId{end+1} = rutaAbs; %#ok<SAGROW>
        continue
    end
    idsVistos(end+1) = sid; %#ok<SAGROW>
    if ismember(sid, idsACV)
        nConserv = nConserv + 1;
    else
        nMover = nMover + 1;
        rel = erase(rutaAbs, [dirACV filesep]);
        destino = fullfile(dirDescart, rel);
        if EJECUTAR
            if ~exist(fileparts(destino), 'dir'), mkdir(fileparts(destino)); end
            movefile(rutaAbs, destino);
        elseif nMover <= 10
            fprintf('  [simulación] movería: %s\n', rel);
        end
    end
end

idsVistos = unique(idsVistos);
faltan = setdiff(idsACV, idsVistos);

fprintf('\n===== RESUMEN ACV (%s) =====\n', ternario(EJECUTAR,'EJECUTADO','SIMULACIÓN'));
fprintf('Archivos que se conservan:   %d\n', nConserv);
fprintf('Archivos %s:  %d\n', ternario(EJECUTAR,'movidos','que se moverían'), nMover);
fprintf('Señales (study_id) distintas encontradas en la carpeta: %d\n', numel(idsVistos));
fprintf('study_id de la lista que NO están en la carpeta: %d\n', numel(faltan));
if ~isempty(faltan), disp(faltan(1:min(10,end))'); end
fprintf('Archivos sin study_id reconocible (no se tocan): %d\n', numel(sinId));
if ~isempty(sinId), disp(sinId(1:min(10,end))'); end
if EJECUTAR, eliminarCarpetasVacias(dirACV); end

% ================= funciones =================
function ruta = buscarExcel(carpeta, nombre)
    c = [dir(fullfile(carpeta, [nombre '*.xlsx'])); dir(fullfile(carpeta, [nombre '*.xls'])); dir(fullfile(carpeta, [nombre '*.csv']))];
    if isempty(c), error('No encontré %s en %s', nombre, carpeta); end
    ruta = fullfile(c(1).folder, c(1).name);
end

function ids = leerStudyIds(ruta)
    T = readtable(ruta, 'VariableNamingRule', 'preserve');
    col = find(contains(lower(T.Properties.VariableNames), 'study_id'), 1);
    if isempty(col)
        error('El archivo %s no tiene una columna "study_id". Columnas: %s', ruta, strjoin(T.Properties.VariableNames, ', '));
    end
    v = T{:, col};
    if isnumeric(v), v = v(~isnan(v)); ids = string(compose('%d', round(v)));
    else, ids = strtrim(string(v)); ids = ids(ids ~= ""); ids = erase(ids, 's'); end
    ids = unique(ids);
end

function sid = extraerStudyId(ruta)
    % En MIMIC-IV-ECG: .../pXXXX/pXXXXXXXX/sYYYYYYYY/YYYYYYYY.hea
    % Prioridad: número de 8 dígitos en el nombre del archivo; si no, carpeta sYYYYYYYY.
    [carp, nom] = fileparts(ruta);
    t = regexp(nom, '(?<!\d)(\d{8})(?!\d)', 'tokens', 'once');
    if ~isempty(t), sid = string(t{1}); return, end
    t = regexp(carp, '[\\/]s(\d{8})(?=[\\/]|$)', 'tokens');
    if ~isempty(t), sid = string(t{end}{1}); else, sid = ""; end
end

function eliminarCarpetasVacias(raiz)
    d = dir(fullfile(raiz, '**'));
    d = d([d.isdir] & ~ismember({d.name}, {'.','..'}));
    [~, ord] = sort(cellfun(@length, fullfile({d.folder}, {d.name})), 'descend');
    for k = ord
        p = fullfile(d(k).folder, d(k).name);
        c = dir(p); if numel(c) <= 2, rmdir(p); end
    end
end

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end