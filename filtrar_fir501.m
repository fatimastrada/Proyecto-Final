%% FILTRAR TODAS LAS SEÑALES CON EL FIR DE 501 COEFICIENTES Y GUARDARLAS
% ==========================================================
%   FA : se descargan del cluster a traves del servidor (puerto 8001),
%        solo los study_id de study_ids_conservar_FA.txt (sin medicacion).
%   ACV: se leen de Señales_acv (.hea + .dat, formato WFDB 16), solo los
%        study_id de study_id_ACV_sinusal_limpios (sin medicacion).
%
% Se filtran las 12 derivaciones con filtrar_ecg (3.a salida = FIR 501) y
% cada registro se guarda en un .mat con:
%   ecg_fir501  (muestras x derivaciones, mV, single)
%   fs, sig_name, study_id, grupo, filtro
%
% Se puede cortar y volver a correr: los registros ya guardados se saltean.
% Los errores quedan en errores_filtrado_<grupo>.csv dentro de cada carpeta.
%
% Requiere filtrar_ecg.m en la misma carpeta (o en el path) y, para FA,
% el servidor servidor_ecg_5.py corriendo.
% ==========================================================

clear; clc;

PROCESAR_FA  = true;
PROCESAR_ACV = true;

URL        = 'http://localhost:8001';
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
LISTA_FA   = fullfile(DIR_TESIS, 'Excel', 'Medicación_ecg', 'study_ids_conservar_FA.txt');
EXCEL_ACV  = fullfile(DIR_TESIS, 'Excel', 'Medicación_ecg', 'study_id_ACV_sinusal_limpios');
DIR_ACV    = fullfile(DIR_TESIS, 'Señales_acv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');

%% ================= FA (cluster) =================
if PROCESAR_FA
    ids = strtrim(string(readlines(LISTA_FA)));
    ids = erase(ids(ids ~= ""), "s");
    procesar_grupo('FA', ids, @(id) leer_servidor(URL, id), fullfile(DIR_SALIDA, 'FA'));
end

%% ================= ACV (PC) =================
if PROCESAR_ACV
    ids_ok = leer_ids_excel(EXCEL_ACV);
    heas = dir(fullfile(DIR_ACV, '**', '*.hea'));
    rutas = string(fullfile({heas.folder}, {heas.name}))';
    [~, nombres] = fileparts(rutas);
    nombres = string(nombres);
    sel = ismember(nombres, ids_ok);
    fprintf('\nACV: %d .hea en la carpeta | %d en la lista sin medicacion\n', numel(rutas), nnz(sel));
    mapa = containers.Map(cellstr(nombres(sel)), cellstr(rutas(sel)));
    procesar_grupo('ACV', nombres(sel), @(id) leer_wfdb(mapa(char(id))), fullfile(DIR_SALIDA, 'ACV'));
end

fprintf('\nListo. Señales filtradas en: %s\n', DIR_SALIDA);


%% ================= funciones =================
function procesar_grupo(grupo, ids, lector, dir_out)
    if ~exist(dir_out, 'dir'), mkdir(dir_out); end
    archivo_err = fullfile(dir_out, sprintf('errores_filtrado_%s.csv', grupo));
    errores = strings(0, 2);
    n = numel(ids); hechos = 0; salteados = 0; t0 = tic;
    seguidos = 0;              % errores consecutivos (servidor caido?)
    MAX_SEGUIDOS = 5;
    fprintf('\n===== %s: %d registros =====\n', grupo, n);
    for k = 1:n
        id = ids(k);
        destino = fullfile(dir_out, id + ".mat");
        if exist(destino, 'file'), salteados = salteados + 1; continue, end
        try
            [ecg, fs, sig_name] = lector(id);
            malos = isnan(ecg);
            ecg(malos) = 0;                          % el filtro no admite NaN
            [~, ~, y501] = filtrar_ecg(ecg, fs, '');
            y501(malos) = NaN;                       % se restituyen los faltantes
            ecg_fir501 = single(y501);
            study_id = char(id); filtro = 'FIR 501 coeficientes (filtrar_ecg)'; %#ok<NASGU>
            save(destino, 'ecg_fir501', 'fs', 'sig_name', 'study_id', 'grupo', 'filtro');
            hechos = hechos + 1;
            seguidos = 0;
        catch ME
            errores(end+1, :) = [id, string(ME.message)]; %#ok<AGROW>
            seguidos = seguidos + 1;
            fprintf('  ERROR en %s: %s\n', id, ME.message);
            if seguidos >= MAX_SEGUIDOS
                guardar_errores(errores, archivo_err);
                error(['%d errores seguidos en %s: probablemente el servidor o la conexion ' ...
                       'con el cluster se cortaron. Revisar y volver a correr (lo ya ' ...
                       'guardado se saltea).'], MAX_SEGUIDOS, grupo);
            end
        end
        if mod(k, 20) == 0 || k == n
            t = toc(t0); resto = t / max(hechos,1) * (n - k);
            fprintf('  %s: %d/%d | nuevos %d | ya estaban %d | errores %d | faltan ~%.0f min\n', ...
                grupo, k, n, hechos, salteados, size(errores,1), resto/60);
        end
    end
    guardar_errores(errores, archivo_err);
    fprintf('%s terminado: %d filtrados ahora, %d ya estaban, %d con error.\n', ...
        grupo, hechos, salteados, size(errores,1));
end

function guardar_errores(errores, archivo_err)
    if isempty(errores), return, end
    writetable(array2table(errores, 'VariableNames', {'Study_ID','Error'}), archivo_err);
    fprintf('  Errores guardados en %s\n', archivo_err);
end

function [ecg, fs, sig_name] = leer_servidor(URL, id)
    r = webread([URL '/ecg?id=' char(id)], weboptions('Timeout', 20));
    ecg = double(r.data); fs = double(r.fs);
    sig_name = cellstr(strtrim(string(r.sig_name)));
end

function [ecg, fs, sig_name] = leer_wfdb(ruta_hea)
% Lector WFDB minimo (formato 16, como MIMIC-IV-ECG). Devuelve mV.
    L = strtrim(readlines(ruta_hea));
    L = L(L ~= "" & ~startsWith(L, "#"));
    cab = split(L(1));
    nsig = str2double(cab(2));
    fs   = str2double(extractBefore(cab(3) + "/", "/"));
    gain = zeros(1,nsig); base = zeros(1,nsig); sig_name = cell(1,nsig);
    for s = 1:nsig
        c = split(L(1+s));
        if ~startsWith(c(2), "16"), error('formato %s no soportado', c(2)); end
        dat = c(1);
        g = c(3);                                   % ej. 200.0(0)/mV o 200/mV
        gtxt = extractBefore(g + "/", "/");
        if contains(gtxt, "(")
            base(s) = str2double(extractBetween(gtxt, "(", ")"));
            gtxt = extractBefore(gtxt, "(");
        else
            base(s) = str2double(c(5));             % adczero
        end
        gain(s) = str2double(gtxt); if gain(s) == 0, gain(s) = 200; end
        if numel(c) >= 9, sig_name{s} = char(strjoin(c(9:end), " ")); else, sig_name{s} = sprintf('ch%d', s); end
    end
    fid = fopen(fullfile(fileparts(ruta_hea), dat), 'r', 'ieee-le');
    if fid < 0, error('no se pudo abrir %s', dat); end
    x = fread(fid, [nsig, Inf], 'int16=>double')'; fclose(fid);
    x(x == -32768) = NaN;                           % valor faltante en WFDB
    ecg = (x - base) ./ gain;
end

function ids = leer_ids_excel(base)
    c = [dir(base + ".xlsx"); dir(base + ".xls"); dir(base + ".csv")];
    if isempty(c), error('No encontre %s(.xlsx/.csv)', base); end
    T = readtable(fullfile(c(1).folder, c(1).name), 'VariableNamingRule', 'preserve');
    col = find(contains(lower(T.Properties.VariableNames), 'study_id'), 1);
    v = T{:, col};
    if isnumeric(v), ids = string(compose('%d', round(v(~isnan(v)))));
    else, ids = erase(strtrim(string(v)), "s"); end
    ids = unique(ids(ids ~= ""));
end