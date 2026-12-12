%% descargar_filtrar_prueba_nueva.m
% Baja y filtra los ECG de la PRUEBA NUEVA (Prueba_nueva\lista_prueba_nueva.csv,
% armada con armar_prueba_nueva.m), igual que descargar_filtrar_controles.m:
%   1) baja el .hea y el .dat de PhysioNet (MIMIC-IV-ECG, acceso abierto)
%   2) lo filtra con el FIR de 501 coeficientes (filtrar_ecg, 3.a salida)
%   3) guarda Señales_filtradas_FIR501\Prueba_nueva\<FA | FA,ACV | Control>\<study_id>.mat
% Al final arma Prueba_nueva\conjunto_prueba_nueva.csv con el MISMO formato que
% conjunto_particiones.csv (columna particion = "prueba_nueva"), listo para
% calcular_caracteristicas_P.m.
%
% Se puede cortar y volver a correr: lo ya filtrado se saltea.
% Requiere filtrar_ecg.m en la misma carpeta o en el path.
clear; clc;

DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
LISTA      = fullfile(DIR_TESIS, 'Prueba_nueva', 'lista_prueba_nueva.csv');
RUTA_PAT   = fullfile(DIR_TESIS, 'Excel', 'patients.csv');
DIR_CRUDOS = fullfile(DIR_TESIS, ['Se' char(241) 'ales_prueba_nueva']);                 % .hea/.dat originales
DIR_FILT   = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501'], 'Prueba_nueva');
ARCH_CONJ  = fullfile(DIR_TESIS, 'Prueba_nueva', 'conjunto_prueba_nueva.csv');
BASE_URL   = 'https://physionet.org/files/mimic-iv-ecg/1.0/';
BORRAR_CRUDOS = false;

if ~exist('filtrar_ecg', 'file')
    error('No encuentro filtrar_ecg.m: pone este script en la misma carpeta o agregala al path.');
end
if ~exist(DIR_CRUDOS, 'dir'), mkdir(DIR_CRUDOS); end

L = readtable(LISTA, 'TextType', 'string');
L.sid  = string(compose('%d', round(L.study_id)));
L.path = strtrim(string(L.path));
[~, iu] = unique(L.sid, 'stable'); L = L(iu, :);
fprintf('ECG de la prueba nueva: %d\n', height(L));
mapa_path = containers.Map(cellstr(L.sid), cellstr(L.path));
opciones  = weboptions('Timeout', 30);
lector = @(id) bajar_y_leer(id, mapa_path(char(id)), BASE_URL, DIR_CRUDOS, opciones, BORRAR_CRUDOS);

carpetas = {"FA", "FA"; "FA,ACV", "FA,ACV"; "Sin evento", "Control"};
for c = 1:size(carpetas, 1)
    ids = L.sid(L.grupo == carpetas{c, 1});
    if isempty(ids), continue, end
    procesar_grupo(char(carpetas{c, 2}), ids, lector, fullfile(DIR_FILT, carpetas{c, 2}));
end

%% ---------------- conjunto con el formato de conjunto_particiones.csv ----------------
L.ruta = strings(height(L), 1);
for c = 1:size(carpetas, 1)
    en = L.grupo == carpetas{c, 1};
    r = fullfile(DIR_FILT, carpetas{c, 2}, L.sid(en) + ".mat");
    r(~isfile(r)) = "";
    L.ruta(en) = r;
end
sinArchivo = L.ruta == "";
fprintf('\nECG sin archivo .mat (error de descarga o filtrado): %d\n', sum(sinArchivo));
L = L(~sinArchivo, :);

pat = readtable(RUTA_PAT);
pat = pat(:, {'subject_id', 'anchor_age', 'anchor_year'});
L = innerjoin(L, pat, 'Keys', 'subject_id');
if ~isdatetime(L.ecg_time), L.ecg_time = datetime(L.ecg_time); end
L.fecha_inconsistente = double(abs(year(L.ecg_time) - L.anchor_year) > 14);
L.FA_antes_que_ACV = nan(height(L), 1);
L.particion = repmat("prueba_nueva", height(L), 1);
cols = {'grupo', 'subject_id', 'study_id', 'ecg_time', 'dias_al_evento', 'edad_ecg', 'gender', ...
        'anchor_age', 'anchor_year', 'fecha_inconsistente', 'FA_antes_que_ACV', 'ruta', 'particion'};
writetable(L(:, cols), ARCH_CONJ);
fprintf('Guardado %s (%d ECG).\n', ARCH_CONJ, height(L));
fprintf(['SIGUIENTE PASO: calcular_caracteristicas_P.m con\n' ...
         '  RUTA_SEL = %s\n  PARTICIONES = {''prueba_nueva''};\n  VERSION = ''v8_prueba_nueva'';\n'], ARCH_CONJ);


%% ================= funciones (iguales a descargar_filtrar_controles.m) =================
function [ecg, fs, sig_name] = bajar_y_leer(id, path, BASE_URL, DIR_CRUDOS, opciones, borrar)
    hea = fullfile(DIR_CRUDOS, [char(id) '.hea']);
    dat = fullfile(DIR_CRUDOS, [char(id) '.dat']);
    if ~(exist(hea, 'file') && exist(dat, 'file'))
        url = [BASE_URL char(path)];
        for intento = 1:3
            try
                websave(hea, [url '.hea'], opciones);
                websave(dat, [url '.dat'], opciones);
                break
            catch ME
                if exist(hea, 'file'), delete(hea); end
                if exist(dat, 'file'), delete(dat); end
                if intento == 3, rethrow(ME); end
                pause(2 * intento);
            end
        end
    end
    [ecg, fs, sig_name] = leer_wfdb(hea);
    if borrar, delete(hea); delete(dat); end
end

function procesar_grupo(grupo, ids, lector, dir_out)
    if ~exist(dir_out, 'dir'), mkdir(dir_out); end
    archivo_err = fullfile(dir_out, sprintf('errores_%s.csv', strrep(grupo, ',', '_')));
    errores = strings(0, 2);
    n = numel(ids); hechos = 0; salteados = 0; t0 = tic;
    seguidos = 0; MAX_SEGUIDOS = 10;
    fprintf('\n===== %s: %d registros =====\n', grupo, n);
    for k = 1:n
        id = ids(k);
        destino = fullfile(dir_out, id + ".mat");
        if exist(destino, 'file'), salteados = salteados + 1; continue, end
        try
            [ecg, fs, sig_name] = lector(id);
            malos = isnan(ecg);
            ecg(malos) = 0;
            [~, ~, y501] = filtrar_ecg(ecg, fs, '');
            y501(malos) = NaN;
            ecg_fir501 = single(y501);
            study_id = char(id); filtro = 'FIR 501 coeficientes (filtrar_ecg)'; %#ok<NASGU>
            save(destino, 'ecg_fir501', 'fs', 'sig_name', 'study_id', 'grupo', 'filtro');
            hechos = hechos + 1;
            seguidos = 0;
        catch ME
            errores(end+1, :) = [id, string(ME.message)]; %#ok<AGROW>
            fprintf('  ERROR en %s: %s\n', id, ME.message);
            seguidos = seguidos + 1;
            if seguidos >= MAX_SEGUIDOS
                writetable(array2table(errores, 'VariableNames', {'Study_ID','Error'}), archivo_err);
                error(['%d errores seguidos: probablemente se corto internet o PhysioNet. ' ...
                       'Volver a correr el script (lo ya hecho se saltea).'], MAX_SEGUIDOS);
            end
        end
        if mod(k, 100) == 0 || k == n
            t = toc(t0); resto = t / max(hechos,1) * (n - k);
            fprintf('  %s: %d/%d | nuevos %d | ya estaban %d | errores %d | faltan ~%.0f min\n', ...
                grupo, k, n, hechos, salteados, size(errores,1), resto/60);
        end
    end
    if ~isempty(errores)
        writetable(array2table(errores, 'VariableNames', {'Study_ID','Error'}), archivo_err);
        fprintf('  Errores guardados en %s\n', archivo_err);
    end
    fprintf('%s terminado: %d filtrados ahora, %d ya estaban, %d con error.\n', ...
        grupo, hechos, salteados, size(errores,1));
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
        g = c(3);
        gtxt = extractBefore(g + "/", "/");
        if contains(gtxt, "(")
            base(s) = str2double(extractBetween(gtxt, "(", ")"));
            gtxt = extractBefore(gtxt, "(");
        else
            base(s) = str2double(c(5));
        end
        gain(s) = str2double(gtxt); if gain(s) == 0, gain(s) = 200; end
        if numel(c) >= 9, sig_name{s} = char(strjoin(c(9:end), " ")); else, sig_name{s} = sprintf('ch%d', s); end
    end
    fid = fopen(fullfile(fileparts(ruta_hea), dat), 'r', 'ieee-le');
    if fid < 0, error('no se pudo abrir %s', dat); end
    x = fread(fid, [nsig, Inf], 'int16=>double')'; fclose(fid);
    x(x == -32768) = NaN;
    ecg = (x - base) ./ gain;
end