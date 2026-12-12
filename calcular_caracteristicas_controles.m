%% calcular_caracteristicas_controles.m
% Calcula, para cada ECG del GRUPO CONTROL, los mismos parametros de la onda P
% que calcular_caracteristicas_P.m calcula para los casos: mismo detector
% (delinear_P con el umbral de 40 ms de parametros_detector), misma
% configuracion (mejora_P_configuracion.mat), mismos umbrales (umbrales_P) y
% misma medicion (medir_registro). Lo unico que cambia es de donde se leen
% las senales y la lista de registros.
%
% Entrada:
%   Controles\lista_controles_final.csv            (seleccionar_controles.m)
%   Senales_filtradas_FIR501\Control\<study_id>.mat (descargar_filtrar_controles.m)
% Salida (en Caracteristicas_onda_P):
%   caracteristicas_onda_P_controles_<VERSION>_<n>.csv
%   errores_controles_<VERSION>_<n>.csv, marcas_onda_P_controles_<VERSION>_<n>.mat
% Al final imprime la comparacion Control vs ACV vs FA vs FA,ACV (casos sin
% fecha inconsistente).
%
% Correr primero con N_PRUEBA = 20 y revisar la salida; despues N_PRUEBA = 0.
% Se puede cortar y volver a correr: retoma desde el checkpoint.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501'], 'Control');
RUTA_LISTA  = fullfile(DIR_TESIS, 'Controles', 'lista_controles_final.csv');
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
RUTA_MM     = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA  = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_CASOS  = fullfile(DIR_SALIDA, 'caracteristicas_onda_P_v6_3066.csv');   % para comparar

N_PRUEBA        = 0;    % cantidad de registros para probar (0 = todos)
MIN_PCT_LATIDOS = 30;    % igual que en los casos
GUARDAR_CADA    = 100;   % checkpoint
VERSION         = 'v6';  % misma version que los casos
%% =============================================================

p = parametros_detector();
U = umbrales_P();
fprintf('Umbral del detector: se excluyen %g ms antes del QRS (debe ser 40, igual que en los casos)\n', ...
        p.excluir_qrs_umbral_ms);

%% ---------------- controles ----------------
if ~isfile(RUTA_LISTA),  error('No existe el archivo: %s', RUTA_LISTA); end
if ~isfile(ARCH_CONFIG), error('No existe el archivo: %s', ARCH_CONFIG); end
if ~isfolder(DIR_SENALES), error('No existe la carpeta: %s', DIR_SENALES); end
for fn = {'delinear_P','medir_registro','segmento','ptf_v1','quitar_linea_base'}
    if exist(fn{1}, 'file') ~= 2
        error('No se encontro %s.m (agregar su carpeta al path).', fn{1});
    end
end
if exist('findpeaks', 'file') ~= 2
    error('Falta findpeaks (Signal Processing Toolbox).');
end
if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
load(ARCH_CONFIG, 'CFG');

sel = readtable(RUTA_LISTA, 'VariableNamingRule', 'preserve');
[~, iu] = unique(sel.study_id, 'stable');
sel = sel(iu, :);
if N_PRUEBA > 0
    rng(1);
    sel = sel(randperm(height(sel), min(height(sel), N_PRUEBA)), :);
    fprintf('MODO PRUEBA: %d registros\n', height(sel));
end
fprintf('Controles a procesar: %d\n', height(sel));

%% ---------------- checkpoint ----------------
ARCH_PARCIAL = fullfile(DIR_SALIDA, sprintf('caracteristicas_controles_parcial_%s_%d.mat', VERSION, height(sel)));
filas = {}; hechos = []; errores = {}; marcas = {};
if isfile(ARCH_PARCIAL)
    load(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');
    fprintf('Se retoma desde el checkpoint: %d registros ya procesados\n', numel(hechos));
end

%% ---------------- procesamiento (igual que en los casos) ----------------
t0 = tic;
for i = 1:height(sel)
    sid = sel.study_id(i);
    if ismember(sid, hechos), continue, end
    ruta = fullfile(DIR_SENALES, sprintf('%d.mat', sid));
    try
        if ~isfile(ruta), error('no existe %s', ruta); end
        S = load(ruta);
        X = double(S.ecg_fir501);
        fs = double(S.fs);
        nombres = strtrim(string(S.sig_name));

        d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);
        f = medir_registro(X, nombres, fs, d, U);
        f.study_id = sid;
        f.subject_id = sel.subject_id(i);
        f.grupo = "Control";
        f.error = "";
        filas{end+1} = f; %#ok<SAGROW>
        marcas{end+1} = struct('study_id', sid, 'R', d.R, 'qrs_on', d.qrs_on, ...
                               'inicio_P', d.inicio_P, 'fin_P', d.fin_P); %#ok<SAGROW>
    catch ME
        errores(end+1, :) = {sid, "Control", string(ME.message)}; %#ok<SAGROW>
        fprintf('  ERROR %d: %s\n', sid, ME.message);
    end
    hechos(end+1) = sid; %#ok<SAGROW>

    if mod(numel(hechos), GUARDAR_CADA) == 0
        save(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');
        el = toc(t0);
        fprintf('%d / %d procesados (%.1f min)\n', numel(hechos), height(sel), el/60);
    end
end
save(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');

%% ---------------- tabla ----------------
T = struct2table([filas{:}]);
primeras = {'study_id','subject_id','grupo'};
T = T(:, [primeras, setdiff(T.Properties.VariableNames, primeras, 'stable')]);

% datos de la seleccion: edad, sexo, seguimiento y caso emparejado
cols = intersect({'study_id','ecg_time','seguimiento_dias','gender','anchor_age', ...
                  'anchor_year','edad_ecg','caso_study_id','caso_grupo','caso_edad'}, ...
                 sel.Properties.VariableNames, 'stable');
T = outerjoin(T, sel(:, cols), 'Keys', 'study_id', 'MergeKeys', true, 'Type', 'left');
if ismember('ecg_time', T.Properties.VariableNames)
    if ~isdatetime(T.ecg_time), T.ecg_time = datetime(T.ecg_time); end
    T.fecha_inconsistente = double(abs(year(T.ecg_time) - T.anchor_year) > 14);
    fprintf('Controles con fecha inconsistente (|anio ECG - anchor_year| > 14): %d\n', ...
            sum(T.fecha_inconsistente));
end

% mediciones del equipo (igual que en los casos)
if isfile(RUTA_MM)
    o = detectImportOptions(RUTA_MM);
    cm = intersect({'study_id','p_axis','rr_interval','p_onset','p_end','qrs_onset'}, ...
                   o.VariableNames, 'stable');
    o.SelectedVariableNames = cm;
    mm = readtable(RUTA_MM, o);
    mm = mm(ismember(mm.study_id, T.study_id), :);
    [~, ia] = unique(mm.study_id); mm = mm(ia, :);
    for c = setdiff(cm, {'study_id'})
        mm.Properties.VariableNames{c{1}} = ['equipo_' c{1}];
    end
    if all(ismember({'equipo_p_onset','equipo_p_end'}, mm.Properties.VariableNames))
        mm.equipo_dur_P_ms = mm.equipo_p_end - mm.equipo_p_onset;
        mm.equipo_dur_P_ms(mm.equipo_p_onset > 5000 | mm.equipo_p_end > 5000) = NaN;
    end
    T = outerjoin(T, mm, 'Keys', 'study_id', 'MergeKeys', true, 'Type', 'left');
end

T = sortrows(T, 'study_id');
ARCH_CSV = fullfile(DIR_SALIDA, sprintf('caracteristicas_onda_P_controles_%s_%d.csv', VERSION, height(sel)));
writetable(T, ARCH_CSV);
if ~isempty(errores)
    E = cell2table(errores, 'VariableNames', {'study_id','grupo','mensaje'});
    writetable(E, fullfile(DIR_SALIDA, sprintf('errores_controles_%s_%d.csv', VERSION, height(sel))));
end
save(fullfile(DIR_SALIDA, sprintf('marcas_onda_P_controles_%s_%d.mat', VERSION, height(sel))), 'marcas');
fprintf('\nControles procesados: %d | errores: %d\nGuardado en: %s\n', ...
        height(T), size(errores, 1), ARCH_CSV);

%% ---------------- comparacion con los casos ----------------
vars = {'pct_latidos_P','dur_P_ms','PR_ms','volt_I_mV','amp_II_mV','area_II_msmV', ...
        'PWPT_II_ms','PTFV1_uVms','prof_terminal_V1_mV','dur_terminal_V1_ms', ...
        'eje_P_calc','dispersion_ms','n_ESV','MVP_puntaje','edad_ecg'};
flags = {'P_detectada','BIA_parcial','BIA_avanzado','P_corta','dur_mayor_130','dur_mayor_140', ...
         'PTFV1_anormal_Morris','PTFV1_anormal_ARIC','PTFV1_prof_dur','DTNPV1','volt_I_bajo', ...
         'PWPT_II_prolongado','area_II_anormal','eje_anormal','dispersion_alta','P_mellada', ...
         'ESV_presente','P_V1_negativa','delin_baja_conf','fecha_inconsistente'};

tablas = {T};  nombresG = {"Control"};
if isfile(RUTA_CASOS)
    C = readtable(RUTA_CASOS);
    if ~ismember('fecha_inconsistente', C.Properties.VariableNames)
        if ~isdatetime(C.ecg_time), C.ecg_time = datetime(C.ecg_time); end
        C.fecha_inconsistente = double(abs(year(C.ecg_time) - C.anchor_year) > 14);
    end
    C = C(C.fecha_inconsistente == 0, :);
    gC = string(C.grupo);
    for g = ["ACV","FA","FA,ACV"]
        tablas{end+1} = C(gC == g, :); nombresG{end+1} = g; %#ok<SAGROW>
    end
else
    fprintf('No encontre %s: solo se muestran los controles.\n', RUTA_CASOS);
end
Tc = T;
if ismember('fecha_inconsistente', Tc.Properties.VariableNames)
    Tc = Tc(Tc.fecha_inconsistente ~= 1, :);
end
tablas{1} = Tc;

fprintf('\n=== CONTROL vs CASOS (sin fecha inconsistente) ===\n');
fprintf('%-22s', 'n');
for g = 1:numel(tablas), fprintf('%-26s', sprintf('%s (%d)', nombresG{g}, height(tablas{g}))); end
fprintf('\n\n%-22s\n', 'Mediana (IQR)');
for v = vars
    fprintf('%-22s', v{1});
    for g = 1:numel(tablas)
        if ~ismember(v{1}, tablas{g}.Properties.VariableNames), fprintf('%-26s', '-'); continue, end
        x = tablas{g}.(v{1});
        fprintf('%-26s', sprintf('%.4g (%.4g-%.4g)', median(x, 'omitnan'), ...
                prctile(x, 25), prctile(x, 75)));
    end
    fprintf('\n');
end
fprintf('\n%-22s\n', 'Porcentaje');
for v = flags
    fprintf('%-22s', v{1});
    for g = 1:numel(tablas)
        if ~ismember(v{1}, tablas{g}.Properties.VariableNames), fprintf('%-26s', '-'); continue, end
        x = tablas{g}.(v{1});
        fprintf('%-26s', sprintf('%.1f %% (n=%d)', 100*mean(x, 'omitnan'), sum(~isnan(x))));
    end
    fprintf('\n');
end