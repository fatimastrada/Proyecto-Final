%% exportar_datos_red.m
% Exporta los datos del clasificador de FA para entrenar la RED NEURONAL en Python
% (red_FA.py), con EXACTAMENTE los mismos ECG, variables y rondas de validacion
% cruzada que clasificador_svm_FA.m, para que la comparacion sea justa.
%
% Genera en Score_onda_P:
%   datos_red_desarrollo<SUF>.mat   (ajuste + validacion, con la ronda de cada ECG)
%   datos_red_prueba_nueva<SUF>.mat (prueba nueva, para la evaluacion final)
% Cada archivo tiene:
%   X        n x p  variables numericas (onda P, ECG, cocientes, resumen de la forma), NaN = falta
%   nombres  1 x p  nombres de las variables
%   W        n x 12 x 90  latido mediano de 12 derivaciones (R-400 a R+500 ms, cada 10 ms, mV)
%   y        1 = FA (FA o FA,ACV), 0 = sin evento
%   subject_id, study_id, fold (1..5; 0 en la prueba), es_FA_ACV, dias_al_evento
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');

HORIZONTE_DIAS  = 1095;   % igual que el clasificador (1095 = 3 anios)
SOLO_CONFIABLES = false;
K = 5; SEMILLA = 11;      % mismas rondas que clasificador_svm_FA.m
ALTA_RESOLUCION = true;  % true: usa forma_P_hr_*.mat (extraer_forma_P.m con PASO_MS = 4)

VARS_P   = {'dur_P_ms', 'PR_ms', 'volt_I_mV', 'amp_II_mV', 'area_II_msmV', 'PWPT_II_ms', ...
            'PWPT_V1_ms', 'PTFV1_uVms', 'prof_terminal_V1_mV', 'dur_terminal_V1_ms', ...
            'eje_P_calc', 'dispersion_ms', 'n_ESV', 'equipo_dur_P_ms'};
VARS_BIN = {'bifasica_inferiores', 'P_mellada', 'BIA_avanzado', 'DTNPV1'};
%% =============================================================

SUF = '';
if HORIZONTE_DIAS ~= 1095, SUF = sprintf('_h%d', HORIZONTE_DIAS); end
if SOLO_CONFIABLES, SUF = [SUF '_conf']; end
if ALTA_RESOLUCION, SUF = [SUF '_hr']; PRE = 'hr_'; else, PRE = ''; end

for conj = ["desarrollo", "prueba_nueva"]
    [T, y] = cargar_conjunto(DIR_CAR, conj, HORIZONTE_DIAS, SOLO_CONFIABLES);
    [X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, true, RUTA_MM);
    [X, nombres] = agregar_cocientes(X, nombres, esBin);
    if conj == "desarrollo", etiq = [PRE 'original']; else, etiq = [PRE 'prueba_nueva']; end
    [Wf, Rf, nomRf] = cargar_forma(DIR_CAR, etiq, T.study_id);
    usar = ~strcmp(nomRf, 'n_latidos');
    X = [X Rf(:, usar)]; nombres = [nombres nomRf(usar)]; %#ok<AGROW>
    W = single(reshape(Wf, height(T), 12, []));          % n x 12 x puntos (90 a 10 ms; 225 a 4 ms)

    if conj == "desarrollo"
        % ---- mismas rondas que clasificador_svm_FA.m ----
        rng(SEMILLA);
        pacs = unique(T.subject_id); grp = zeros(numel(pacs), 1);
        for c = [0 1]
            pc = unique(T.subject_id(y == c)); pc = pc(~ismember(pc, pacs(grp > 0)));
            pc = pc(randperm(numel(pc)));
            [~, ia] = ismember(pc, pacs); grp(ia) = mod(0:numel(pc)-1, K)' + 1;
        end
        [~, ia] = ismember(T.subject_id, pacs); fold = grp(ia);
    else
        fold = zeros(height(T), 1);
    end

    subject_id = double(T.subject_id); study_id = double(T.study_id);
    es_FA_ACV = double(T.grupo == "FA,ACV"); dias_al_evento = double(T.dias_al_evento);
    arch = fullfile(DIR_SALIDA, sprintf('datos_red_%s%s.mat', conj, SUF));
    save(arch, 'X', 'nombres', 'W', 'y', 'subject_id', 'study_id', 'fold', 'es_FA_ACV', 'dias_al_evento', '-v7');
    fprintf('%-13s %5d ECG (%d con FA) | %d variables | forma %d x %d | sin forma: %d ECG\n  -> %s\n', ...
            conj, height(T), sum(y), numel(nombres), size(W,2), size(W,3), sum(all(isnan(Wf), 2)), arch);
    if conj == "desarrollo"
        fprintf('  ECG por ronda: %s\n', mat2str(accumarray(fold, 1)'));
    end
end


%% ======================= funciones =======================
function [T, y] = cargar_conjunto(dirCar, conj, horizonte, confiables)
    a = dir(fullfile(dirCar, 'caracteristicas_onda_P_v8_*.csv'));
    if conj == "prueba_nueva", a = a(contains({a.name}, 'prueba_nueva'));
    else, a = a(~contains({a.name}, 'prueba_nueva')); end
    [~, ka] = max([a.bytes]); T = readtable(fullfile(a(ka).folder, a(ka).name), 'TextType', 'string');
    if conj == "desarrollo", T = T(ismember(T.particion, ["ajuste", "validacion"]), :); end
    if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
    T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
    y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
    if isfinite(horizonte)
        q = ~(y == 1 & T.dias_al_evento > horizonte); T = T(q, :); y = y(q);
    end
    if confiables && ismember('delin_baja_conf', T.Properties.VariableNames)
        q = T.delin_baja_conf ~= 1; T = T(q, :); y = y(q);
    end
end

function [X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, USAR_ECG, RUTA_MM)
    nombres = {}; X = []; esBin = [];
    for v = [VARS_P VARS_BIN]
        if ~ismember(v{1}, T.Properties.VariableNames)
            fprintf('  (aviso: no esta la columna %s, se omite)\n', v{1}); continue
        end
        X = [X double(T.(v{1}))]; nombres{end+1} = v{1}; esBin(end+1) = ismember(v{1}, VARS_BIN); %#ok<AGROW>
    end
    if USAR_ECG
        o = detectImportOptions(RUTA_MM);
        cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis'}, o.VariableNames, 'stable');
        o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
        mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
        for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | abs(x) > 5000) = NaN; mm.(c{1}) = x; end
        [esta, pos] = ismember(T.study_id, mm.study_id);
        g = @(c) subsasgn(nan(height(T),1), substruct('()', {esta}), mm.(c)(pos(esta)));
        rr = g('rr_interval'); on = g('qrs_onset'); en = g('qrs_end'); te = g('t_end'); ax = g('qrs_axis');
        X = [X, 60000 ./ rr, en - on, (te - on) ./ sqrt(rr / 1000), ax];
        nombres = [nombres {'FC_lpm', 'QRS_ms', 'QTc_ms', 'eje_QRS'}]; esBin = [esBin 0 0 0 0];
    end
    esBin = logical(esBin);
end

function [X, nombres] = agregar_cocientes(X, nombres, ~)
    jd = find(strcmp(nombres, 'dur_P_ms'));
    for v = {'volt_I_mV', 'amp_II_mV'}
        jv = find(strcmp(nombres, v{1}));
        if isempty(jd) || isempty(jv), continue, end
        r = X(:, jd) ./ max(X(:, jv), 0.01);
        r(isnan(X(:, jd)) | isnan(X(:, jv)) | X(:, jv) <= 0) = NaN;
        X = [X r]; nombres{end+1} = ['dur_sobre_' v{1}]; %#ok<AGROW>
    end
end

function [W, R, nomR] = cargar_forma(dirCar, etiqueta, sid)
% Latido completo (Wl) y mediciones resumen, ordenados segun sid (NaN si falta).
    a = dir(fullfile(dirCar, sprintf('forma_P_%s*.mat', etiqueta)));
    if isempty(a), error('No encontre forma_P_%s*.mat', etiqueta); end
    S = []; Wa = []; Ra = [];
    for k = 1:numel(a)
        q = load(fullfile(a(k).folder, a(k).name), 'study_id', 'Wl', 'Rm', 'nomR');
        S = [S; q.study_id]; Wa = [Wa; reshape(double(q.Wl), size(q.Wl,1), [])]; Ra = [Ra; q.Rm]; %#ok<AGROW>
        nomR = q.nomR;
    end
    [esta, pos] = ismember(sid, S);
    W = nan(numel(sid), size(Wa,2)); R = nan(numel(sid), size(Ra,2));
    W(esta,:) = Wa(pos(esta),:); R(esta,:) = Ra(pos(esta),:);
end