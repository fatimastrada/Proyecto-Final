%% cv_score_P.m
% Validacion cruzada (5 grupos de prueba rotativos) para comparar MEJORAS del
% score usando SOLO las particiones de ajuste y validacion. La particion de
% prueba no se toca.
%
% En cada ronda el score se arma DE CERO (seleccion de variables, pesos y
% puntos, y punto de corte) con 4 de los 5 grupos y se evalua en el quinto,
% que no participo. Los 5 grupos se arman por paciente y por grupo clinico.
%
% Variantes comparadas (para FA y para ACV, siempre contra "Sin evento"):
%   P            onda P (variables por categorias, duracion del script)
%   P_confiable  igual, sin los ECG con delineacion de baja confianza
%   Clinico      edad, sexo, comorbilidades previas al ECG e internaciones previas
%   Clinico+P    clinico + onda P
%   P+ECG        onda P + otras mediciones del mismo ECG (frecuencia, QRS, QTc, ejes)
%   P_hasta_3_anios  onda P, solo casos con ECG hasta 3 anios antes del evento
% Al final: ACV CON FA. Entre los pacientes que tuvieron ACV, la onda P
% identifica a los que tambien tuvieron FA (grupo FA,ACV)?  La FA es una via
% de entrada al ACV cardioembolico.
%
% Entradas: caracteristicas_onda_P_v8_*.csv y Conjunto_final\comorbilidades_por_ecg.csv
%           (correr antes comorbilidades_previas.m)
% Salida:   Score_onda_P\cv_resultados.csv y cv_estabilidad_variables.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_COM   = fullfile(DIR_TESIS, 'Conjunto_final', 'comorbilidades_por_ecg.csv');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
RUTA_ORT   = fullfile(DIR_TESIS, 'Conjunto_final', 'ortogonal_por_ecg.csv');   % morfologia_ortogonal.m
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
K          = 5;        % cantidad de grupos de prueba rotativos
SEMILLA    = 11;
P_ENTRADA  = 0.05;
VARIANTES  = {'P', 'P_confiable', 'Clinico', 'Clinico+P', ...
              'P_con_internacion', 'Clinico_con_internacion', 'Clinico+P_con_internacion', ...
              'P+ECG', 'P_hasta_3_anios', 'P+ECG_hasta_3_anios', ...
              'P+ort', 'P+ECG+ort', 'P+ECG+ort_hasta_3_anios'};
% Las variantes se arman sumando bloques: P (onda P), ECG (resto del ECG),
% ort (morfologia ortogonal), Clinico. "_hasta_3_anios": solo casos con el ECG
% hasta 3 anios antes del evento (los sin evento se usan todos).
% *_con_internacion: solo ECG de pacientes con al menos una internacion previa,
% para que todos tengan la misma oportunidad de tener diagnosticos registrados
% (control del sesgo de deteccion).
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
[~, k] = max([a.bytes]);   % el mas grande (no el de la corrida de prueba)
T = readtable(fullfile(a(k).folder, a(k).name), 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', a(k).name, height(T));
Cm = readtable(RUTA_COM, 'TextType', 'string');
comorb = setdiff(Cm.Properties.VariableNames, {'study_id','subject_id','grupo','particion'}, 'stable');
[esta, pos] = ismember(T.study_id, Cm.study_id);
for c = comorb, T.(c{1}) = nan(height(T), 1); T.(c{1})(esta) = Cm.(c{1})(pos(esta)); end

% otras mediciones del equipo en el mismo ECG
o = detectImportOptions(RUTA_MM);
cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis','t_axis'}, o.VariableNames, 'stable');
o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | (abs(x) > 5000)) = NaN; mm.(c{1}) = x; end
[esta, pos] = ismember(T.study_id, mm.study_id);
for c = cm(2:end), T.(['ecg_' c{1}]) = nan(height(T),1); T.(['ecg_' c{1}])(esta) = mm.(c{1})(pos(esta)); end

% morfologia ortogonal (si ya se corrio morfologia_ortogonal.m)
if isfile(RUTA_ORT)
    O = readtable(RUTA_ORT);
    [esta, pos] = ismember(T.study_id, O.study_id);
    for c = {'ort_tipo','ort_frac_Y_bif','ort_frac_Z_bif'}
        T.(c{1}) = nan(height(T),1); T.(c{1})(esta) = O.(c{1})(pos(esta));
    end
else
    fprintf('No existe %s: se omiten las variantes con morfologia ortogonal.\n', RUTA_ORT);
    VARIANTES = VARIANTES(~contains(VARIANTES, 'ort'));
end
if isfile(RUTA_ORT), fprintf('Morfologia ortogonal: %s\n', RUTA_ORT); end

T = T(T.fecha_inconsistente ~= 1 & T.P_detectada == 1 & ismember(T.particion, ["ajuste","validacion"]), :);
[~, ~, ip] = unique(T.subject_id); nE = accumarray(ip, 1); T.peso = 1 ./ nE(ip);
fprintf('ECG de ajuste + validacion: %d (%d pacientes)\n', height(T), numel(unique(T.subject_id)));

% grupos rotativos: por paciente, dentro de cada grupo clinico
rng(SEMILLA);
[pac, ~, ip] = unique(T.subject_id);
gpac = strings(numel(pac), 1);
for i = 1:numel(pac), gpac(i) = T.grupo(find(ip == i, 1)); end
fold_pac = zeros(numel(pac), 1);
for g = unique(gpac)'
    ii = find(gpac == g); ii = ii(randperm(numel(ii)));
    fold_pac(ii) = mod(0:numel(ii)-1, K)' + 1;
end
T.fold = fold_pac(ip);

EVENTOS = struct('nombre', {'FA', 'ACV'}, 'positivos', {["FA", "FA,ACV"], ["ACV", "FA,ACV"]});
res = {}; estab = {};
for e = 1:numel(EVENTOS)
    ev = EVENTOS(e);
    D = T(ismember(T.grupo, [ev.positivos, "Sin evento"]), :);
    D.y = double(ismember(D.grupo, ev.positivos));
    fprintf('\n################  %s: %d ECG (%d con %s, %d sin evento)  ################\n', ...
        ev.nombre, height(D), sum(D.y), ev.nombre, sum(D.y == 0));
    for v = 1:numel(VARIANTES)
        var = VARIANTES{v};
        Dv = D; base = var;
        if strcmp(var, 'P_confiable'), Dv = D(D.delin_baja_conf ~= 1, :); end
        if endsWith(var, '_hasta_3_anios')
            Dv = D(D.y == 0 | D.dias_al_evento <= 1095, :); base = erase(var, '_hasta_3_anios');
        end
        if endsWith(var, '_con_internacion')
            Dv = D(D.n_internaciones_previas >= 1, :); base = erase(var, '_con_internacion');
        end
        [X, nombres] = matriz(Dv, base);
        auc = nan(K, 1); conf = zeros(1, 4); elegidas = zeros(1, numel(nombres));
        for f = 1:K
            tr = Dv.fold ~= f; te = Dv.fold == f;
            [sel, b] = eliminacion_atras(X(tr,:), Dv.y(tr), Dv.peso(tr), P_ENTRADA);
            if isempty(sel), continue, end
            elegidas(sel) = elegidas(sel) + 1;
            pts = max(1, round(b(2:end) / min(b(2:end))));
            corte = youden(X(tr, sel) * pts, Dv.y(tr));
            s = X(te, sel) * pts; y = Dv.y(te);
            auc(f) = auc_simple(s, y);
            conf = conf + [sum(s >= corte & y == 1), sum(s >= corte & y == 0), ...
                           sum(s < corte & y == 1),  sum(s < corte & y == 0)];
        end
        VP = conf(1); FP = conf(2); FN = conf(3); VN = conf(4);
        fprintf('%-26s n=%5d AUC %.3f +- %.3f (rondas %.3f a %.3f) | VP %d FP %d FN %d VN %d | sens %.1f%% espec %.1f%% prec %.1f%%\n', ...
            var, height(Dv), mean(auc,'omitnan'), std(auc,'omitnan'), min(auc), max(auc), VP, FP, FN, VN, ...
            100*VP/(VP+FN), 100*VN/(VN+FP), 100*VP/max(VP+FP,1));
        res(end+1, :) = {ev.nombre, var, mean(auc,'omitnan'), std(auc,'omitnan'), min(auc), max(auc), ...
                         VP, FP, FN, VN, 100*VP/(VP+FN), 100*VN/(VN+FP), 100*VP/max(VP+FP,1)}; %#ok<SAGROW>
        for j = find(elegidas > 0)
            estab(end+1, :) = {ev.nombre, var, nombres{j}, elegidas(j)}; %#ok<SAGROW>
        end
    end
    fprintf('(cada ronda arma el score de cero con 4/5 de los pacientes y lo evalua en el 1/5 restante;\n');
    fprintf(' VP, FP, FN y VN suman los 5 grupos de prueba, con el corte elegido en cada ronda)\n');
end
%% ---------------- ACV con FA ----------------
D = T(ismember(T.grupo, ["ACV", "FA,ACV"]), :);
D.y = double(D.grupo == "FA,ACV");
fprintf('\n################  ACV CON FA: entre los pacientes con ACV (%d ECG), FA,ACV = %d ECG de %d pacientes  ################\n', ...
        height(D), sum(D.y), numel(unique(D.subject_id(D.y == 1))));
sub = {'todos los FA,ACV', true(height(D),1); ...
       'FA,ACV con la FA ANTES del ACV', D.y == 0 | D.FA_antes_que_ACV == 1};
for q = 1:size(sub, 1)
    Dv = D(sub{q,2}, :);
    for vv = {'P', 'P+ECG'}
        [X, nombres] = matriz(Dv, vv{1});
        auc = nan(K,1); elegidas = zeros(1, numel(nombres));
        for f = 1:K
            tr = Dv.fold ~= f; te = Dv.fold == f;
            [sel, b] = eliminacion_atras(X(tr,:), Dv.y(tr), Dv.peso(tr), P_ENTRADA);
            if isempty(sel) || ~any(Dv.y(te) == 1), continue, end
            elegidas(sel) = elegidas(sel) + 1;
            pts = max(1, round(b(2:end) / min(b(2:end))));
            auc(f) = auc_simple(X(te, sel) * pts, Dv.y(te));
        end
        fprintf('%-32s %-6s AUC %.3f +- %.3f | variables en >= 4 rondas: %s\n', sub{q,1}, vv{1}, ...
            mean(auc,'omitnan'), std(auc,'omitnan'), strjoin(nombres(elegidas >= K-1), ', '));
        res(end+1, :) = {'ACV con FA', [sub{q,1} ' | ' vv{1}], mean(auc,'omitnan'), std(auc,'omitnan'), ...
                         min(auc), max(auc), NaN, NaN, NaN, NaN, NaN, NaN, NaN}; %#ok<SAGROW>
    end
end

R = cell2table(res, 'VariableNames', {'evento','variante','AUC_media','AUC_DE','AUC_min','AUC_max', ...
    'VP','FP','FN','VN','sensibilidad_pct','especificidad_pct','precision_pct'});
writetable(R, fullfile(DIR_SALIDA, 'cv_resultados.csv'));
E = cell2table(estab, 'VariableNames', {'evento','variante','variable','rondas_en_que_quedo'});
writetable(E, fullfile(DIR_SALIDA, 'cv_estabilidad_variables.csv'));
fprintf('\nVariables que quedaron en las %d rondas (estabilidad):\n', K);
disp(E(E.rondas_en_que_quedo == K, :));
fprintf('Guardado en %s\n', DIR_SALIDA);


%% ======================= FUNCIONES =======================
function [X, nombres] = matriz(T, variante)
% Suma los bloques de variables que forman la variante (separados por '+').
    if strcmp(variante, 'P_confiable'), variante = 'P'; end
    X = zeros(height(T), 0); nombres = {};
    for bl = strsplit(variante, '+')
        switch bl{1}
            case 'P',       [Xb, nb] = vars_P(T);
            case 'ECG',     [Xb, nb] = vars_ECG(T);
            case 'ort',     [Xb, nb] = vars_ort(T);
            case 'Clinico', [Xb, nb] = vars_clinicas(T);
            otherwise, error('Bloque desconocido: %s', bl{1});
        end
        X = [X Xb]; nombres = [nombres nb]; %#ok<AGROW>
    end
end

function [X, nombres] = vars_ort(T)
% Morfologia ortogonal de la P (referencia: tipo 1)
    v = {
      'ort_tipo2', T.ort_tipo == 2;      'ort_tipo3', T.ort_tipo == 3
      'ort_atipica', T.ort_tipo == 0;    'ort_Y_bifasica', T.ort_frac_Y_bif >= 0.5 };
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function [X, nombres] = vars_P(T)
% Onda P por categorias (igual que score_onda_P.m, duracion del script)
    dur = T.dur_P_ms; PR = T.PR_ms; bif = T.bifasica_inferiores;
    vI = T.volt_I_mV; ptf = T.PTFV1_uVms; eje = T.eje_P_calc; dis = T.dispersion_ms;
    v = {
      'dur_hasta_90', dur <= 90;          'dur_91_100', dur > 90 & dur <= 100
      'dur_121_140', dur > 120 & dur <= 140; 'dur_mas_140', dur > 140
      'bifasica_inferiores', bif == 1;    'PR_menor_120', PR < 120
      'PR_mayor_200', PR > 200;           'voltI_menor_005', vI < 0.05
      'voltI_005_010', vI >= 0.05 & vI < 0.10
      'PTFV1_2000_4000', ptf > 2000 & ptf <= 4000; 'PTFV1_4000_6000', ptf > 4000 & ptf <= 6000
      'PTFV1_mas_6000', ptf > 6000;       'DTNPV1', T.DTNPV1 == 1
      'eje_menor_0', eje < 0;             'eje_mayor_75', eje > 75 | T.BIA_avanzado == 1
      'disp_40_60', dis >= 40 & dis < 60; 'disp_60_o_mas', dis >= 60
      'PWPT_II_prolongado', T.PWPT_II_prolongado == 1; 'P_mellada', T.P_mellada == 1
      'ESV_presente', T.ESV_presente == 1 };
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function [X, nombres] = vars_ECG(T)
% Otras mediciones del mismo ECG (machine_measurements)
    FC  = 60000 ./ T.ecg_rr_interval;
    QRS = T.ecg_qrs_end - T.ecg_qrs_onset;
    QTc = (T.ecg_t_end - T.ecg_qrs_onset) ./ sqrt(T.ecg_rr_interval / 1000);   % Bazett
    eq  = T.ecg_qrs_axis;
    v = {
      'FC_menor_60', FC < 60;            'FC_mayor_100', FC > 100
      'QRS_120_o_mas', QRS >= 120;       'QRS_100_119', QRS >= 100 & QRS < 120
      'QTc_mayor_460', QTc > 460;        'eje_QRS_izquierdo', eq < -30
      'eje_QRS_derecho', eq > 90 };
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function [X, nombres] = vars_clinicas(T)
    ed = T.edad_ecg;
    v = {
      'edad_65_74', ed >= 65 & ed < 75;   'edad_75_o_mas', ed >= 75
      'sexo_masculino', T.gender == "M";  'internacion_previa', T.n_internaciones_previas >= 1
      'hipertension', T.hipertension == 1; 'diabetes', T.diabetes == 1
      'insuf_cardiaca', T.insuf_cardiaca == 1; 'cardiopatia_isquemica', T.cardiopatia_isquemica == 1
      'valvulopatia', T.valvulopatia == 1; 'EPOC', T.EPOC == 1
      'enf_renal_cronica', T.enf_renal_cronica == 1; 'obesidad', T.obesidad == 1
      'hipertiroidismo', T.hipertiroidismo == 1; 'apnea_suenio', T.apnea_suenio == 1
      'enf_vascular_perif', T.enf_vascular_perif == 1 };
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function [b, se, pv] = logit(X, y, w)
    Xc = [ones(size(X,1),1) X]; b = zeros(size(Xc,2),1);
    for it = 1:100
        p = 1 ./ (1 + exp(-Xc*b)); W = w .* p .* (1 - p);
        db = (Xc' * (W .* Xc) + 1e-8*eye(size(Xc,2))) \ (Xc' * (w .* (y - p)));
        b = b + db; if max(abs(db)) < 1e-8, break, end
    end
    p = 1 ./ (1 + exp(-Xc*b)); W = w .* p .* (1 - p);
    se = sqrt(diag(inv(Xc' * (W .* Xc)))); pv = erfc(abs(b ./ se) / sqrt(2));
end

function [sel, b] = eliminacion_atras(X, y, w, p_max)
    sel = find(std(X) > 0 & sum(X) >= 5); b = [];
    while ~isempty(sel)
        [b, ~, pv] = logit(X(:, sel), y, w);
        malo = pv(2:end) .* (b(2:end) > 0) + 2 * (b(2:end) <= 0);
        [peor, j] = max(malo);
        if peor < p_max, return, end
        sel(j) = [];
    end
    b = [];
end

function a = auc_simple(s, y)
    v = unique(s);
    np = arrayfun(@(t) sum(s == t & y == 1), v); nn = arrayfun(@(t) sum(s == t & y == 0), v);
    a = sum(np .* (cumsum(nn) - nn + nn/2)) / (sum(np) * sum(nn));
end

function c = youden(s, y)
    J = -Inf; c = min(s);
    for t = unique(s)'
        j = mean(s(y == 1) >= t) + mean(s(y == 0) < t) - 1;
        if j > J, J = j; c = t; end
    end
end