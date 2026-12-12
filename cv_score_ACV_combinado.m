%% cv_score_ACV_combinado.m
% Predictor COMBINADO de ACV: datos clinicos (comorbilidades previas al ECG)
% + onda P y resto del ECG + riesgo de FA (calculado con el score de FA).
% Pregunta: cuanto agrega el ECG (onda P y riesgo de FA) a lo que ya
% predicen los datos clinicos?
%
% Validacion cruzada de 5 grupos (por paciente, dentro de cada grupo), SOLO
% con las particiones de ajuste y validacion. La particion de prueba NO se usa.
% En cada ronda todo se arma de cero con 4/5 de los pacientes:
%   1) el score de FA (onda P + ECG, FA y FA,ACV contra sin evento),
%   2) el riesgo de FA de cada ECG = ese score; se codifica como
%      riesgo_FA_alto     (>= corte de Youden del score de FA)
%      riesgo_FA_muy_alto (>= percentil 90 del score en los sin evento)
%   3) el score de ACV de cada variante (regresion logistica ponderada,
%      eliminacion hacia atras, puntos), evaluado en el 1/5 restante.
%
% Variantes (ACV y FA,ACV contra sin evento):
%   CHA2DS2VASc     puntaje publicado, SIN ajustar (comparacion). Sin la "S"
%                   de ACV previo, porque el ACV es el evento a predecir.
%   Clinico         edad, sexo, comorbilidades e internacion previa
%   FA              solo el riesgo de FA (score de FA aplicado al ACV)
%   P+ECG           onda P + resto del ECG
%   Clinico+FA, Clinico+P+ECG, Clinico+P+ECG+FA, P+ECG+FA
%   *_con_internacion: solo pacientes con >= 1 internacion previa al ECG
%                   (todos con la misma oportunidad de tener diagnosticos
%                   registrados: control del sesgo de deteccion).
%
% Entradas: caracteristicas_onda_P_v8_*.csv, Conjunto_final\comorbilidades_por_ecg.csv,
%           Excel\machine_measurements.csv
% Salida:   Score_onda_P\cv_ACV_combinado.csv y cv_ACV_combinado_puntos.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_COM   = fullfile(DIR_TESIS, 'Conjunto_final', 'comorbilidades_por_ecg.csv');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
K          = 5;
SEMILLA    = 11;        % la misma que cv_score_P.m: mismos grupos rotativos
P_ENTRADA  = 0.05;
BASES      = {'CHA2DS2VASc', 'Clinico', 'FA', 'P+ECG', 'Clinico+FA', 'Clinico+P+ECG', ...
              'P+ECG+FA', 'Clinico+P+ECG+FA'};
VARIANTES  = [BASES, strcat(BASES, '_con_internacion')];
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
[~, k] = max([a.bytes]);
T = readtable(fullfile(a(k).folder, a(k).name), 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', a(k).name, height(T));
Cm = readtable(RUTA_COM, 'TextType', 'string');
comorb = setdiff(Cm.Properties.VariableNames, {'study_id','subject_id','grupo','particion'}, 'stable');
[esta, pos] = ismember(T.study_id, Cm.study_id);
for c = comorb, T.(c{1}) = nan(height(T), 1); T.(c{1})(esta) = Cm.(c{1})(pos(esta)); end

o = detectImportOptions(RUTA_MM);
cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis'}, o.VariableNames, 'stable');
o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | (abs(x) > 5000)) = NaN; mm.(c{1}) = x; end
[esta, pos] = ismember(T.study_id, mm.study_id);
for c = cm(2:end), T.(['ecg_' c{1}]) = nan(height(T),1); T.(['ecg_' c{1}])(esta) = mm.(c{1})(pos(esta)); end

T = T(T.fecha_inconsistente ~= 1 & T.P_detectada == 1 & ismember(T.particion, ["ajuste","validacion"]), :);
[~, ~, ip] = unique(T.subject_id); nE = accumarray(ip, 1); T.peso = 1 ./ nE(ip);
fprintf('ECG de ajuste + validacion: %d (%d pacientes)\n', height(T), numel(unique(T.subject_id)));

% grupos rotativos: identicos a cv_score_P.m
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

% datos del score de FA (FA y FA,ACV contra sin evento) y del de ACV
F = T(ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);  F.y = double(F.grupo ~= "Sin evento");
D = T(ismember(T.grupo, ["ACV", "FA,ACV", "Sin evento"]), :); D.y = double(D.grupo ~= "Sin evento");
[XF, nomF] = matriz(F, 'P+ECG');
[XFd, ~]   = matriz(D, 'P+ECG');      % mismas variables, en los ECG del score de ACV
D.cha2ds2vasc = cha2ds2vasc(D);
fprintf('ACV: %d ECG (%d con ACV, %d sin evento)\n', height(D), sum(D.y), sum(D.y == 0));

% riesgo de FA de cada ECG del score de ACV, por ronda (sin usar el 1/5 evaluado)
riesgoFA = nan(height(D), 2, K);
for f = 1:K
    tr = F.fold ~= f;
    [sel, b] = eliminacion_atras(XF(tr,:), F.y(tr), F.peso(tr), P_ENTRADA);
    pts = max(1, round(b(2:end) / min(b(2:end))));
    sF = XF(tr, sel) * pts; corte = youden(sF, F.y(tr));
    p90 = cuantil(sF(F.y(tr) == 0), 0.90);
    sD = XFd(:, sel) * pts;
    riesgoFA(:, :, f) = [sD >= corte, sD >= max(p90, corte + 1)];
end

res = {};
for v = 1:numel(VARIANTES)
    var = VARIANTES{v}; base = erase(var, '_con_internacion');
    m = true(height(D), 1);
    if endsWith(var, '_con_internacion'), m = D.n_internaciones_previas >= 1; end
    Dv = D(m, :); rv = riesgoFA(m, :, :);
    auc = nan(K, 1); conf = zeros(1, 4);
    for f = 1:K
        tr = Dv.fold ~= f; te = Dv.fold == f;
        if strcmp(base, 'CHA2DS2VASc')               % puntaje fijo, sin ajuste
            s_tr = Dv.cha2ds2vasc(tr); s = Dv.cha2ds2vasc(te);
        else
            [X, ~] = matriz_ronda(Dv, base, rv(:, :, f));
            [sel, b] = eliminacion_atras(X(tr,:), Dv.y(tr), Dv.peso(tr), P_ENTRADA);
            if isempty(sel), continue, end
            pts = max(1, round(b(2:end) / min(b(2:end))));
            s_tr = X(tr, sel) * pts; s = X(te, sel) * pts;
        end
        corte = youden(s_tr, Dv.y(tr)); y = Dv.y(te);
        auc(f) = auc_simple(s, y);
        conf = conf + [sum(s >= corte & y == 1), sum(s >= corte & y == 0), ...
                       sum(s < corte & y == 1),  sum(s < corte & y == 0)];
    end
    VP = conf(1); FP = conf(2); FN = conf(3); VN = conf(4);
    fprintf('%-34s n=%5d AUC %.3f +- %.3f | VP %4d FP %4d FN %4d VN %4d | sens %5.1f%% espec %5.1f%% prec %5.1f%%\n', ...
        var, height(Dv), mean(auc,'omitnan'), std(auc,'omitnan'), VP, FP, FN, VN, ...
        100*VP/(VP+FN), 100*VN/(VN+FP), 100*VP/max(VP+FP,1));
    res(end+1, :) = {var, height(Dv), mean(auc,'omitnan'), std(auc,'omitnan'), min(auc), max(auc), ...
                     VP, FP, FN, VN, 100*VP/(VP+FN), 100*VN/(VN+FP), 100*VP/max(VP+FP,1)}; %#ok<SAGROW>
end
R = cell2table(res, 'VariableNames', {'variante','n_ECG','AUC_media','AUC_DE','AUC_min','AUC_max', ...
    'VP','FP','FN','VN','sensibilidad_pct','especificidad_pct','precision_pct'});
writetable(R, fullfile(DIR_SALIDA, 'cv_ACV_combinado.csv'));
fprintf('(validacion cruzada de %d grupos; VP..VN suman los %d grupos evaluados, con el corte de Youden de cada ronda)\n', K, K);

%% ---------- puntos de las variantes completas, ajustadas con TODOS los ECG de ajuste + validacion ----------
[sel, b] = eliminacion_atras(XF, F.y, F.peso, P_ENTRADA);
pts = max(1, round(b(2:end) / min(b(2:end)))); sF = XF(:, sel) * pts;
corte = youden(sF, F.y); p90 = cuantil(sF(F.y == 0), 0.90);
sD = XFd(:, sel) * pts; rTodo = [sD >= corte, sD >= max(p90, corte + 1)];
fprintf('\nScore de FA usado para el riesgo de FA: corte %d puntos (riesgo alto), %d puntos (muy alto)\n', ...
        corte, max(p90, corte + 1));
P = {};
for var = {'Clinico_con_internacion', 'Clinico+P+ECG+FA_con_internacion', 'Clinico+FA_con_internacion'}
    base = erase(var{1}, '_con_internacion'); m = D.n_internaciones_previas >= 1;
    [X, nombres] = matriz_ronda(D(m,:), base, rTodo(m, :));
    [sel, b, pv] = eliminacion_atras(X, D.y(m), D.peso(m), P_ENTRADA);
    if isempty(sel), continue, end
    pts = max(1, round(b(2:end) / min(b(2:end))));
    fprintf('\n--- %s ---\n', var{1});
    for j = 1:numel(sel)
        fprintf('  %-26s coef %+.3f  OR %5.2f  p %.4f  -> %d puntos\n', nombres{sel(j)}, b(j+1), exp(b(j+1)), pv(j+1), pts(j));
        P(end+1, :) = {var{1}, nombres{sel(j)}, b(j+1), exp(b(j+1)), pv(j+1), pts(j)}; %#ok<SAGROW>
    end
end
writetable(cell2table(P, 'VariableNames', {'variante','variable','coef','OR','p','puntos'}), ...
           fullfile(DIR_SALIDA, 'cv_ACV_combinado_puntos.csv'));
fprintf('\nGuardado en %s\n', DIR_SALIDA);


%% ======================= FUNCIONES =======================
function [X, nombres] = matriz_ronda(T, variante, riesgo)
% Bloques fijos + bloque FA (riesgo de FA de esta ronda)
    X = zeros(height(T), 0); nombres = {};
    for bl = strsplit(variante, '+')
        switch bl{1}
            case 'FA'
                Xb = double(riesgo); nb = {'riesgo_FA_alto', 'riesgo_FA_muy_alto'};
            case 'ECG', continue     % se agrega junto con P
            otherwise
                if strcmp(bl{1}, 'P') && contains(variante, 'ECG'), [Xb, nb] = matriz(T, 'P+ECG');
                else, [Xb, nb] = matriz(T, bl{1}); end
        end
        X = [X Xb]; nombres = [nombres nb]; %#ok<AGROW>
    end
end

function [X, nombres] = matriz(T, variante)
    X = zeros(height(T), 0); nombres = {};
    for bl = strsplit(variante, '+')
        switch bl{1}
            case 'P',       [Xb, nb] = vars_P(T);
            case 'ECG',     [Xb, nb] = vars_ECG(T);
            case 'Clinico', [Xb, nb] = vars_clinicas(T);
            otherwise, error('Bloque desconocido: %s', bl{1});
        end
        X = [X Xb]; nombres = [nombres nb]; %#ok<AGROW>
    end
end

function s = cha2ds2vasc(T)
% CHA2DS2-VASc sin el antecedente de ACV/AIT (es el evento a predecir)
    ed = T.edad_ecg;
    s = double(T.insuf_cardiaca == 1) + double(T.hipertension == 1) + 2*double(ed >= 75) + ...
        double(T.diabetes == 1) + double(T.cardiopatia_isquemica == 1 | T.enf_vascular_perif == 1) + ...
        double(ed >= 65 & ed < 75) + double(T.gender == "F");
end

function [X, nombres] = vars_P(T)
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
    FC  = 60000 ./ T.ecg_rr_interval;
    QRS = T.ecg_qrs_end - T.ecg_qrs_onset;
    QTc = (T.ecg_t_end - T.ecg_qrs_onset) ./ sqrt(T.ecg_rr_interval / 1000);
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

function q = cuantil(x, p)
    x = sort(x(~isnan(x))); if isempty(x), q = Inf; return, end
    q = x(max(1, ceil(p * numel(x))));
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

function [sel, b, pv] = eliminacion_atras(X, y, w, p_max)
    sel = find(std(X) > 0 & sum(X) >= 5); b = []; pv = [];
    while ~isempty(sel)
        [b, ~, pv] = logit(X(:, sel), y, w);
        malo = pv(2:end) .* (b(2:end) > 0) + 2 * (b(2:end) <= 0);
        [peor, j] = max(malo);
        if peor < p_max, return, end
        sel(j) = [];
    end
    b = []; pv = [];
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