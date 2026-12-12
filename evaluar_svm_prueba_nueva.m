%% evaluar_svm_prueba_nueva.m
% Evalua el clasificador SVM de riesgo de FA (modelo congelado por
% clasificador_svm_FA.m) en un conjunto que no se uso para desarrollarlo:
%   CONJUNTO = 'prueba_original' -> particion "prueba" del conjunto original (para elegir variante)
%   CONJUNTO = 'prueba_nueva'    -> prueba nueva (evaluacion final, UNA vez, con la variante elegida)
%
% No reajusta nada: usa la seleccion de variables, la imputacion, la
% estandarizacion, la PCA de la forma, los pesos de la SVM y los UMBRALES que se
% fijaron con la validacion cruzada (ajuste + validacion).
%
% Opcional: comparacion PAREADA con el score de FA en los mismos ECG (SCORE_CSV):
%   AUC de cada uno, diferencia con IC 95 % por bootstrap de pacientes, y
%   sensibilidad / precision en sus cortes prefijados.
%
% Antes de correrlo:
%   1) extraer_forma_P.m con RUTA_SEL de la prueba nueva y ETIQUETA = 'prueba_nueva'
%      (genera Caracteristicas_onda_P\forma_P_prueba_nueva.mat);
%   2) el caracteristicas_onda_P_v8_*prueba_nueva*.csv con las mismas mediciones;
%   3) haber elegido la version final del modelo (VERSION).
clear; clc; close all;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');

VERSION    = 'latido_inf_demog';    % nombre de la variante (sufijo de modelo_svm_FA_<VERSION>.mat)
ARCH_MOD   = fullfile(DIR_SALIDA, ['modelo_svm_FA_' VERSION '.mat']);
CONJUNTO   = 'prueba_nueva';  % 'prueba_nueva' | 'prueba_original' (particion "prueba" del conjunto original,
                              %  que el clasificador nunca vio: sirve para comparar variantes)
ARCH_CAR   = '';          % '' = automatico segun CONJUNTO

EXCLUIR_SOLAPADOS = true; % saca de la prueba los pacientes que esten en ajuste/validacion

% Comparacion con el score de FA (opcional). CSV con una fila por ECG de la prueba nueva.
SCORE_CSV   = fullfile(DIR_SALIDA, 'score_FA_prueba_nueva.csv');   % '' = no comparar (solo se usa con la prueba nueva)
COL_SCORE   = 'score_FA'; % nombre de la columna con el puntaje
CORTE_SCORE = 7;          % corte prefijado del score (ALTO si score >= corte)

PREVALENCIAS = [0.10 0.20];
B       = 1000;           % repeticiones del bootstrap (por paciente)
SEMILLA = 11;
%% =============================================================

if ~isfile(ARCH_MOD), error('No encontre el modelo %s', ARCH_MOD); end
load(ARCH_MOD, 'modelo_svm'); M = modelo_svm; P = M.prep;
latido = isfield(M, 'FORMA_LATIDO') && M.FORMA_LATIDO;
pq     = isfield(M, 'SEGMENTO_PQ') && M.SEGMENTO_PQ;
confi  = isfield(M, 'SOLO_CONFIABLES') && M.SOLO_CONFIABLES;
fprintf('Modelo: %s (guardado %s)\n', ARCH_MOD, string(M.fecha));
fprintf('  nucleo %s | lambda %g | forma: %s | AUC en validacion cruzada: %.3f (ECG), %.3f (paciente)\n', ...
        M.nucleo, M.lambda, ifelse(~M.FORMA_P, "no", ifelse(latido, "latido completo", "solo P")), M.auc_cv, M.auc_cv_pac);
fprintf('  umbrales fijados en la validacion cruzada: ALTO (2 clases) %.3f | BAJO %.3f | ALTO (3 clases) %.3f\n', ...
        M.umbral_alto_2clases, M.umbral_bajo, M.umbral_alto);

% ---------------- datos de la prueba nueva ----------------
esNueva = strcmp(CONJUNTO, 'prueba_nueva');
if isempty(ARCH_CAR)
    a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
    if esNueva, a = a(contains({a.name}, 'prueba_nueva')); else, a = a(~contains({a.name}, 'prueba_nueva')); end
    if isempty(a), error('No encontre el CSV de caracteristicas para %s en %s', CONJUNTO, DIR_CAR); end
    [~, k] = max([a.bytes]); ARCH_CAR = fullfile(a(k).folder, a(k).name);
end
T = readtable(ARCH_CAR, 'TextType', 'string');
if ~esNueva
    T = T(T.particion == "prueba", :);            % solo la particion de prueba original
    ETIQ_FORMA = 'original';
else
    ETIQ_FORMA = 'prueba_nueva';
end
fprintf('\nConjunto de evaluacion: %s | %s (%d ECG)\n', CONJUNTO, ARCH_CAR, height(T));

% mismos filtros que en el entrenamiento
if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
if isfinite(M.HORIZONTE_DIAS)
    lejos = y == 1 & T.dias_al_evento > M.HORIZONTE_DIAS;
    fprintf('Horizonte %d dias: se excluyen %d ECG de casos tomados antes\n', M.HORIZONTE_DIAS, sum(lejos));
    T = T(~lejos, :); y = y(~lejos);
end
if confi && ismember('delin_baja_conf', T.Properties.VariableNames)
    baja = T.delin_baja_conf == 1;
    fprintf('Calidad: se excluyen %d ECG con delineacion de baja confianza\n', sum(baja));
    T = T(~baja, :); y = y(~baja);
end

% control: que no haya pacientes del entrenamiento
a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv')); a = a(~contains({a.name}, 'prueba_nueva'));
if ~isempty(a)
    [~, k] = max([a.bytes]); arch0 = fullfile(a(k).folder, a(k).name);
    o = detectImportOptions(arch0); o.SelectedVariableNames = {'subject_id', 'particion'};
    T0 = readtable(arch0, o);
    pacEnt = unique(T0.subject_id(ismember(string(T0.particion), ["ajuste", "validacion"])));
    sol = ismember(T.subject_id, pacEnt);
    fprintf('Control de independencia: %d pacientes (%d ECG) del conjunto de evaluacion estan en ajuste/validacion\n', ...
            numel(unique(T.subject_id(sol))), sum(sol));
    if any(sol) && EXCLUIR_SOLAPADOS
        T = T(~sol, :); y = y(~sol); fprintf('  -> se excluyen\n');
    end
end

% ---------------- caracteristicas, en el mismo orden que el modelo ----------------
inf  = isfield(M, 'USAR_INFORME') && M.USAR_INFORME;
qrst = isfield(M, 'USAR_QRST') && M.USAR_QRST;
dem  = isfield(M, 'USAR_DEMOG') && M.USAR_DEMOG;
[X0, nom0, esB0] = armar_X(T, M.VARS_P, M.VARS_BIN, M.USAR_ECG, RUTA_MM, pq, inf, qrst);
if M.COCIENTES, [X0, nom0, esB0] = agregar_cocientes(X0, nom0, esB0); end
if dem, [X0, nom0, esB0] = agregar_demog(X0, nom0, esB0, T); end
Wf = [];
if M.FORMA_P
    [Wf, Rf, nomRf] = cargar_forma(DIR_CAR, ETIQ_FORMA, T.study_id, latido);
    usar = ~strcmp(nomRf, 'n_latidos');
    X0 = [X0 Rf(:, usar)]; nom0 = [nom0 nomRf(usar)];
    fprintf('Forma: %d de %d ECG con forma (%.1f %%)\n', sum(~all(isnan(Wf), 2)), height(T), 100*mean(~all(isnan(Wf), 2)));
end
X = nan(height(T), numel(M.nombres));
[esta, pos] = ismember(M.nombres, nom0); X(:, esta) = X0(:, pos(esta));
faltan = M.nombres(P.sel(~esta(P.sel)));
if ~isempty(faltan)
    fprintf('  (aviso: faltan en la prueba variables que usa el modelo, se imputan con la mediana: %s)\n', strjoin(faltan, ', '));
end

% ---------------- salida de la SVM ----------------
Z = transformar(X, P);
if M.FORMA_P, Z = [Z pca_aplicar(Wf, P.pca)]; end
if strcmp(M.nucleo, 'rbf'), Z = rff_aplicar(Z, P.rff); end
s = [Z ones(size(Z,1), 1)] * P.w;

[~, ~, ip] = unique(T.subject_id); nE = accumarray(ip, 1); wPac = 1 ./ nE(ip);
fprintf('\nECG evaluados: %d de %d pacientes | con FA: %d ECG (%d pacientes) | sin evento: %d ECG (%d pacientes)\n', ...
        height(T), max(ip), sum(y == 1), numel(unique(T.subject_id(y == 1))), ...
        sum(y == 0), numel(unique(T.subject_id(y == 0))));

%% ================= RESULTADOS POR ECG =================
fprintf('\n################  %s: RESULTADOS POR ECG  ################\n', upper(CONJUNTO));
rng(SEMILLA);
[aucE, icE] = boot_auc(s, y, T.subject_id, B);
fprintf('AUC: %.3f (IC 95 %% %.3f - %.3f) | en validacion cruzada: %.3f\n', aucE, icE, M.auc_cv);
fprintf('Proporcion de FA en la prueba: %.1f %% de los ECG\n', 100*mean(y));
fprintf('\n2 CLASES (umbral fijado en la validacion cruzada: %.3f)\n', M.umbral_alto_2clases);
resumen(s, y, M.umbral_alto_2clases, 'ECG', PREVALENCIAS);
fprintf('\n3 CLASES (umbrales %.3f | %.3f)\n', M.umbral_bajo, M.umbral_alto);
tres_clases(s, y, M.umbral_bajo, M.umbral_alto, 'ECG');
figura_prueba(s, y, wPac, M.umbral_alto_2clases, aucE, M.auc_cv, [VERSION ', ' CONJUNTO]);

%% ================= RESULTADOS POR PACIENTE =================
fprintf('\n################  %s: RESULTADOS POR PACIENTE (promedio de sus ECG)  ################\n', upper(CONJUNTO));
[up, ~, g] = unique(T.subject_id);
sP = accumarray(g, s, [], @mean); yP = accumarray(g, y, [], @max);
[aucPa, icPa] = boot_auc(sP, yP, up, B);
fprintf('Pacientes: %d (%d con FA, %.1f %%) | AUC: %.3f (IC 95 %% %.3f - %.3f) | en validacion cruzada: %.3f\n', ...
        numel(up), sum(yP), 100*mean(yP), aucPa, icPa, M.auc_cv_pac);
if ~isnan(M.umbral_alto_2clases_pac)
    fprintf('\n2 CLASES (umbral por paciente fijado en la validacion cruzada: %.3f)\n', M.umbral_alto_2clases_pac);
    resumen(sP, yP, M.umbral_alto_2clases_pac, 'pacientes', PREVALENCIAS);
    fprintf('\n3 CLASES (umbrales %.3f | %.3f)\n', M.umbral_bajo_pac, M.umbral_alto_pac);
    tres_clases(sP, yP, M.umbral_bajo_pac, M.umbral_alto_pac, 'pacientes');
end

% predicciones por ECG
clase = repmat("Bajo", height(T), 1); clase(s >= M.umbral_alto_2clases) = "Alto";
clase3 = repmat("Medio", height(T), 1); clase3(s < M.umbral_bajo) = "Bajo"; clase3(s >= M.umbral_alto) = "Alto";
Pred = table(T.study_id, T.subject_id, T.grupo, y, s, clase, clase3, ...
    'VariableNames', {'study_id', 'subject_id', 'grupo', 'FA', 'salida_svm', 'clase_2', 'clase_3'});
writetable(Pred, fullfile(DIR_SALIDA, ['svm_' CONJUNTO '_predicciones_' VERSION '.csv']));

%% ================= COMPARACION CON EL SCORE (mismos ECG) =================
if ~isempty(SCORE_CSV) && esNueva
    fprintf('\n################  COMPARACION PAREADA CON EL SCORE DE FA (mismos ECG)  ################\n');
    Sc = readtable(SCORE_CSV, 'TextType', 'string');
    [esta, pos] = ismember(T.study_id, Sc.study_id);
    sco = nan(height(T), 1); sco(esta) = double(Sc.(COL_SCORE)(pos(esta)));
    ok = ~isnan(sco);
    fprintf('ECG con score y con salida de la SVM: %d de %d\n', sum(ok), height(T));
    rng(SEMILLA);
    [aucC, icC, aucS, icS, dif, icD] = boot_auc(s(ok), y(ok), T.subject_id(ok), B, sco(ok));
    fprintf('AUC clasificador SVM: %.3f (%.3f - %.3f)\n', aucC, icC);
    fprintf('AUC score de FA     : %.3f (%.3f - %.3f)\n', aucS, icS);
    fprintf('Diferencia (SVM - score): %+.3f (IC 95 %% %+.3f a %+.3f)%s\n', dif, icD, ...
            ifelse(icD(1) > 0 || icD(2) < 0, "  -> diferencia significativa", "  -> el IC incluye el 0"));
    fprintf('\nEn sus cortes prefijados:\n');
    fprintf('Score >= %g:\n', CORTE_SCORE); resumen(sco(ok), y(ok), CORTE_SCORE, 'ECG', PREVALENCIAS);
    fprintf('SVM (umbral %.3f):\n', M.umbral_alto_2clases); resumen(s(ok), y(ok), M.umbral_alto_2clases, 'ECG', PREVALENCIAS);
    % descriptivo: precision de la SVM con la misma sensibilidad que el score
    seS = sum(sco(ok) >= CORTE_SCORE & y(ok) == 1) / sum(y(ok) == 1);
    sp = sort(s(ok & y == 1), 'descend'); tIg = sp(max(1, ceil(seS * numel(sp))));
    fprintf('Descriptivo: SVM con la MISMA sensibilidad que el score (%.1f %%):\n', 100*seS);
    resumen(s(ok), y(ok), tIg, 'ECG', PREVALENCIAS);
    fprintf('  (este umbral se elige en la prueba: usar solo como comparacion descriptiva)\n');
end
fprintf('\nListo. Predicciones: %s\n', fullfile(DIR_SALIDA, ['svm_' CONJUNTO '_predicciones_' VERSION '.csv']));


%% ======================= funciones =======================
function r = resumen(s, y, t, unidad, prevs)
    VP = sum(s >= t & y == 1); FP = sum(s >= t & y == 0); FN = sum(s < t & y == 1); VN = sum(s < t & y == 0);
    se = VP / max(VP + FN, 1); es = VN / max(VN + FP, 1); pr = VP / max(VP + FP, 1);
    vpn = VN / max(VN + FN, 1); lr = se / max(1 - es, eps);
    [a1, b1] = ic_prop(VP, VP + FN); [a2, b2] = ic_prop(VP, VP + FP); [a3, b3] = ic_prop(VN, VN + FP);
    fprintf('  VP %d | FP %d | FN %d | VN %d (%s)\n', VP, FP, FN, VN, unidad);
    fprintf('  sensibilidad %.1f %% (%.1f - %.1f) | especificidad %.1f %% (%.1f - %.1f) | precision %.1f %% (%.1f - %.1f)\n', ...
            100*se, 100*a1, 100*b1, 100*es, 100*a3, 100*b3, 100*pr, 100*a2, 100*b2);
    fprintf('  VPN %.1f %% | LR+ %.2f\n', 100*vpn, lr);
    fprintf('  -> de cada 100 %s marcados ALTO, %.0f tienen FA; de cada 100 %s con FA, se detectan %.0f\n', ...
            unidad, 100*pr, unidad, 100*se);
    pp = arrayfun(@(p) se*p / (se*p + (1-es)*(1-p)), prevs);
    fprintf('  precision si la proporcion de FA fuera %s: %s\n', ...
            strjoin(arrayfun(@(p) sprintf('%.0f %%', 100*p), prevs, 'UniformOutput', false), ' / '), ...
            strjoin(arrayfun(@(p) sprintf('%.1f %%', 100*p), pp, 'UniformOutput', false), ' / '));
    r = [se es pr vpn lr];
end

function tres_clases(s, y, t1, t2, unidad)
    if t2 <= t1, fprintf('  Los umbrales se cruzan: no hay clase media.\n'); return, end
    lim = [-Inf t1 t2 Inf]; nom = {'Bajo', 'Medio', 'Alto'}; nFA = sum(y == 1); nSE = sum(y == 0);
    fprintf('  %-7s %8s %8s %11s %13s %16s %12s %8s\n', 'Clase', 'total', 'con FA', 'sin evento', ...
            '% de las FA', '% de sin evento', '% con FA', 'LR');
    for k = 1:3
        en = s >= lim(k) & s < lim(k+1); a = sum(en & y == 1); b = sum(en & y == 0);
        fprintf('  %-7s %8d %8d %11d %12.1f%% %15.1f%% %11.1f%% %8.2f\n', nom{k}, a + b, a, b, ...
                100*a/nFA, 100*b/nSE, 100*a/max(a+b,1), (a/nFA) / max(b/nSE, eps));
    end
    fprintf('  (%s; "%% con FA" = precision de cada clase)\n', unidad);
end

function [a, ic, a2, ic2, d, icd] = boot_auc(s, y, sid, B, s2)
% AUC ponderada por paciente e IC 95 % por bootstrap de pacientes.
% Con s2: tambien la AUC de s2 y la diferencia pareada (s - s2).
    dos = nargin >= 5;
    [~, ~, g] = unique(sid); np = max(g); nE = accumarray(g, 1); w = 1 ./ nE(g);
    a = auc_w(s, y, w); if dos, a2 = auc_w(s2, y, w); d = a - a2; end
    grp = accumarray(g, (1:numel(s))', [], @(v) {v});
    bA = nan(B, 1); bA2 = nan(B, 1);
    for b = 1:B
        ii = vertcat(grp{randi(np, np, 1)});
        if numel(unique(y(ii))) < 2, continue, end
        bA(b) = auc_w(s(ii), y(ii), w(ii));
        if dos, bA2(b) = auc_w(s2(ii), y(ii), w(ii)); end
    end
    q = @(v) [prctile_s(v, 2.5) prctile_s(v, 97.5)];
    ic = q(bA);
    if dos, ic2 = q(bA2); icd = q(bA - bA2); else, a2 = []; ic2 = []; d = []; icd = []; end
end
function q = prctile_s(x, p)
    x = sort(x(~isnan(x))); q = x(max(1, min(numel(x), round(p/100 * numel(x)))));
end
function [lo, hi] = ic_prop(k, n)
% Intervalo de Wilson al 95 %.
    if n == 0, lo = NaN; hi = NaN; return, end
    z = 1.96; p = k / n; den = 1 + z^2/n;
    c = (p + z^2/(2*n)) / den; m = z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / den;
    lo = max(0, c - m); hi = min(1, c + m);
end

function figura_prueba(s, y, w, tAlto, auc, aucCV, version)
    figure('Name', 'SVM: prueba nueva', 'Color', 'w', 'Position', [100 100 1150 450]);
    subplot(1, 2, 1); hold on
    [~, o] = sort(s, 'descend'); yo = y(o); wo = w(o);
    se = [0; cumsum(wo .* (yo == 1)) / sum(w(y == 1))]; fp = [0; cumsum(wo .* (yo == 0)) / sum(w(y == 0))];
    plot(fp, se, 'LineWidth', 1.8, 'Color', [0.84 0.37 0]);
    plot([0 1], [0 1], '--', 'Color', [0.6 0.6 0.6]);
    sA = sum(w(s >= tAlto & y == 1)) / sum(w(y == 1)); eA = sum(w(s < tAlto & y == 0)) / sum(w(y == 0));
    plot(1 - eA, sA, 'ko', 'MarkerSize', 9, 'LineWidth', 1.5);
    text(1 - eA + 0.03, sA - 0.04, sprintf('umbral ALTO: sens %.0f %%, espec %.0f %%', 100*sA, 100*eA));
    axis square; box off; xlabel('1 - especificidad'); ylabel('Sensibilidad');
    title(sprintf('Evaluacion (%s): AUC %.3f (validacion cruzada %.3f)', version, auc, aucCV));
    subplot(1, 2, 2); hold on
    histogram(s(y == 0), 60, 'Normalization', 'probability', 'FaceColor', [0.4 0.55 0.75], 'EdgeColor', 'none');
    histogram(s(y == 1), 60, 'Normalization', 'probability', 'FaceColor', [0.84 0.37 0], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    xline(tAlto, '-k', 'alto (2 clases)');
    box off; xlabel('Salida de la SVM (distancia al hiperplano)'); ylabel('Proporcion de ECG');
    legend({'Sin evento', 'FA'}, 'Location', 'northwest'); legend boxoff
    title('Separacion de las clases');
end

% ---- mismas funciones que clasificador_svm_FA.m (no modificar por separado) ----
function [X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, USAR_ECG, RUTA_MM, PQ, INF, QRST)
    if nargin < 6, PQ = false; end
    if nargin < 7, INF = false; end
    if nargin < 8, QRST = false; end
    nombres = {}; X = []; esBin = [];
    for v = [VARS_P VARS_BIN]
        if ~ismember(v{1}, T.Properties.VariableNames)
            fprintf('  (aviso: no esta la columna %s, se omite)\n', v{1}); continue
        end
        x = double(T.(v{1}));
        X = [X x]; nombres{end+1} = v{1}; esBin(end+1) = ismember(v{1}, VARS_BIN); %#ok<AGROW>
    end
    if USAR_ECG
        o = detectImportOptions(RUTA_MM);
        cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis','p_axis'}, o.VariableNames, 'stable');
        o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
        mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
        for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | abs(x) > 5000) = NaN; mm.(c{1}) = x; end
        [esta, pos] = ismember(T.study_id, mm.study_id);
        g = @(c) subsasgn(nan(height(T),1), substruct('()', {esta}), mm.(c)(pos(esta)));
        rr = g('rr_interval'); on = g('qrs_onset'); en = g('qrs_end'); te = g('t_end'); ax = g('qrs_axis');
        E = [60000 ./ rr, en - on, (te - on) ./ sqrt(rr / 1000), ax];
        X = [X E]; nombres = [nombres {'FC_lpm', 'QRS_ms', 'QTc_ms', 'eje_QRS'}]; esBin = [esBin 0 0 0 0];
        if PQ && ismember('p_axis', cm)
            X = [X g('p_axis')]; nombres = [nombres {'eje_P_equipo'}]; esBin = [esBin 0];
        end
    end
    if PQ && all(ismember({'PR_ms', 'dur_P_ms'}, T.Properties.VariableNames))
        pq = double(T.PR_ms) - double(T.dur_P_ms); pq(pq < 0) = NaN;
        X = [X pq]; nombres = [nombres {'segmento_PQ_ms'}]; esBin = [esBin 0];
    end
    if INF || QRST
        [Xi, ni, bi] = vars_informe(T, RUTA_MM, INF, QRST);
        X = [X Xi]; nombres = [nombres ni]; esBin = [esBin bi];
    end
    esBin = logical(esBin);
end

function [X, nombres, esBin] = agregar_demog(X, nombres, esBin, T)
% Edad al ECG y sexo (1 = masculino), si estan en el CSV de caracteristicas.
    v = T.Properties.VariableNames;
    ce = v(ismember(v, {'edad_ecg', 'edad', 'anchor_age'}));
    if isempty(ce), fprintf('  (aviso: no hay columna de edad en el CSV)\n');
    else
        X = [X double(T.(ce{1}))]; nombres{end+1} = 'edad'; esBin(end+1) = false;
    end
    if ismember('gender', v)
        g = string(T.gender); x = double(g == "M"); x(ismissing(g) | g == "") = NaN;
        X = [X x]; nombres{end+1} = 'sexo_masculino'; esBin(end+1) = true;
    else
        fprintf('  (aviso: no hay columna gender en el CSV)\n');
    end
end

function [X, nombres, esBin] = vars_informe(T, RUTA_MM, INF, QRST)
% Interpretacion automatica del electrocardiografo (report_0 ... report_17 de
% machine_measurements) como variables si/no, y angulo QRS-T.
    X = zeros(height(T), 0); nombres = {}; esBin = [];
    o = detectImportOptions(RUTA_MM);
    reps = o.VariableNames(startsWith(o.VariableNames, 'report_'));
    cols = {'study_id'};
    if INF, cols = [cols reps]; end
    if QRST, cols = [cols intersect({'qrs_axis', 't_axis'}, o.VariableNames, 'stable')]; end
    o.SelectedVariableNames = cols;
    if INF && ~isempty(reps), o = setvartype(o, reps, 'string'); end
    mm = readtable(RUTA_MM, o);
    mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
    [esta, pos] = ismember(T.study_id, mm.study_id);
    if INF
        if isempty(reps)
            fprintf('  (aviso: machine_measurements no tiene columnas report_*; se omiten los diagnosticos)\n');
        else
            S = mm{:, reps}; S(ismissing(S)) = "";
            txt = strings(height(T), 1); txt(esta) = lower(join(S(pos(esta), :), " | ", 2));
            % patrones (expresiones regulares, en minuscula) de la interpretacion en ingles
            P = {
              'inf_extrasist_auricular',   'atrial premature|premature atrial|supraventricular premature|\<pacs?\>|\<apcs?\>|\<spcs?\>'
              'inf_extrasist_ventricular', 'ventricular premature|premature ventricular|\<pvcs?\>|\<vpcs?\>'
              'inf_anorm_auricular_izq',   'left atrial (abnormality|enlargement)|\<lae\>'
              'inf_anorm_auricular_der',   'right atrial (abnormality|enlargement)|\<rae\>'
              'inf_BAV_1er_grado',         '(1st|first) degree (a-?v|av) block|prolonged pr'
              'inf_HVI',                   'left ventricular hypertrophy|\<lvh\>'
              'inf_BRD',                   'right bundle branch block|\<rbbb\>'
              'inf_BRI',                   'left bundle branch block|\<lbbb\>'
              'inf_HBAI',                  'left anterior fascicular block|\<lafb\>'
              'inf_desv_eje_izq',          'left axis deviation'
              'inf_bajo_voltaje',          'low (qrs )?voltage'
              'inf_ST_T_anormal',          'st-t|st abnormalit|t wave abnormalit|st depression|st elevation|t wave inversion'
              'inf_infarto_isquemia',      'infarct|ischemi'
              'inf_QT_prolongado',         'prolonged qt|long qt'
              'inf_bradicardia_sinusal',   'sinus bradycardia'
              'inf_taquicardia_sinusal',   'sinus tachycardia'
              'inf_arritmia_sinusal',      'sinus arrhythmia'
              'inf_ECG_anormal',           'abnormal ecg'
              'inf_ECG_limite',            'borderline ecg' };
            for k = 1:size(P, 1)
                x = double(~cellfun('isempty', regexp(cellstr(txt), P{k,2}, 'once')));
                x(~esta) = NaN;
                X = [X x]; nombres{end+1} = P{k,1}; esBin(end+1) = 1; %#ok<AGROW>
            end
        end
    end
    if QRST && all(ismember({'qrs_axis', 't_axis'}, mm.Properties.VariableNames))
        q = mm.qrs_axis; t = mm.t_axis; q(abs(q) > 360) = NaN; t(abs(t) > 360) = NaN;
        a = abs(q - t); a(a > 180) = 360 - a(a > 180);
        x = nan(height(T), 1); x(esta) = a(pos(esta));
        X = [X x]; nombres{end+1} = 'angulo_QRS_T'; esBin(end+1) = 0;
    end
end

function [X, nombres, esBin] = agregar_cocientes(X, nombres, esBin)
    jd = find(strcmp(nombres, 'dur_P_ms'));
    for v = {'volt_I_mV', 'amp_II_mV'}
        jv = find(strcmp(nombres, v{1}));
        if isempty(jd) || isempty(jv), continue, end
        r = X(:, jd) ./ max(X(:, jv), 0.01);
        r(isnan(X(:, jd)) | isnan(X(:, jv)) | X(:, jv) <= 0) = NaN;
        X = [X r]; nombres{end+1} = ['dur_sobre_' v{1}]; esBin(end+1) = false; %#ok<AGROW>
    end
end

function [W, R, nomR] = cargar_forma(dirCar, etiqueta, sid, usarLatido)
    if nargin < 4, usarLatido = false; end
    a = dir(fullfile(dirCar, sprintf('forma_P_%s*.mat', etiqueta)));
    if isempty(a), error('No encontre forma_P_%s*.mat: correr antes extraer_forma_P.m', etiqueta); end
    vars = {'study_id', 'W', 'Rm', 'nomR'}; if usarLatido, vars{end+1} = 'Wl'; end
    S = []; Wa = []; Ra = [];
    for k = 1:numel(a)
        arch = fullfile(a(k).folder, a(k).name);
        if usarLatido && ~ismember('Wl', who('-file', arch))
            error('%s no tiene el latido completo (Wl): correr la version nueva de extraer_forma_P.m', a(k).name);
        end
        q = load(arch, vars{:});
        if usarLatido, Wq = q.Wl; else, Wq = q.W; end
        S = [S; q.study_id]; Wa = [Wa; reshape(double(Wq), size(Wq,1), [])]; Ra = [Ra; q.Rm]; %#ok<AGROW>
        nomR = q.nomR;
        fprintf('  forma: %s (%s, %d ECG)\n', a(k).name, ifelse(usarLatido, "latido completo", "solo P"), numel(q.study_id));
    end
    if numel(a) > 1
        fprintf('  (aviso: se unieron %d archivos de forma; revisar que no haya copias viejas en la carpeta)\n', numel(a));
    end
    [esta, pos] = ismember(sid, S);
    W = nan(numel(sid), size(Wa,2)); R = nan(numel(sid), size(Ra,2));
    W(esta,:) = Wa(pos(esta),:); R(esta,:) = Ra(pos(esta),:);
end

function F = pca_aplicar(W, PC)
    Z = W; for j = 1:size(W,2), z = Z(:,j); z(isnan(z)) = PC.med(j); Z(:,j) = z; end
    F = (((Z - PC.mu) ./ PC.sd) * PC.V) ./ PC.esc;
end

function Z = transformar(X, P)
    X = X(:, P.sel); n = size(X,1); Z = zeros(n, 0);
    for k = 1:numel(P.sel)
        x = X(:,k); falta = isnan(x);
        z = min(max(x, P.lo(k)), P.hi(k)); z(falta) = P.med(k);
        z = (z - P.mu(k)) / P.sd(k);
        Z = [Z z]; %#ok<AGROW>
        if P.cuad && ~P.esBin(k), Z = [Z z.^2 - 1]; end %#ok<AGROW>
        if P.indFalt(k), Z = [Z double(falta)]; end %#ok<AGROW>
    end
end

function Z = rff_aplicar(Z, F)
    Z = sqrt(2/F.D) * cos(Z*F.W + F.b);
end

function a = auc_w(s, y, w)
    [~, ~, g] = unique(s);
    wp = accumarray(g, w .* (y == 1)); wn = accumarray(g, w .* (y == 0));
    a = sum(wp .* (cumsum(wn) - wn/2)) / (sum(wp) * sum(wn));
end

function out = ifelse(c, a, b), if c, out = a; else, out = b; end, end