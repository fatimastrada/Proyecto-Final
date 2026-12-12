%% comparar_clasificadores_FA.m
% Compara varios clasificadores de riesgo de FA con las MISMAS variables del ECG,
% los MISMOS grupos de validacion cruzada y el MISMO horizonte que clasificador_svm_FA.m.
% Solo ECG (sin datos clinicos). No requiere toolboxes. No usa la particion de prueba.
%
%   1) SVM lineal              (la referencia actual)
%   2) Regresion logistica
%   3) Analisis discriminante lineal (LDA)
%   4) k vecinos mas cercanos  (k-NN)
%   5) Random forest           (arboles sobre muestras bootstrap, variables al azar)
%   6) Gradient boosting       (arboles poco profundos que corrigen los errores previos)
%   7) Promedio SVM + gradient boosting
%
% Para cada uno informa el AUC por ECG y por paciente y, POR PACIENTE:
%   - 2 clases con sensibilidad 70 %: especificidad, precision y LR+
%   - la mejor precision posible manteniendo sensibilidad >= 70 %
%   - 3 clases: clase ALTO (especificidad 85 %) y clase BAJO (sensibilidad 90 %)
clear; clc; close all;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
ARCH_CAR   = '';
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');

% mismas variables y opciones que la mejor version de clasificador_svm_FA.m
VARS_P   = {'dur_P_ms', 'PR_ms', 'volt_I_mV', 'amp_II_mV', 'area_II_msmV', 'PWPT_II_ms', ...
            'PWPT_V1_ms', 'PTFV1_uVms', 'prof_terminal_V1_mV', 'dur_terminal_V1_ms', ...
            'eje_P_calc', 'dispersion_ms', 'n_ESV', 'equipo_dur_P_ms'};
VARS_BIN = {'bifasica_inferiores', 'P_mellada', 'BIA_avanzado', 'DTNPV1'};
USAR_ECG = true; COCIENTES = true; HORIZONTE_DIAS = 1095;
MAX_FALTANTES = 0.30; MIN_AUC_UNI = 0.52; MAX_CORR = 0.80; CUADRADOS = true;

% parametros de los clasificadores
LAMBDA_SVM = 0.1;
K_VECINOS  = 100;
RF_ARBOLES = 150; RF_PROF = 8; RF_HOJA = 20;
GB_ARBOLES = [100 200 300 500]; GB_TASA = 0.05; GB_PROF = 3; GB_HOJA = 50; GB_LAMBDA = 1;
N_BINS     = 32;              % los arboles trabajan con las variables discretizadas en 32 intervalos

K = 5; SEMILLA = 11;
%% =============================================================

if isempty(ARCH_CAR)
    a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
    a = a(~contains({a.name}, 'prueba_nueva'));
    [~, k] = max([a.bytes]); ARCH_CAR = fullfile(a(k).folder, a(k).name);
end
T = readtable(ARCH_CAR, 'TextType', 'string');
T = T(ismember(T.particion, ["ajuste", "validacion"]), :);
if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
lejos = y == 1 & T.dias_al_evento > HORIZONTE_DIAS; T = T(~lejos, :); y = y(~lejos);
[X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, USAR_ECG, RUTA_MM, false);
if COCIENTES, [X, nombres, esBin] = agregar_cocientes(X, nombres, esBin); end
[up, ~, g] = unique(T.subject_id);
nE = accumarray(g, 1); wPac = 1 ./ nE(g);
fprintf('ECG: %d de %d pacientes (%d con FA)\n', height(T), numel(up), sum(accumarray(g, y, [], @max)));

% mismos grupos que clasificador_svm_FA.m
rng(SEMILLA);
pacs = unique(T.subject_id); grp = zeros(numel(pacs), 1);
for c = [0 1]
    pc = unique(T.subject_id(y == c)); pc = pc(~ismember(pc, pacs(grp > 0)));
    pc = pc(randperm(numel(pc)));
    [~, ia] = ismember(pc, pacs); grp(ia) = mod(0:numel(pc)-1, K)' + 1;
end
[~, ia] = ismember(T.subject_id, pacs); fold = grp(ia);

modelos = {'SVM lineal', 'Regresion logistica', 'LDA', sprintf('k-NN (k=%d)', K_VECINOS), 'Random forest'};
oof = nan(height(T), numel(modelos)); oofGB = nan(height(T), numel(GB_ARBOLES));
for f = 1:K
    t0 = tic; tr = fold ~= f; te = fold == f;
    P = preparar(X(tr,:), y(tr), wPac(tr), nombres, esBin, MAX_FALTANTES, MIN_AUC_UNI, MAX_CORR, CUADRADOS);
    Ztr = transformar(X(tr,:), P); Zte = transformar(X(te,:), P);
    c = pesos_clase(y(tr), wPac(tr));
    % 1) SVM lineal
    wv = svm_l2(Ztr, 2*y(tr)-1, c, LAMBDA_SVM); oof(te, 1) = [Zte ones(sum(te),1)] * wv;
    % 2) regresion logistica
    b = logit_simple(Ztr, y(tr), c); oof(te, 2) = [Zte ones(sum(te),1)] * b;
    % 3) LDA
    oof(te, 3) = lda(Ztr, y(tr), c, Zte);
    % 4) k-NN
    oof(te, 4) = knn(Ztr, y(tr), c, Zte, K_VECINOS);
    % 5) y 6) arboles: variables discretizadas con los cuantiles de ajuste
    [Btr, Bte] = discretizar(Ztr, Zte, N_BINS);
    rng(SEMILLA + f);
    oof(te, 5) = random_forest(Btr, y(tr), c, Bte, RF_ARBOLES, RF_PROF, RF_HOJA, N_BINS);
    oofGB(te, :) = gradient_boosting(Btr, y(tr), c, Bte, GB_ARBOLES, GB_TASA, GB_PROF, GB_HOJA, GB_LAMBDA, N_BINS);
    fprintf('  ronda %d lista (%.0f s)\n', f, toc(t0));
end
aGB = arrayfun(@(m) auc_w(oofGB(:, m), y, wPac), 1:numel(GB_ARBOLES));
[~, mb] = max(aGB);
fprintf('Gradient boosting segun cantidad de arboles: %s -> se usan %d\n', ...
        sprintf('%d: %.3f  ', [GB_ARBOLES; aGB]), GB_ARBOLES(mb));
oof = [oof oofGB(:, mb)]; modelos{end+1} = sprintf('Gradient boosting (%d arboles)', GB_ARBOLES(mb));
r = @(v) tiedrank_simple(v) / numel(v);                     % promedio de rangos
oof = [oof (r(oof(:,1)) + r(oof(:,end))) / 2]; modelos{end+1} = 'Promedio SVM + gradient boosting';

%% ---------------- tabla comparativa (metricas por paciente) ----------------
fprintf('\n################  COMPARACION DE CLASIFICADORES (validacion cruzada, solo ECG)  ################\n');
yP = accumarray(g, y, [], @max); wP = ones(numel(up), 1);
filas = zeros(numel(modelos), 11);
for m = 1:numel(modelos)
    s = oof(:, m); sP = accumarray(g, s, [], @mean);
    aE = auc_w(s, y, wPac); aP = auc_w(sP, yP, wP);
    t = umbral_sens(sP, yP, wP, 0.70); [se, es, pr] = met(sP, yP, t);
    prMax = mejor_precision(sP, yP, 0.70);
    ta = umbral_espec(sP, yP, wP, 0.85); [seA, ~, prA] = met(sP, yP, ta);
    tb = umbral_sens(sP, yP, wP, 0.90); vpnB = sum(sP < tb & yP == 0) / max(sum(sP < tb), 1);
    filas(m, :) = [aE, aP, 100*se, 100*es, 100*pr, se/max(1-es,eps), 100*prMax, 100*seA, 100*prA, 100*vpnB, 0];
end
R = array2table(round(filas(:, 1:10), 3), 'RowNames', modelos, 'VariableNames', ...
    {'AUC_ECG', 'AUC_paciente', 'sens_2cl', 'espec_2cl', 'precision_2cl', 'LR_pos_2cl', ...
     'mejor_precision_con_sens70', 'sens_ALTO_3cl', 'precision_ALTO_3cl', 'VPN_BAJO_3cl'});
disp(R);
fprintf(['Por paciente (proporcion de FA %.1f %%). 2 clases: umbral con sensibilidad 70 %%.\n' ...
         '3 clases: ALTO con especificidad 85 %%, BAJO con sensibilidad 90 %%.\n'], 100*mean(yP));
writetable(R, fullfile(DIR_SALIDA, 'comparacion_clasificadores_FA.csv'), 'WriteRowNames', true);
figura_roc(oof, y, wPac, modelos);


%% ======================= funciones nuevas =======================
function v = lda(Z, y, c, Zt)
    m1 = sum(c(y==1) .* Z(y==1,:)) / sum(c(y==1)); m0 = sum(c(y==0) .* Z(y==0,:)) / sum(c(y==0));
    D = Z - (y == 1) * m1 - (y == 0) * m0;
    S = (D' * (c .* D)) / sum(c) + 1e-6 * eye(size(Z,2));
    v = Zt * (S \ (m1 - m0)');
end

function v = knn(Z, y, c, Zt, k)
% Fraccion (ponderada por clase) de vecinos con FA entre los k mas cercanos.
    v = zeros(size(Zt,1), 1); n2 = sum(Z.^2, 2)';
    for i0 = 1:1000:size(Zt,1)
        i = i0:min(i0+999, size(Zt,1));
        D = sum(Zt(i,:).^2, 2) + n2 - 2 * Zt(i,:) * Z';
        [~, I] = mink(D, k, 2);
        cy = c(I) .* y(I); v(i) = sum(cy, 2) ./ sum(c(I), 2);
    end
end

function [Btr, Bte] = discretizar(Ztr, Zte, nb)
    Btr = zeros(size(Ztr)); Bte = zeros(size(Zte));
    for j = 1:size(Ztr,2)
        e = unique(prctile_vec(Ztr(:,j), linspace(0, 100, nb+1)));
        e = e(2:end-1);
        Btr(:,j) = 1 + sum(Ztr(:,j) > e(:)', 2); Bte(:,j) = 1 + sum(Zte(:,j) > e(:)', 2);
    end
end
function q = prctile_vec(x, p)
    x = sort(x); n = numel(x); q = x(max(1, min(n, round(p/100 * (n-1)) + 1)));
end

function v = gradient_boosting(B, y, c, Bt, Ms, tasa, prof, hoja, lam, nb)
% Gradient boosting con perdida logistica y arboles de segundo orden (tipo XGBoost).
    p0 = sum(c .* y) / sum(c); F = log(p0 / (1 - p0)) * ones(size(B,1),1); Ft = F(1) * ones(size(Bt,1),1);
    v = zeros(size(Bt,1), numel(Ms)); n = size(B,1);
    for m = 1:max(Ms)
        p = 1 ./ (1 + exp(-F)); gr = c .* (y - p); he = c .* p .* (1 - p);
        idx = find(rand(n,1) < 0.8);                         % submuestra del 80 %
        Tr = crecer_arbol(B, gr, he, idx, prof, hoja, lam, nb, size(B,2));
        F = F + tasa * predecir_arbol(Tr, B); Ft = Ft + tasa * predecir_arbol(Tr, Bt);
        k = find(Ms == m); if ~isempty(k), v(:, k) = Ft; end
    end
end

function v = random_forest(B, y, c, Bt, nArb, prof, hoja, nb)
% Random forest de regresion sobre y (equivale a Gini para dos clases), con pesos por clase.
    n = size(B,1); d = size(B,2); mtry = max(1, round(sqrt(d))); v = zeros(size(Bt,1),1);
    for a = 1:nArb
        idx = randi(n, n, 1);
        Tr = crecer_arbol(B, c .* y, c, idx, prof, hoja, 0, nb, mtry);
        v = v + predecir_arbol(Tr, Bt);
    end
    v = v / nArb;
end

function Tr = crecer_arbol(B, gr, he, idx, prof, hoja, lam, nb, mtry)
% Arbol binario por niveles. Hoja = sum(gr)/(sum(he)+lam). Ganancia de segundo orden.
    Tr = struct('f', 0, 't', 0, 'izq', 0, 'der', 0, 'v', 0);
    pila = {struct('id', 1, 'idx', idx, 'prof', 0)};
    d = size(B,2);
    while ~isempty(pila)
        nd = pila{end}; pila(end) = [];
        ii = nd.idx; G = sum(gr(ii)); H = sum(he(ii));
        Tr(nd.id).v = G / (H + lam + eps); Tr(nd.id).f = 0;
        if nd.prof >= prof || numel(ii) < 2*hoja, continue, end
        base = G^2 / (H + lam + eps); mejor = 1e-12; bf = 0; bt = 0;
        feats = 1:d; if mtry < d, feats = randperm(d, mtry); end
        for f = feats
            b = B(ii, f);
            Gb = accumarray(b, gr(ii), [nb 1]); Hb = accumarray(b, he(ii), [nb 1]); Nb = accumarray(b, 1, [nb 1]);
            GL = cumsum(Gb); HL = cumsum(Hb); NL = cumsum(Nb);
            gan = GL.^2 ./ (HL + lam + eps) + (G - GL).^2 ./ (H - HL + lam + eps) - base;
            gan(NL < hoja | (numel(ii) - NL) < hoja) = -Inf; gan(end) = -Inf;
            [mg, k] = max(gan); if mg > mejor, mejor = mg; bf = f; bt = k; end
        end
        if bf == 0, continue, end
        iz = ii(B(ii, bf) <= bt); de = ii(B(ii, bf) > bt);
        n0 = numel(Tr);
        Tr(nd.id).f = bf; Tr(nd.id).t = bt; Tr(nd.id).izq = n0 + 1; Tr(nd.id).der = n0 + 2;
        Tr(n0 + 1) = struct('f', 0, 't', 0, 'izq', 0, 'der', 0, 'v', 0);
        Tr(n0 + 2) = struct('f', 0, 't', 0, 'izq', 0, 'der', 0, 'v', 0);
        pila{end+1} = struct('id', n0 + 1, 'idx', iz, 'prof', nd.prof + 1); %#ok<AGROW>
        pila{end+1} = struct('id', n0 + 2, 'idx', de, 'prof', nd.prof + 1); %#ok<AGROW>
    end
end

function v = predecir_arbol(Tr, B)
    f = [Tr.f]'; t = [Tr.t]'; iz = [Tr.izq]'; de = [Tr.der]'; val = [Tr.v]';
    nodo = ones(size(B,1), 1);
    for it = 1:50
        act = f(nodo) > 0; if ~any(act), break, end
        ia = find(act); fa = f(nodo(ia));
        x = B(sub2ind(size(B), ia, fa));
        va = x <= t(nodo(ia));
        nuevo = de(nodo(ia)); nuevo(va) = iz(nodo(ia(va))); nodo(ia) = nuevo;
    end
    v = val(nodo);
end

function [se, es, pr] = met(s, y, t)
    VP = sum(s >= t & y == 1); FP = sum(s >= t & y == 0);
    se = VP / sum(y == 1); es = 1 - FP / sum(y == 0); pr = VP / max(VP + FP, 1);
end
function pr = mejor_precision(s, y, sensMin)
% Precision maxima entre los umbrales que mantienen sensibilidad >= sensMin.
    [ss, o] = sort(s, 'descend'); yo = y(o);
    VP = cumsum(yo == 1); FP = cumsum(yo == 0); se = VP / sum(y == 1);
    ok = se >= sensMin; pr = max(VP(ok) ./ (VP(ok) + FP(ok)));
end
function r = tiedrank_simple(v)
    [~, ~, g] = unique(v); cnt = accumarray(g, 1); fin = cumsum(cnt); ini = fin - cnt + 1;
    r = (ini(g) + fin(g)) / 2;
end
function figura_roc(oof, y, w, modelos)
    figure('Name', 'Comparacion de clasificadores', 'Color', 'w', 'Position', [100 100 700 600]); hold on
    for m = 1:size(oof,2)
        [~, o] = sort(oof(:,m), 'descend'); yo = y(o); wo = w(o);
        se = [0; cumsum(wo .* (yo == 1)) / sum(w(y == 1))]; fp = [0; cumsum(wo .* (yo == 0)) / sum(w(y == 0))];
        plot(fp, se, 'LineWidth', 1.5);
    end
    plot([0 1], [0 1], '--', 'Color', [0.6 0.6 0.6]); axis square; box off
    xlabel('1 - especificidad'); ylabel('Sensibilidad');
    legend(cellfun(@(n, m) sprintf('%s (AUC %.3f)', n, auc_w(oof(:,m), y, w)), modelos, num2cell(1:numel(modelos)), ...
           'UniformOutput', false), 'Location', 'southeast'); legend boxoff
    title('Comparacion de clasificadores (por ECG, validacion cruzada)');
end

%% ======================= funciones =======================
function [X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, USAR_ECG, RUTA_MM, PQ)
    if nargin < 6, PQ = false; end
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
    esBin = logical(esBin);
end

function [X, nombres, esBin] = agregar_cocientes(X, nombres, esBin)
% Cociente duracion / voltaje de la P (ms/mV), en DI y en II: combina la
% conduccion lenta (P larga) con la perdida de voltaje (fibrosis).
    jd = find(strcmp(nombres, 'dur_P_ms'));
    for v = {'volt_I_mV', 'amp_II_mV'}
        jv = find(strcmp(nombres, v{1}));
        if isempty(jd) || isempty(jv), continue, end
        r = X(:, jd) ./ max(X(:, jv), 0.01);
        r(isnan(X(:, jd)) | isnan(X(:, jv)) | X(:, jv) <= 0) = NaN;
        X = [X r]; nombres{end+1} = ['dur_sobre_' v{1}]; esBin(end+1) = false; %#ok<AGROW>
    end
end

function [tAlto, t1, t2] = clasificar(s, y, w, crit, sensBajo, especAlto)
    modo = crit.modo;
    if strcmp(modo, 'precision') && mean(y) >= crit.prec
        fprintf(['  (aviso: la proporcion de FA de este conjunto (%.1f %%) ya supera la precision buscada;\n' ...
                 '   aca se usa el criterio de Youden. El criterio de precision se aplica por paciente)\n'], 100*mean(y));
        modo = 'youden';
    end
    switch modo
        case 'precision'
            v = sort(unique(s)); tAlto = v(end);
            for t = v'                                   % el umbral mas bajo que alcanza la precision
                VP = sum(s >= t & y == 1); FP = sum(s >= t & y == 0);
                if VP / max(VP + FP, 1) >= crit.prec && VP >= 20, tAlto = t; break, end
            end
            txt = sprintf('el mas bajo con precision >= %.0f %%', 100*crit.prec);
        case 'youden'
            [~, o] = sort(s, 'descend'); yo = y(o); wo = w(o); so = s(o);
            se = cumsum(wo .* (yo == 1)) / sum(w(y == 1)); fp = cumsum(wo .* (yo == 0)) / sum(w(y == 0));
            [~, k] = max(se - fp); tAlto = so(k);
            txt = 'maximo de Youden';
        otherwise
            tAlto = umbral_sens(s, y, w, crit.sens);
            txt = sprintf('sensibilidad objetivo %.0f %%', 100*crit.sens);
    end
    fprintf('2 CLASES: BAJO / ALTO (umbral: %s)\n', txt);
    tabla_clases(s, y, tAlto, Inf, {'Bajo', 'Alto'});
    t1 = umbral_sens(s, y, w, sensBajo);
    t2 = umbral_espec(s, y, w, especAlto);
    fprintf('\n3 CLASES: BAJO / MEDIO / ALTO (bajo: sensibilidad %.0f %% | alto: especificidad %.0f %%)\n', 100*sensBajo, 100*especAlto);
    if t2 <= t1
        fprintf('  Los dos umbrales se cruzan: no hay zona de riesgo medio con estos objetivos.\n');
    else
        tabla_clases(s, y, t1, t2, {'Bajo', 'Medio', 'Alto'});
    end
end

function A = analizar(X, y, w, nombres)
    d = size(X, 2); falt = zeros(d,1); aucu = zeros(d,1); aucU = zeros(d,1); sentido = strings(d,1);
    medFA = zeros(d,1); medSE = zeros(d,1);
    for j = 1:d
        x = X(:,j); ok = ~isnan(x); falt(j) = 1 - mean(ok);
        a = auc_w(x(ok), y(ok), w(ok));
        aucu(j) = max(a, 1 - a); sentido(j) = string(ifelse(a >= 0.5, "mayor en FA", "menor en FA"));
        aucU(j) = auc_u(x(ok), y(ok), w(ok));
        medFA(j) = median(x(ok & y == 1)); medSE(j) = median(x(ok & y == 0));
    end
    A = table(string(nombres(:)), round(100*falt, 1), round(aucu, 3), round(aucU, 3), sentido, medFA, medSE, ...
        'VariableNames', {'variable', 'faltantes_pct', 'AUC_individual', 'AUC_en_U', 'sentido', 'mediana_FA', 'mediana_sin_evento'});
    A = sortrows(A, 'AUC_individual', 'descend');
end

function P = preparar(X, y, w, nombres, esBin, maxF, minA, maxR, cuad)
% Seleccion de variables, imputacion y estandarizacion, con los datos recibidos.
    d = size(X,2); falt = mean(isnan(X)); aucu = zeros(1,d);
    for j = 1:d
        ok = ~isnan(X(:,j));
        if sum(ok) > 50
            a = auc_w(X(ok,j), y(ok), w(ok));
            aucu(j) = max([a, 1-a, auc_u(X(ok,j), y(ok), w(ok))]);   % separa en un sentido o en forma de U
        end
    end
    cand = find(falt <= maxF & aucu >= minA);
    [~, o] = sort(aucu(cand), 'descend'); cand = cand(o);
    Xs = X; for j = 1:d, Xs(:,j) = winsor(X(:,j)); end
    sel = [];
    for j = cand                                   % de mayor a menor AUC; se saltean las redundantes
        if isempty(sel) || all(abs(corr_col(Xs(:,j), Xs(:,sel))) <= maxR), sel(end+1) = j; end %#ok<AGROW>
    end
    P.sel = sel; P.nombres = nombres(sel); P.esBin = esBin(sel); P.cuad = cuad;
    P.lo = zeros(1,numel(sel)); P.hi = P.lo; P.med = P.lo; P.mu = P.lo; P.sd = P.lo;
    P.indFalt = falt(sel) > 0.05;                  % indicador de dato faltante si falta en > 5 %
    for k = 1:numel(sel)
        x = X(:, sel(k)); xs = sort(x(~isnan(x)));
        P.lo(k) = xs(max(1, round(0.01*numel(xs)))); P.hi(k) = xs(max(1, round(0.99*numel(xs))));
        P.med(k) = median(xs);
        z = min(max(x, P.lo(k)), P.hi(k)); z(isnan(z)) = P.med(k);
        P.mu(k) = mean(z); P.sd(k) = std(z); if P.sd(k) == 0, P.sd(k) = 1; end
    end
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

function c = pesos_clase(y, w)
% Peso de cada ECG: su peso de paciente, reescalado para que las dos clases pesen igual.
    c = w; c(y == 1) = c(y == 1) / sum(w(y == 1)); c(y == 0) = c(y == 0) / sum(w(y == 0));
    c = c / mean(c);
end

function wv = svm_l2(Z, yy, c, lambda)
% L2-SVM lineal en el primal (Chapelle 2007): minimiza
%   lambda/2*|w|^2 + mean(c .* max(0, 1 - yy.*(Z*w + b)).^2)   (b sin regularizar)
    n = size(Z,1); Zb = [Z ones(n,1)]; d = size(Zb,2);
    R = lambda * eye(d); R(end,end) = 0;
    wv = zeros(d,1); svPrev = false(n,1);
    for it = 1:50
        m = yy .* (Zb*wv); sv = m < 1;
        if it > 1 && isequal(sv, svPrev), break, end
        Zs = Zb(sv,:); cs = c(sv) * (2/n);
        H = R + Zs' * (cs .* Zs) + 1e-10*eye(d);
        g = R*wv - Zs' * (cs .* yy(sv) .* (1 - m(sv)));
        wv = wv - H \ g; svPrev = sv;
    end
end

function F = rff_crear(d, D)
    F.W = randn(d, D) / sqrt(d); F.b = 2*pi*rand(1, D); F.D = D;
end
function Z = rff_aplicar(Z, F)
    Z = sqrt(2/F.D) * cos(Z*F.W + F.b);
end

function b = logit_simple(Z, y, c)
% Regresion logistica ponderada (Newton), con una leve regularizacion.
    Zb = [Z ones(size(Z,1),1)]; b = zeros(size(Zb,2),1); R = 1e-4*eye(size(Zb,2)); R(end,end) = 0;
    for it = 1:50
        p = 1 ./ (1 + exp(-Zb*b)); W = c .* p .* (1 - p);
        db = (Zb' * (W .* Zb) + R) \ (Zb' * (c .* (y - p)) - R*b);
        b = b + db; if max(abs(db)) < 1e-7, break, end
    end
end

function a = auc_w(s, y, w)
% AUC ponderada (empates = 1/2), eficiente para salidas continuas.
    [~, ~, g] = unique(s);
    wp = accumarray(g, w .* (y == 1)); wn = accumarray(g, w .* (y == 0));
    a = sum(wp .* (cumsum(wn) - wn/2)) / (sum(wp) * sum(wn));
end

function a = auc_u(x, y, w)
% AUC de la distancia a la mediana: detecta relaciones en U (valores extremos
% hacia los dos lados asociados a FA, como la P corta y la P larga).
    if numel(unique(x)) < 3, a = 0.5; return, end
    a = auc_w(abs(x - median(x)), y, w); a = max(a, 1 - a);
end

function t = umbral_sens(s, y, w, objetivo)
% Mayor umbral con sensibilidad (ponderada por paciente) >= objetivo.
    sp = s(y == 1); wp = w(y == 1); [sp, o] = sort(sp, 'descend'); wp = wp(o);
    cs = cumsum(wp) / sum(wp); k = find(cs >= objetivo, 1); t = sp(k);
end
function t = umbral_espec(s, y, w, objetivo)
% Menor umbral con especificidad (ponderada) >= objetivo.
    sn = s(y == 0); wn = w(y == 0); [sn, o] = sort(sn); wn = wn(o);
    cs = cumsum(wn) / sum(wn); k = find(cs >= objetivo, 1); t = sn(min(k + 1, numel(sn)));
end
function [se, es] = metricas(s, y, w, t)
    se = sum(w(s >= t & y == 1)) / sum(w(y == 1)); es = sum(w(s < t & y == 0)) / sum(w(y == 0));
end

function TM = tabla_metricas(s, y, w, prevs)
% Sensibilidad, especificidad, precision, VPN y LR+ para varios umbrales,
% contados por ECG (igual que las tablas del score). La precision depende de la
% proporcion de FA de la muestra: tambien se muestra la que tendria con otras
% proporciones (calculada con la sensibilidad y la especificidad).
    objs = 0.95:-0.05:0.25;
    filas = zeros(numel(objs), 8 + numel(prevs));
    for k = 1:numel(objs)
        t = umbral_sens(s, y, w, objs(k));
        VP = sum(s >= t & y == 1); FN = sum(s < t & y == 1); FP = sum(s >= t & y == 0); VN = sum(s < t & y == 0);
        se = VP / (VP + FN); es = VN / (VN + FP);
        pr = VP / max(VP + FP, 1); vpn = VN / max(VN + FN, 1); lr = se / max(1 - es, eps);
        pp = arrayfun(@(p) se*p / (se*p + (1-es)*(1-p)), prevs);
        filas(k, :) = [t, VP + FP, 100*se, 100*es, 100*pr, 100*vpn, lr, 100*mean(y), 100*pp];
    end
    nomPrev = arrayfun(@(p) sprintf('precision_si_FA_%d_pct', round(100*p)), prevs, 'UniformOutput', false);
    TM = array2table(round(filas, 3), 'VariableNames', [{'umbral', 'marcados_alto', 'sensibilidad', 'especificidad', 'precision', ...
                     'VPN', 'LR_positiva', 'FA_en_muestra_pct'}, nomPrev]);
    TM.FA_en_muestra_pct = [];
    fprintf('\nMETRICAS SEGUN EL UMBRAL (predicciones fuera de grupo; proporcion de FA en la muestra: %.1f %%):\n', 100*mean(y));
    disp(TM);
    fprintf(['La precision depende de la proporcion de FA de la muestra; para trasladarla, ver las ultimas\n' ...
             'columnas, o usar la sensibilidad, la especificidad y la LR+.\n']);
    % grafico: como varian las metricas segun el umbral
    v = sort(s); qs = v(round(linspace(1, numel(v), 200)));
    M = zeros(numel(qs), 3);
    for k = 1:numel(qs)
        t = qs(k); VP = sum(s >= t & y == 1); FP = sum(s >= t & y == 0);
        M(k, :) = 100 * [VP / sum(y == 1), sum(s < t & y == 0) / sum(y == 0), VP / max(VP + FP, 1)];
    end
    figure('Name', 'Metricas segun el umbral', 'Color', 'w', 'Position', [150 150 760 430]);
    plot(qs, M(:,1), 'LineWidth', 1.8, 'Color', [0.84 0.37 0]); hold on
    plot(qs, M(:,2), 'LineWidth', 1.8, 'Color', [0.2 0.35 0.65]);
    plot(qs, M(:,3), '--', 'LineWidth', 1.8, 'Color', [0.45 0.25 0.6]);
    yline(100*mean(y), ':', 'proporcion de FA', 'Color', [0.5 0.5 0.5]);
    t70 = umbral_sens(s, y, w, 0.70); xline(t70, '-k', 'sens. 70 %');
    box off; ylim([0 100]); xlabel('Umbral sobre la salida de la SVM'); ylabel('%');
    legend({'Sensibilidad', 'Especificidad', 'Precision'}, 'Location', 'east'); legend boxoff
    title('Como varian las metricas segun el umbral');
end

function tabla_clases(s, y, t1, t2, nom)
% Tabla por clase y metricas (contadas por ECG o por paciente, segun lo que se pase).
    lim = [-Inf t1 t2 Inf]; if isinf(t2), lim = [-Inf t1 Inf]; end
    nFA = sum(y == 1); nSE = sum(y == 0);
    fprintf('  Umbrales: %s\n', strjoin(arrayfun(@(t) sprintf('%.3f', t), lim(2:end-1), 'UniformOutput', false), ' | '));
    fprintf('  %-7s %8s %8s %11s %13s %16s %12s %8s\n', 'Clase', 'total', 'con FA', 'sin evento', ...
            '% de las FA', '% de sin evento', '% con FA', 'LR');
    for k = 1:numel(nom)
        en = s >= lim(k) & s < lim(k+1);
        a = sum(en & y == 1); b = sum(en & y == 0);
        fprintf('  %-7s %8d %8d %11d %12.1f%% %15.1f%% %11.1f%% %8.2f\n', nom{k}, a + b, a, b, ...
                100*a/nFA, 100*b/nSE, 100*a/max(a+b,1), (a/nFA) / max(b/nSE, eps));
    end
    fprintf('  (proporcion con FA: %.1f %%; "%% con FA" de cada clase = precision de esa clase;\n', 100*mean(y));
    fprintf('   LR = cuanto cambia la chance de FA al caer en esa clase)\n');
    % metricas resumen
    alto = s >= lim(end-1);                        % clase de mayor riesgo
    VP = sum(alto & y == 1); FP = sum(alto & y == 0); FN = nFA - VP; VN = nSE - FP;
    fprintf('  ALTO contra el resto: sensibilidad %.1f %% | especificidad %.1f %% | precision %.1f %% | VPN %.1f %% | LR+ %.2f\n', ...
            100*VP/nFA, 100*VN/nSE, 100*VP/max(VP+FP,1), 100*VN/max(VN+FN,1), (VP/nFA) / max(FP/nSE, eps));
    if numel(nom) == 3
        bajo = s < lim(2);
        b1 = sum(bajo & y == 1); b0 = sum(bajo & y == 0);
        fprintf(['  BAJO contra el resto: quedan en BAJO el %.1f %% de los sin evento y solo el %.1f %% de las FA\n' ...
                 '    -> sensibilidad para "no es bajo" %.1f %% | VPN de la clase BAJO %.1f %% | LR- %.2f\n'], ...
                100*b0/nSE, 100*b1/nFA, 100*(1 - b1/nFA), 100*b0/max(b0+b1,1), (b1/nFA) / max(b0/nSE, eps));
        medio = ~bajo & ~alto;
        fprintf('  MEDIO: %.1f %% de los registros quedan en la zona intermedia (%.1f %% con FA)\n', ...
                100*mean(medio), 100*sum(medio & y == 1)/max(sum(medio),1));
    end
end

function x = winsor(x)
    ok = ~isnan(x); if sum(ok) < 10, return, end
    xs = sort(x(ok)); lo = xs(max(1, round(0.01*numel(xs)))); hi = xs(max(1, round(0.99*numel(xs))));
    x = min(max(x, lo), hi);
end
function R = corr_pares(X)
    d = size(X,2); R = eye(d);
    for i = 1:d, for j = i+1:d, R(i,j) = corr_col(X(:,i), X(:,j)); R(j,i) = R(i,j); end, end
end
function r = corr_col(x, M)
    r = zeros(1, size(M,2));
    for k = 1:size(M,2)
        ok = ~isnan(x) & ~isnan(M(:,k));
        if sum(ok) < 10, continue, end
        a = x(ok) - mean(x(ok)); b = M(ok,k) - mean(M(ok,k));
        r(k) = sum(a.*b) / sqrt(sum(a.^2) * sum(b.^2) + eps);
    end
end
function out = ifelse(c, a, b), if c, out = a; else, out = b; end, end

function figura_analisis(A, R, nombres)
    figure('Name', 'Analisis de caracteristicas', 'Color', 'w', 'Position', [80 80 1250 520]);
    subplot(1, 2, 1);
    b = barh([A.AUC_individual A.AUC_en_U]); b(1).FaceColor = [0.84 0.37 0]; b(2).FaceColor = [0.55 0.55 0.55];
    hold on; xline(0.52, '--k', 'minimo'); legend({'en un sentido', 'en U'}, 'Location', 'southeast'); legend boxoff
    set(gca, 'YTick', 1:height(A), 'YTickLabel', strrep(A.variable, '_', ' '), 'YDir', 'reverse'); box off
    xlim([0.48 max(0.7, max([A.AUC_individual; A.AUC_en_U]) + 0.02)]); xlabel('AUC individual (FA vs sin evento)');
    title('Capacidad de cada variable por separado');
    subplot(1, 2, 2);
    imagesc(R, [-1 1]); axis square; colorbar;
    colormap(gca, [linspace(0.2,1,64)' linspace(0.4,1,64)' ones(64,1); ones(64,1) linspace(1,0.4,64)' linspace(1,0.2,64)']);
    set(gca, 'XTick', 1:numel(nombres), 'XTickLabel', strrep(nombres, '_', ' '), 'XTickLabelRotation', 60, ...
             'YTick', 1:numel(nombres), 'YTickLabel', strrep(nombres, '_', ' '), 'FontSize', 7);
    title('Correlacion entre variables');
end

function figura_resultados(s, sl, y, w, tAlto, t1, t2)
    figure('Name', 'SVM: resultados', 'Color', 'w', 'Position', [100 100 1150 450]);
    subplot(1, 2, 1); hold on
    for k = 1:2
        if k == 1, z = s; else, z = sl; end
        [~, o] = sort(z, 'descend'); yo = y(o); wo = w(o);          % curva ROC por ordenamiento
        se = [0; cumsum(wo .* (yo == 1)) / sum(w(y == 1))];
        fp = [0; cumsum(wo .* (yo == 0)) / sum(w(y == 0))];
        plot(fp, se, 'LineWidth', 1.8);
    end
    plot([0 1], [0 1], '--', 'Color', [0.6 0.6 0.6]);
    [se, es] = metricas(s, y, w, tAlto); plot(1-es, se, 'ko', 'MarkerSize', 9, 'LineWidth', 1.5);
    text(1-es+0.03, se-0.04, sprintf('umbral ALTO: sens %.0f %%, espec %.0f %%', 100*se, 100*es));
    axis square; box off; xlabel('1 - especificidad'); ylabel('Sensibilidad');
    legend({sprintf('SVM (AUC %.3f)', auc_w(s, y, w)), sprintf('Reg. logistica (AUC %.3f)', auc_w(sl, y, w))}, ...
           'Location', 'southeast'); legend boxoff
    title('Validacion cruzada: predicciones fuera de grupo');
    subplot(1, 2, 2); hold on
    histogram(s(y == 0), 60, 'Normalization', 'probability', 'FaceColor', [0.4 0.55 0.75], 'EdgeColor', 'none');
    histogram(s(y == 1), 60, 'Normalization', 'probability', 'FaceColor', [0.84 0.37 0], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    xline(tAlto, '-k', 'alto (2 clases)'); if t2 > t1, xline(t1, ':k', 'bajo'); xline(t2, ':k', 'alto'); end
    box off; xlabel('Salida de la SVM (distancia al hiperplano)'); ylabel('Proporcion de ECG');
    legend({'Sin evento', 'FA'}, 'Location', 'northwest'); legend boxoff
    title('Separacion de las clases');
end