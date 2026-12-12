%% clasificador_svm_FA.m
% Clasificador de riesgo de FA por SEPARACION VECTORIAL (maquina de vectores
% de soporte, SVM), programado a mano (no requiere toolboxes).
%
% QUE HACE
%   1) ANALISIS DE LAS CARACTERISTICAS (ajuste + validacion): faltantes, AUC
%      individual, correlacion entre variables. Las variables ruidosas o
%      redundantes pueden "confundir" al clasificador (indicacion del director).
%   2) SVM con validacion cruzada de 5 grupos por paciente (igual que cv_score_P.m):
%      - usa las mediciones CONTINUAS (no los si/no del score);
%      - en cada ronda: seleccion de variables, imputacion, estandarizacion y
%        entrenamiento SOLO con 4/5 de los pacientes; evaluacion en el 1/5 restante;
%      - compara con una regresion logistica con las mismas variables.
%   3) UMBRALES DE RIESGO sobre la salida de la SVM (distancia al hiperplano):
%      - 2 clases: ALTO / BAJO, con el umbral que da SENS_OBJETIVO (p. ej. 70 %);
%      - 3 clases: BAJO / MEDIO / ALTO, con un umbral muy sensible y otro muy especifico.
%      Los umbrales se fijan con las predicciones fuera de grupo de la validacion
%      cruzada (nunca con la prueba).
%   4) Entrena el modelo final con ajuste + validacion y lo guarda congelado
%      (Score_onda_P\modelo_svm_FA<SUF>.mat) para evaluarlo UNA vez en la prueba nueva.
%
% VARIANTES (definidas de antemano, de mayor a menor complejidad). Se elige con
% VARIANTE en la configuracion; cada una guarda sus archivos con su nombre
% (modelo_svm_FA_<VARIANTE>.mat, svm_metricas_por_umbral_<VARIANTE>.csv, ...):
%   'latido'     forma del latido completo (20 componentes), todas las variables con
%                AUC individual >= 0,52, terminos al cuadrado, lambda elegido por AUC
%   'simple'     forma del latido (10 componentes), variables con AUC >= 0,56, sin
%                cuadrados, regularizacion fuerte (lambda = 1)
%   'muy_simple' sin forma; solo variables con AUC >= 0,58, sin cuadrados, lambda = 1
%   'latido_365'           igual que 'latido', con horizonte de 1 anio (riesgo de FA en el proximo anio)
%   'latido_confiable'     igual que 'latido', solo ECG con delineacion confiable
%   'latido_365_confiable' las dos cosas
%   'latido_inf'           igual que 'latido' + interpretacion automatica del equipo (report_*:
%                          extrasistoles auriculares, agrandamiento auricular, BAV 1er grado, ...)
%                          + angulo QRS-T (qrs_axis - t_axis)
% Las variantes se comparan en la particion de prueba original (evaluar_svm_prueba_nueva.m,
% CONJUNTO = 'prueba_original') y la elegida se evalua una vez en la prueba nueva.
%
% NO usa la particion de prueba ni la prueba nueva.
%
% SVM: L2-SVM (perdida bisagra al cuadrado) resuelta en el primal por Newton
% (Chapelle, 2007), con pesos por paciente y por clase. Opcion de nucleo RBF
% aproximado con rasgos aleatorios de Fourier (Rahimi y Recht, 2007).
clear; clc; close all;

%% ======================= CONFIGURACION =======================
VARIANTE   = 'latido_inf_demog';     % 'latido' | 'simple' | 'muy_simple' | 'latido_365' | 'latido_confiable' | 'latido_365_confiable' | 'latido_inf' | 'latido_inf_demog'

DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
ARCH_CAR   = '';      % '' = el caracteristicas_onda_P_v8_*.csv mas grande (conjunto original)
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');

% Variables candidatas (continuas). Las que no esten en el CSV se omiten con aviso.
VARS_P   = {'dur_P_ms', 'PR_ms', 'volt_I_mV', 'amp_II_mV', 'area_II_msmV', 'PWPT_II_ms', ...
            'PWPT_V1_ms', 'PTFV1_uVms', 'prof_terminal_V1_mV', 'dur_terminal_V1_ms', ...
            'eje_P_calc', 'dispersion_ms', 'n_ESV', 'equipo_dur_P_ms'};
VARS_BIN = {'bifasica_inferiores', 'P_mellada', 'BIA_avanzado', 'DTNPV1'};   % 0/1
USAR_ECG = true;      % FC, QRS, QTc y eje del QRS (machine_measurements)
USAR_INFORME = false; % diagnosticos automaticos del equipo (report_0 ... report_17) como variables si/no
USAR_QRST    = false; % angulo QRS-T (diferencia entre eje del QRS y eje de la T)
USAR_DEMOG   = false; % edad y sexo del paciente al momento del ECG (los registra el electrocardiografo)

% Seleccion de variables (se aplica DENTRO de cada ronda, con los datos de ajuste)
MAX_FALTANTES = 0.30;  % se descarta la variable si falta en mas del 30 % de los ECG
MIN_AUC_UNI   = 0.52;  % se descarta si su AUC individual es menor (no separa)
MAX_CORR      = 0.80;  % de dos variables con |r| mayor, queda la de mayor AUC
CUADRADOS     = true;  % agrega z^2 de cada variable (relaciones en U, como la duracion)

% SVM
NUCLEOS  = {'lineal', 'rbf'};    % se prueban los dos y queda el de mayor AUC en validacion cruzada
N_RFF    = 400;                  % rasgos aleatorios para el nucleo rbf
LAMBDAS  = [1e-4 1e-3 1e-2 1e-1 1];   % regularizacion (se elige por AUC en validacion cruzada)

% Mejoras sin datos clinicos
HORIZONTE_DIAS = 1095;  % casos: solo ECG hasta 3 anios antes de la FA (Inf = todos).
                        % El objetivo pasa a ser "riesgo de FA en los proximos 3 anios".
COCIENTES      = true;  % agrega duracion / voltaje de la P (DI y II), descripto en la bibliografia
NIVEL_PACIENTE = true;  % ademas de cada ECG, evalua por paciente (promedio de sus ECG)
FORMA_P        = true;  % agrega la FORMA de la onda P en 12 derivaciones (extraer_forma_P.m):
                        %  mediciones resumen por derivacion (candidatas como las demas) y
                        %  N_PCA componentes principales de la forma (calculadas en cada ronda)
FORMA_LATIDO   = true;  % false: PCA sobre la ventana de la P (W, 12 x 30)
                        % true : PCA sobre el latido completo P + QRS + T (Wl, 12 x 90)
N_PCA          = 20;
SEGMENTO_PQ    = false; % agrega el segmento PQ (PR - duracion de la P) y el eje de la P del equipo
SOLO_CONFIABLES = false;% excluye los ECG con delineacion de baja confianza (delin_baja_conf = 1):
                        % menos ruido en las mediciones. El clasificador queda definido para
                        % ECG con delineacion confiable (lo mismo se aplica despues en la prueba).

% Umbrales de riesgo
CRITERIO_2CLASES = 'sensibilidad';  % como se elige el umbral de 2 clases:
                        %  'sensibilidad': el que da SENS_OBJETIVO
                        %  'precision'   : el mas bajo con precision >= PREC_OBJETIVO (por paciente)
                        %  'youden'      : maximo de sensibilidad + especificidad - 1
SENS_OBJETIVO = 0.70;   % 2 clases: ALTO si la salida supera el umbral con esta sensibilidad (contando ECG)
PREC_OBJETIVO = 0.60;   % precision buscada con el criterio 'precision' (depende de la proporcion de FA)
SENS_BAJO     = 0.90;   % 3 clases: por debajo = BAJO (deja pasar solo el 10 % de las FA)
ESPEC_ALTO    = 0.85;   % 3 clases: por encima = ALTO (85 % de los sin evento quedan debajo)

% Precision "trasladada" a otras proporciones de FA (la de la muestra es ~72 %)
PREVALENCIAS = [0.10 0.20];

K       = 5;
SEMILLA = 11;
%% =============================================================

% ---- parametros de cada variante (sobrescriben los de arriba) ----
switch VARIANTE
    case 'latido'
        FORMA_P = true; FORMA_LATIDO = true; N_PCA = 20;
        MIN_AUC_UNI = 0.52; CUADRADOS = true; LAMBDAS = [1e-4 1e-3 1e-2 1e-1 1];
    case 'simple'
        FORMA_P = true; FORMA_LATIDO = true; N_PCA = 10;
        MIN_AUC_UNI = 0.56; CUADRADOS = false; LAMBDAS = 1;
    case 'muy_simple'
        FORMA_P = false; FORMA_LATIDO = false; N_PCA = 0;
        MIN_AUC_UNI = 0.58; CUADRADOS = false; LAMBDAS = 1;
    case {'latido_365', 'latido_confiable', 'latido_365_confiable'}
        FORMA_P = true; FORMA_LATIDO = true; N_PCA = 20;
        MIN_AUC_UNI = 0.52; CUADRADOS = true; LAMBDAS = [1e-4 1e-3 1e-2 1e-1 1];
        if contains(VARIANTE, '365'),       HORIZONTE_DIAS  = 365;  end
        if contains(VARIANTE, 'confiable'), SOLO_CONFIABLES = true; end
    case {'latido_inf', 'latido_inf_demog'}
        FORMA_P = true; FORMA_LATIDO = true; N_PCA = 20;
        MIN_AUC_UNI = 0.52; CUADRADOS = true; LAMBDAS = [1e-4 1e-3 1e-2 1e-1 1];
        USAR_INFORME = true; USAR_QRST = true;
        USAR_DEMOG = strcmp(VARIANTE, 'latido_inf_demog');
    otherwise
        error('VARIANTE desconocida: %s', VARIANTE);
end

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
SUF = ['_' VARIANTE];
fprintf('Variante: %s | forma: %s | N_PCA %d | AUC minima %.2f | cuadrados %d | lambdas %s\n', VARIANTE, ...
        ifelse(~FORMA_P, "no", ifelse(FORMA_LATIDO, "latido completo", "solo P")), N_PCA, MIN_AUC_UNI, CUADRADOS, mat2str(LAMBDAS));

if isempty(ARCH_CAR)
    a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
    a = a(~contains({a.name}, 'prueba_nueva'));
    [~, k] = max([a.bytes]); ARCH_CAR = fullfile(a(k).folder, a(k).name);
end
T = readtable(ARCH_CAR, 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', ARCH_CAR, height(T));

% ---------------- datos: ajuste + validacion, FA vs sin evento ----------------
T = T(ismember(T.particion, ["ajuste", "validacion"]), :);
if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
if isfinite(HORIZONTE_DIAS)
    lejos = y == 1 & T.dias_al_evento > HORIZONTE_DIAS;
    fprintf('Horizonte %d dias: se excluyen %d ECG de casos tomados antes (quedan los mas cercanos a la FA)\n', ...
            HORIZONTE_DIAS, sum(lejos));
    T = T(~lejos, :); y = y(~lejos);
end

if SOLO_CONFIABLES && ismember('delin_baja_conf', T.Properties.VariableNames)
    baja = T.delin_baja_conf == 1;
    fprintf('Calidad: se excluyen %d ECG con delineacion de baja confianza (%.1f %%)\n', sum(baja), 100*mean(baja));
    T = T(~baja, :); y = y(~baja);
end

[X, nombres, esBin] = armar_X(T, VARS_P, VARS_BIN, USAR_ECG, RUTA_MM, SEGMENTO_PQ, USAR_INFORME, USAR_QRST);
if USAR_INFORME
    fprintf('Diagnosticos del equipo (%% de ECG con FA | %% sin evento):\n');
    for j = find(startsWith(nombres, 'inf_'))
        fprintf('  %-26s %5.1f %% | %5.1f %%\n', nombres{j}, 100*mean(X(y==1,j) == 1), 100*mean(X(y==0,j) == 1));
    end
end
if COCIENTES
    [X, nombres, esBin] = agregar_cocientes(X, nombres, esBin);
end
if USAR_DEMOG
    [X, nombres, esBin] = agregar_demog(X, nombres, esBin, T);
end
Wf = [];
if FORMA_P
    [Wf, Rf, nomRf] = cargar_forma(DIR_CAR, 'original', T.study_id, FORMA_LATIDO);
    usar = ~strcmp(nomRf, 'n_latidos');
    X = [X Rf(:, usar)]; nombres = [nombres nomRf(usar)]; esBin = [esBin false(1, sum(usar))];
    fprintf('Forma (%s): %d ECG con forma (%.1f %%), %d valores por ECG, %d mediciones resumen + %d componentes principales\n', ...
            ifelse(FORMA_LATIDO, "latido completo", "solo P"), sum(~all(isnan(Wf), 2)), ...
            100*mean(~all(isnan(Wf), 2)), size(Wf, 2), sum(usar), N_PCA);
end
[~, ~, ip] = unique(T.subject_id);
nE = accumarray(ip, 1); wPac = 1 ./ nE(ip);                 % cada paciente pesa 1
fprintf('ECG: %d de %d pacientes (%d con FA, %d sin evento) | variables candidatas: %d\n', ...
        height(T), max(ip), numel(unique(T.subject_id(y == 1))), numel(unique(T.subject_id(y == 0))), numel(nombres));

%% ================= 1) ANALISIS DE LAS CARACTERISTICAS =================
fprintf('\n################  1) ANALISIS DE LAS CARACTERISTICAS (ajuste + validacion)  ################\n');
A = analizar(X, y, wPac, nombres);
disp(A);
writetable(A, fullfile(DIR_SALIDA, ['svm_analisis_caracteristicas' SUF '.csv']));
Xs = X; for j = 1:size(X,2), Xs(:,j) = winsor(X(:,j)); end
R = corr_pares(Xs);
fprintf('Pares de variables muy correlacionadas (|r| > %.2f):\n', MAX_CORR);
[i1, i2] = find(triu(abs(R) > MAX_CORR, 1));
if isempty(i1), fprintf('  ninguno\n'); end
for k = 1:numel(i1), fprintf('  %-22s %-22s r = %+.2f\n', nombres{i1(k)}, nombres{i2(k)}, R(i1(k), i2(k))); end
figura_analisis(A, R, nombres);

%% ================= 2) SVM CON VALIDACION CRUZADA =================
fprintf('\n################  2) SVM CON VALIDACION CRUZADA (%d grupos)  ################\n', K);
rng(SEMILLA);
pacs = unique(T.subject_id); grp = zeros(numel(pacs), 1);
for c = [0 1]                                   % grupos estratificados por clase del paciente
    pc = unique(T.subject_id(y == c)); pc = pc(~ismember(pc, pacs(grp > 0)));
    pc = pc(randperm(numel(pc)));
    [~, ia] = ismember(pc, pacs); grp(ia) = mod(0:numel(pc)-1, K)' + 1;
end
[~, ia] = ismember(T.subject_id, pacs); fold = grp(ia);

oof = nan(height(T), numel(LAMBDAS), numel(NUCLEOS)); oofLog = nan(height(T), 1); usadas = zeros(1, numel(nombres));
for f = 1:K
    tr = fold ~= f; te = fold == f;
    P = preparar(X(tr,:), y(tr), wPac(tr), nombres, esBin, MAX_FALTANTES, MIN_AUC_UNI, MAX_CORR, CUADRADOS);
    usadas(P.sel) = usadas(P.sel) + 1;
    Ztr0 = transformar(X(tr,:), P); Zte0 = transformar(X(te,:), P);
    if FORMA_P
        PC = pca_ajustar(Wf(tr,:), N_PCA);
        Ztr0 = [Ztr0 pca_aplicar(Wf(tr,:), PC)]; Zte0 = [Zte0 pca_aplicar(Wf(te,:), PC)];
    end
    c = pesos_clase(y(tr), wPac(tr));
    for n = 1:numel(NUCLEOS)
        Ztr = Ztr0; Zte = Zte0;
        if strcmp(NUCLEOS{n}, 'rbf')
            rng(SEMILLA + f); F = rff_crear(size(Ztr,2), N_RFF);
            Ztr = rff_aplicar(Ztr, F); Zte = rff_aplicar(Zte, F);
        end
        for l = 1:numel(LAMBDAS)
            wv = svm_l2(Ztr, 2*y(tr)-1, c, LAMBDAS(l));
            oof(te, l, n) = [Zte ones(sum(te),1)] * wv;
        end
    end
    bl = logit_simple(Ztr0, y(tr), c);
    oofLog(te) = [Zte0 ones(sum(te),1)] * bl;
    if FORMA_P
        fprintf('  ronda %d: %d variables (%d columnas) | PCA explica %.1f %% de la varianza de la forma\n', ...
                f, numel(P.sel), size(Ztr0,2), 100*PC.var_expl);
    else
        fprintf('  ronda %d: %d variables (%d columnas)\n', f, numel(P.sel), size(Ztr0,2));
    end
end

fprintf('\nAUC fuera de grupo (por ECG) segun nucleo y lambda:\n');
aucL = zeros(numel(LAMBDAS), numel(NUCLEOS));
for n = 1:numel(NUCLEOS)
    for l = 1:numel(LAMBDAS)
        aucL(l, n) = auc_w(oof(:, l, n), y, wPac);
        fprintf('  %-7s lambda %-8g AUC %.3f\n', NUCLEOS{n}, LAMBDAS(l), aucL(l, n));
    end
end
[aucSVM, kb] = max(aucL(:)); [lb, nb] = ind2sub(size(aucL), kb);
LAMBDA = LAMBDAS(lb); NUCLEO = NUCLEOS{nb}; s = oof(:, lb, nb);
aucRL = auc_w(oofLog, y, wPac);
aucF = arrayfun(@(f) auc_w(s(fold == f), y(fold == f), wPac(fold == f)), 1:K);
fprintf('\nMEJOR (%s): SVM %s (lambda %g): AUC %.3f (rondas: %s) | regresion logistica, mismas variables: %.3f\n', ...
        SUF(2:end), NUCLEO, LAMBDA, aucSVM, sprintf('%.3f ', aucF), aucRL);
fprintf('Referencias en validacion cruzada: score P + ECG 0,640 | score P + ECG hasta 3 anios 0,666 | SVM anterior 0,686\n');
fprintf('Variables usadas en las %d rondas:\n', K);
for j = find(usadas > 0), fprintf('  %-22s %d de %d rondas\n', nombres{j}, usadas(j), K); end
writetable(table(T.study_id, T.subject_id, y, s, 'VariableNames', {'study_id', 'subject_id', 'FA', 'salida_svm'}), ...
           fullfile(DIR_SALIDA, ['svm_cv_oof' SUF '.csv']));

%% ================= 3) UMBRALES DE RIESGO =================
fprintf('\n################  3) CLASIFICACION DE RIESGO POR ECG (predicciones fuera de grupo)  ################\n');
crit = struct('modo', CRITERIO_2CLASES, 'sens', SENS_OBJETIVO, 'prec', PREC_OBJETIVO);
[tAlto, t1, t2] = clasificar(s, y, wPac, crit, SENS_BAJO, ESPEC_ALTO);
figura_resultados(s, oofLog, y, wPac, tAlto, t1, t2);
TM = tabla_metricas(s, y, wPac, PREVALENCIAS);
writetable(TM, fullfile(DIR_SALIDA, ['svm_metricas_por_umbral' SUF '.csv']));

tAltoP = NaN; t1P = NaN; t2P = NaN; aucP = NaN;
if NIVEL_PACIENTE
    fprintf('\n################  3b) CLASIFICACION POR PACIENTE (promedio de sus ECG)  ################\n');
    [up, ~, g] = unique(T.subject_id);
    sP = accumarray(g, s, [], @mean); yP = accumarray(g, y, [], @max); wP = ones(numel(up), 1);
    nP = accumarray(g, 1);
    aucP = auc_w(sP, yP, wP);
    fprintf('Pacientes: %d (%d con FA) | ECG por paciente: mediana %d (1 a %d)\n', numel(up), sum(yP), median(nP), max(nP));
    fprintf('AUC por paciente: %.3f\n', aucP);
    [tAltoP, t1P, t2P] = clasificar(sP, yP, wP, crit, SENS_BAJO, ESPEC_ALTO);
    TMP = tabla_metricas(sP, yP, wP, PREVALENCIAS);
    writetable(TMP, fullfile(DIR_SALIDA, ['svm_metricas_por_umbral_pacientes' SUF '.csv']));
end

%% ================= 4) MODELO FINAL (congelado) =================
P = preparar(X, y, wPac, nombres, esBin, MAX_FALTANTES, MIN_AUC_UNI, MAX_CORR, CUADRADOS);
Z = transformar(X, P);
P.pca = [];
if FORMA_P, P.pca = pca_ajustar(Wf, N_PCA); Z = [Z pca_aplicar(Wf, P.pca)]; end
if strcmp(NUCLEO, 'rbf'), rng(SEMILLA); P.rff = rff_crear(size(Z,2), N_RFF); Z = rff_aplicar(Z, P.rff); end
P.w = svm_l2(Z, 2*y-1, pesos_clase(y, wPac), LAMBDA);
modelo_svm = struct('prep', P, 'lambda', LAMBDA, 'nucleo', NUCLEO, 'nombres', {nombres}, ...
    'VARS_P', {VARS_P}, 'VARS_BIN', {VARS_BIN}, 'USAR_ECG', USAR_ECG, 'COCIENTES', COCIENTES, ...
    'HORIZONTE_DIAS', HORIZONTE_DIAS, 'FORMA_P', FORMA_P, 'FORMA_LATIDO', FORMA_LATIDO, 'N_PCA', N_PCA, ...
    'SEGMENTO_PQ', SEGMENTO_PQ, 'SOLO_CONFIABLES', SOLO_CONFIABLES, 'version', VARIANTE, ...
    'MIN_AUC_UNI', MIN_AUC_UNI, 'CUADRADOS', CUADRADOS, 'USAR_INFORME', USAR_INFORME, 'USAR_QRST', USAR_QRST, 'USAR_DEMOG', USAR_DEMOG, ...
    'criterio_2clases', CRITERIO_2CLASES, 'sens_objetivo', SENS_OBJETIVO, ...
    'umbral_alto_2clases', tAlto, 'umbral_bajo', t1, 'umbral_alto', t2, ...
    'umbral_alto_2clases_pac', tAltoP, 'umbral_bajo_pac', t1P, 'umbral_alto_pac', t2P, ...
    'auc_cv', aucSVM, 'auc_cv_pac', aucP, 'fecha', datetime('now'));
ARCH_MOD = fullfile(DIR_SALIDA, ['modelo_svm_FA' SUF '.mat']);
save(ARCH_MOD, 'modelo_svm');
fprintf('\nModelo final guardado (congelado): %s\n', ARCH_MOD);
fprintf('Nucleo %s | variables: %s\n', NUCLEO, strjoin(nombres(P.sel), ', '));
fprintf('NO evaluar en la prueba hasta decidir la version final.\n');


%% ======================= funciones =======================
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

function [W, R, nomR] = cargar_forma(dirCar, etiqueta, sid, usarLatido)
% Une las partes de forma_P_<etiqueta>*.mat y las ordena segun sid (NaN si falta).
% usarLatido = false: forma de la ventana de la P (W); true: latido completo (Wl).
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

function PC = pca_ajustar(W, k)
% Componentes principales de la forma (con los datos de ajuste).
    PC.med = median(W, 1, 'omitnan'); PC.med(isnan(PC.med)) = 0;
    Z = W; for j = 1:size(W,2), z = Z(:,j); z(isnan(z)) = PC.med(j); Z(:,j) = z; end
    PC.mu = mean(Z, 1); PC.sd = std(Z, 0, 1); PC.sd(PC.sd == 0) = 1;
    Z = (Z - PC.mu) ./ PC.sd;
    [~, Sv, V] = svd(Z, 'econ');
    k = min(k, size(V,2)); PC.V = V(:, 1:k);
    sc = Z * PC.V; PC.esc = std(sc, 0, 1); PC.esc(PC.esc == 0) = 1;
    ev = diag(Sv).^2; PC.var_expl = sum(ev(1:k)) / sum(ev);
end
function F = pca_aplicar(W, PC)
    Z = W; for j = 1:size(W,2), z = Z(:,j); z(isnan(z)) = PC.med(j); Z(:,j) = z; end
    F = (((Z - PC.mu) ./ PC.sd) * PC.V) ./ PC.esc;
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
            tAlto = umbral_sens(s, y, ones(size(w)), crit.sens);   % contando ECG (como se informa)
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