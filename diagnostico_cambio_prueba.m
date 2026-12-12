%% diagnostico_cambio_prueba.m
% DIAGNOSTICO de la caida del clasificador SVM entre el desarrollo (ajuste +
% validacion) y la prueba nueva. NO modifica el modelo ni lo reentrena: solo
% compara los dos conjuntos con el modelo congelado.
%
% Responde tres preguntas:
%   1) POBLACION: los dos conjuntos tienen pacientes parecidos? (ECG por paciente,
%      FA,ACV, distancia al evento, edad/sexo si estan en el CSV)
%   2) MEDICIONES: cada variable que usa el modelo tiene valores parecidos en los
%      dos conjuntos, dentro de cada grupo (FA / sin evento)? Diferencia
%      estandarizada (SMD) y si la variable sigue separando (AUC) en la prueba.
%        - si cambia IGUAL en FA y en sin evento -> probable diferencia de
%          medicion o procesamiento (filtro, delineacion, equipo);
%        - si cambia solo en FA -> los casos de FA de la prueba son distintos.
%   3) SALIDA DE LA SVM: cuanto se corrio la salida en cada grupo y que variables
%      explican ese corrimiento (modelo lineal: aporte = peso x cambio medio).
%
% Salidas: Score_onda_P\diag_cambio_variables_<VERSION>.csv
%          Score_onda_P\diag_cambio_aportes_<VERSION>.csv
clear; clc; close all;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
VERSION    = 'latido';
ARCH_MOD   = fullfile(DIR_SALIDA, ['modelo_svm_FA_' VERSION '.mat']);
SMD_GRANDE = 0.20;   % diferencia estandarizada a partir de la cual se considera un cambio relevante
N_MOSTRAR  = 15;     % variables a mostrar en cada lista
%% =============================================================

load(ARCH_MOD, 'modelo_svm'); M = modelo_svm; P = M.prep;
latido = isfield(M, 'FORMA_LATIDO') && M.FORMA_LATIDO;
pq     = isfield(M, 'SEGMENTO_PQ') && M.SEGMENTO_PQ;
fprintf('Modelo: %s (nucleo %s, umbral 2 clases %.3f)\n\n', ARCH_MOD, M.nucleo, M.umbral_alto_2clases);

[Td, yd] = cargar_conjunto(DIR_CAR, 'desarrollo', M);
[Tt, yt] = cargar_conjunto(DIR_CAR, 'prueba_nueva', M);

[Xd, Wd] = caracteristicas(Td, M, DIR_CAR, RUTA_MM, 'original', latido, pq);
[Xt, Wt] = caracteristicas(Tt, M, DIR_CAR, RUTA_MM, 'prueba_nueva', latido, pq);

%% ================= 1) POBLACION =================
fprintf('\n################  1) POBLACION  ################\n');
poblacion(Td, yd, 'Desarrollo');
poblacion(Tt, yt, 'Prueba nueva');
fprintf('  Forma disponible: desarrollo %.1f %% | prueba %.1f %%\n', ...
        100*mean(~all(isnan(Wd), 2)), 100*mean(~all(isnan(Wt), 2)));

%% ================= 2) MEDICIONES (variables que usa el modelo) =================
fprintf('\n################  2) MEDICIONES: desarrollo vs prueba nueva, dentro de cada grupo  ################\n');
sel = P.sel; nv = numel(sel);
nom = M.nombres(sel)';
falD = zeros(nv,1); falT = falD; mdFA = falD; mtFA = falD; mdSE = falD; mtSE = falD;
smdFA = falD; smdSE = falD; aucD = falD; aucT = falD;
for k = 1:nv
    xd = Xd(:, sel(k)); xt = Xt(:, sel(k));
    falD(k) = 100*mean(isnan(xd)); falT(k) = 100*mean(isnan(xt));
    cd = min(max(xd, P.lo(k)), P.hi(k)); ct = min(max(xt, P.lo(k)), P.hi(k));   % mismo recorte que el modelo
    mdFA(k) = median(xd(yd == 1), 'omitnan'); mtFA(k) = median(xt(yt == 1), 'omitnan');
    mdSE(k) = median(xd(yd == 0), 'omitnan'); mtSE(k) = median(xt(yt == 0), 'omitnan');
    smdFA(k) = smd(cd(yd == 1), ct(yt == 1)); smdSE(k) = smd(cd(yd == 0), ct(yt == 0));
    okd = ~isnan(xd); okt = ~isnan(xt);
    a = auc_w(xd(okd), yd(okd), ones(sum(okd),1)); b = auc_w(xt(okt), yt(okt), ones(sum(okt),1));
    if a < 0.5, a = 1 - a; b = 1 - b; end                 % misma orientacion en los dos conjuntos
    aucD(k) = a; aucT(k) = b;
end
tipo = strings(nv, 1);
for k = 1:nv
    gFA = abs(smdFA(k)) >= SMD_GRANDE; gSE = abs(smdSE(k)) >= SMD_GRANDE;
    if gFA && gSE && sign(smdFA(k)) == sign(smdSE(k)), tipo(k) = "medicion (ambos grupos)";
    elseif gFA && ~gSE, tipo(k) = "solo en FA";
    elseif gSE && ~gFA, tipo(k) = "solo en sin evento";
    elseif gFA && gSE, tipo(k) = "ambos, en sentidos opuestos";
    else, tipo(k) = "";
    end
end
D = table(string(nom), round(falD,1), round(falT,1), mdFA, mtFA, round(smdFA,2), mdSE, mtSE, round(smdSE,2), ...
          round(aucD,3), round(aucT,3), tipo, ...
    'VariableNames', {'variable', 'falta_desarrollo_pct', 'falta_prueba_pct', 'mediana_FA_desarrollo', 'mediana_FA_prueba', ...
                      'SMD_FA', 'mediana_SE_desarrollo', 'mediana_SE_prueba', 'SMD_sin_evento', ...
                      'AUC_desarrollo', 'AUC_prueba', 'tipo_de_cambio'});
[~, o] = sort(max(abs(smdFA), abs(smdSE)), 'descend'); D = D(o, :);
fprintf('SMD = (media prueba - media desarrollo) / DE; |SMD| >= %.2f se marca como cambio relevante.\n', SMD_GRANDE);
fprintf('Variables con mas cambio (de %d que usa el modelo):\n', nv);
disp(D(1:min(N_MOSTRAR, height(D)), :));
fprintf('Variables con cambio relevante: %d en ambos grupos (medicion), %d solo en FA, %d solo en sin evento\n', ...
        sum(D.tipo_de_cambio == "medicion (ambos grupos)"), sum(D.tipo_de_cambio == "solo en FA"), ...
        sum(D.tipo_de_cambio == "solo en sin evento"));
caida = D(D.AUC_desarrollo - D.AUC_prueba >= 0.03, :);
fprintf('Variables que separan peor en la prueba (AUC baja 0,03 o mas): %d\n', height(caida));
if height(caida) > 0
    for k = 1:min(N_MOSTRAR, height(caida))
        fprintf('  %-22s AUC %.3f -> %.3f\n', caida.variable(k), caida.AUC_desarrollo(k), caida.AUC_prueba(k));
    end
end
writetable(D, fullfile(DIR_SALIDA, ['diag_cambio_variables_' VERSION '.csv']));

%% ================= 3) SALIDA DE LA SVM Y QUE LA MUEVE =================
fprintf('\n################  3) SALIDA DE LA SVM: corrimiento y aportes  ################\n');
Zd = transformar(Xd, P); Zt = transformar(Xt, P);
if M.FORMA_P, Zd = [Zd pca_aplicar(Wd, P.pca)]; Zt = [Zt pca_aplicar(Wt, P.pca)]; end
if strcmp(M.nucleo, 'rbf')
    fprintf('El modelo usa nucleo rbf: los aportes por variable no se pueden separar. Solo se compara la salida.\n');
    sd = [rff_aplicar(Zd, P.rff) ones(size(Zd,1),1)] * P.w; st = [rff_aplicar(Zt, P.rff) ones(size(Zt,1),1)] * P.w;
else
    sd = [Zd ones(size(Zd,1),1)] * P.w; st = [Zt ones(size(Zt,1),1)] * P.w;
end
t = M.umbral_alto_2clases;
fprintf('(en el desarrollo la salida es la del modelo final, entrenado con esos mismos datos: es algo optimista)\n');
fprintf('                       media FA   media sin evento   separacion   %% FA sobre umbral   %% sin evento sobre umbral\n');
fprintf('  Desarrollo         %8.3f   %16.3f   %10.3f   %17.1f   %24.1f\n', mean(sd(yd==1)), mean(sd(yd==0)), ...
        mean(sd(yd==1)) - mean(sd(yd==0)), 100*mean(sd(yd==1) >= t), 100*mean(sd(yd==0) >= t));
fprintf('  Prueba nueva       %8.3f   %16.3f   %10.3f   %17.1f   %24.1f\n', mean(st(yt==1)), mean(st(yt==0)), ...
        mean(st(yt==1)) - mean(st(yt==0)), 100*mean(st(yt==1) >= t), 100*mean(st(yt==0) >= t));
fprintf('  Corrimiento        %+8.3f   %+16.3f\n', mean(st(yt==1)) - mean(sd(yd==1)), mean(st(yt==0)) - mean(sd(yd==0)));
fprintf('  -> si baja la media de FA y no la de sin evento, caen los VP: eso explica la menor sensibilidad.\n');

if ~strcmp(M.nucleo, 'rbf')
    lab = etiquetas(P, size(Zd,2));
    base = regexprep(lab, '(\^2| \(falta\))$', '');
    base(startsWith(base, 'forma_PC')) = {'forma (PCA)'};
    w = P.w(1:end-1)';
    aFA = w .* (mean(Zt(yt==1,:), 1) - mean(Zd(yd==1,:), 1));
    aSE = w .* (mean(Zt(yt==0,:), 1) - mean(Zd(yd==0,:), 1));
    [ub, ~, g] = unique(base, 'stable');
    AFA = accumarray(g(:), aFA(:)); ASE = accumarray(g(:), aSE(:));
    A = table(string(ub(:)), round(AFA,4), round(ASE,4), round(AFA - ASE,4), ...
        'VariableNames', {'variable', 'aporte_FA', 'aporte_sin_evento', 'aporte_a_la_separacion'});
    [~, o] = sort(abs(A.aporte_a_la_separacion), 'descend'); A = A(o, :);
    fprintf('\nAporte de cada variable al corrimiento de la salida (peso x cambio medio):\n');
    fprintf('  aporte_a_la_separacion < 0 = esa variable acerca FA y sin evento en la prueba (empeora la separacion)\n');
    disp(A(1:min(N_MOSTRAR, height(A)), :));
    fprintf('Suma: FA %+.3f | sin evento %+.3f | separacion %+.3f\n', sum(AFA), sum(ASE), sum(AFA) - sum(ASE));
    writetable(A, fullfile(DIR_SALIDA, ['diag_cambio_aportes_' VERSION '.csv']));
end

% sensibilidad en la prueba segun la distancia al evento
fprintf('\nSensibilidad en la prueba segun la distancia al evento (umbral %.3f):\n', t);
lim = [0 365 1095];
for b = 1:numel(lim)-1
    en = yt == 1 & Tt.dias_al_evento >= lim(b) & Tt.dias_al_evento < lim(b+1);
    ed = yd == 1 & Td.dias_al_evento >= lim(b) & Td.dias_al_evento < lim(b+1);
    fprintf('  %4d a %4d dias: prueba %5.1f %% (%d ECG) | desarrollo %5.1f %% (%d ECG)\n', lim(b), lim(b+1), ...
            100*mean(st(en) >= t), sum(en), 100*mean(sd(ed) >= t), sum(ed));
end

% figura
figure('Name', 'Diagnostico: desarrollo vs prueba nueva', 'Color', 'w', 'Position', [80 80 1250 460]);
subplot(1, 2, 1); hold on
histogram(sd(yd==1), 50, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.84 0.37 0], 'LineWidth', 1.5);
histogram(st(yt==1), 50, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.84 0.37 0], 'LineWidth', 1.5, 'LineStyle', '--');
histogram(sd(yd==0), 50, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.2 0.35 0.65], 'LineWidth', 1.5);
histogram(st(yt==0), 50, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.2 0.35 0.65], 'LineWidth', 1.5, 'LineStyle', '--');
xline(t, '-k', 'umbral'); box off
legend({'FA desarrollo', 'FA prueba', 'Sin evento desarrollo', 'Sin evento prueba'}, 'Location', 'northwest'); legend boxoff
xlabel('Salida de la SVM'); ylabel('Proporcion de ECG'); title('Salida del clasificador en cada conjunto');
subplot(1, 2, 2);
n = min(N_MOSTRAR, height(D));
barh([D.SMD_FA(1:n) D.SMD_sin_evento(1:n)]); hold on
xline(SMD_GRANDE, '--k'); xline(-SMD_GRANDE, '--k');
set(gca, 'YTick', 1:n, 'YTickLabel', strrep(D.variable(1:n), '_', ' '), 'YDir', 'reverse'); box off
legend({'FA', 'Sin evento'}, 'Location', 'southeast'); legend boxoff
xlabel('Diferencia estandarizada (prueba - desarrollo)'); title('Variables que mas cambiaron');
fprintf('\nListo. Tablas en %s\n', DIR_SALIDA);


%% ======================= funciones =======================
function [T, y] = cargar_conjunto(dirCar, cual, M)
    a = dir(fullfile(dirCar, 'caracteristicas_onda_P_v8_*.csv'));
    if strcmp(cual, 'prueba_nueva'), a = a(contains({a.name}, 'prueba_nueva'));
    else, a = a(~contains({a.name}, 'prueba_nueva')); end
    [~, ka] = max([a.bytes]); T = readtable(fullfile(a(ka).folder, a(ka).name), 'TextType', 'string');
    if strcmp(cual, 'desarrollo'), T = T(ismember(T.particion, ["ajuste", "validacion"]), :); end
    if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
    T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
    y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
    if isfinite(M.HORIZONTE_DIAS)
        q = ~(y == 1 & T.dias_al_evento > M.HORIZONTE_DIAS); T = T(q, :); y = y(q);
    end
    if isfield(M, 'SOLO_CONFIABLES') && M.SOLO_CONFIABLES && ismember('delin_baja_conf', T.Properties.VariableNames)
        q = T.delin_baja_conf ~= 1; T = T(q, :); y = y(q);
    end
    fprintf('%-12s %s -> %d ECG\n', cual, a(ka).name, height(T));
end

function [X, Wf] = caracteristicas(T, M, dirCar, rutaMM, etiqueta, latido, pq)
% Arma las variables en el mismo orden que el modelo (NaN si falta alguna).
    [X0, nom0, esB0] = armar_X(T, M.VARS_P, M.VARS_BIN, M.USAR_ECG, rutaMM, pq);
    if M.COCIENTES, [X0, nom0] = agregar_cocientes(X0, nom0, esB0); end
    Wf = [];
    if M.FORMA_P
        [Wf, Rf, nomRf] = cargar_forma(dirCar, etiqueta, T.study_id, latido);
        usar = ~strcmp(nomRf, 'n_latidos'); X0 = [X0 Rf(:, usar)]; nom0 = [nom0 nomRf(usar)];
    end
    X = nan(height(T), numel(M.nombres));
    [esta, pos] = ismember(M.nombres, nom0); X(:, esta) = X0(:, pos(esta));
end

function poblacion(T, y, nombre)
    [~, ~, ip] = unique(T.subject_id);
    nFA = numel(unique(T.subject_id(y == 1))); nSE = numel(unique(T.subject_id(y == 0)));
    fprintf('%-13s %6d ECG de %5d pacientes | FA: %.1f %% de los ECG | ECG por paciente con FA: %.2f | sin evento: %.2f\n', ...
            nombre, height(T), max(ip), 100*mean(y), sum(y == 1)/max(nFA,1), sum(y == 0)/max(nSE,1));
    fprintf('%-13s FA,ACV: %.1f %% de los ECG con FA | dias al evento (FA): mediana %.0f (P25 %.0f - P75 %.0f)\n', '', ...
            100*mean(T.grupo(y == 1) == "FA,ACV"), median(T.dias_al_evento(y == 1), 'omitnan'), ...
            prctile_s(T.dias_al_evento(y == 1), 25), prctile_s(T.dias_al_evento(y == 1), 75));
    for v = {'edad_ecg', 'edad', 'anchor_age'}
        if ismember(v{1}, T.Properties.VariableNames)
            x = double(T.(v{1}));
            fprintf('%-13s %s: mediana FA %.0f | sin evento %.0f\n', '', v{1}, median(x(y==1),'omitnan'), median(x(y==0),'omitnan'));
            break
        end
    end
    if ismember('gender', T.Properties.VariableNames)
        fprintf('%-13s hombres: FA %.1f %% | sin evento %.1f %%\n', '', 100*mean(T.gender(y==1) == "M"), 100*mean(T.gender(y==0) == "M"));
    end
    if ismember('delin_baja_conf', T.Properties.VariableNames)
        fprintf('%-13s delineacion de baja confianza: FA %.1f %% | sin evento %.1f %%\n', '', ...
                100*mean(T.delin_baja_conf(y==1) == 1), 100*mean(T.delin_baja_conf(y==0) == 1));
    end
end

function d = smd(a, b)
% Diferencia estandarizada de medias (b - a) / DE combinada, sin NaN.
    a = a(~isnan(a)); b = b(~isnan(b));
    if numel(a) < 10 || numel(b) < 10, d = NaN; return, end
    s = sqrt((var(a) + var(b)) / 2); if s == 0, d = 0; return, end
    d = (mean(b) - mean(a)) / s;
end

function lab = etiquetas(P, nCol)
% Nombre de cada columna de la matriz que entra a la SVM (mismo orden que transformar).
    lab = {};
    for k = 1:numel(P.sel)
        lab{end+1} = P.nombres{k}; %#ok<AGROW>
        if P.cuad && ~P.esBin(k), lab{end+1} = [P.nombres{k} '^2']; end %#ok<AGROW>
        if P.indFalt(k), lab{end+1} = [P.nombres{k} ' (falta)']; end %#ok<AGROW>
    end
    for c = 1:(nCol - numel(lab)), lab{end+1} = sprintf('forma_PC%d', c); end %#ok<AGROW>
end

function q = prctile_s(x, p)
    x = sort(x(~isnan(x))); if isempty(x), q = NaN; return, end
    q = x(max(1, min(numel(x), round(p/100 * numel(x)))));
end

% ---- mismas funciones que clasificador_svm_FA.m ----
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
        q = load(fullfile(a(k).folder, a(k).name), vars{:});
        if usarLatido, Wq = q.Wl; else, Wq = q.W; end
        S = [S; q.study_id]; Wa = [Wa; reshape(double(Wq), size(Wq,1), [])]; Ra = [Ra; q.Rm]; %#ok<AGROW>
        nomR = q.nomR;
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