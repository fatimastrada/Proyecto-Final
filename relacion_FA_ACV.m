%% relacion_FA_ACV.m
% Relacion entre la FA y el ACV con los datos de la tesis. Cuatro analisis:
%
%  A) ACV sin FA conocida: tienen "aurícula de FA"?  Se calcula el score de FA
%     (onda P + ECG) de cada ECG FUERA de muestra (validacion cruzada de 5
%     grupos: el score se arma sin los pacientes que se evaluan) y se compara
%     entre ACV (solo), FA,ACV, FA y sin evento.
%  B) Dentro de los pacientes con FA: que predice que DESPUES tengan un ACV?
%     FA sola contra FA,ACV con la FA antes del ACV. Se prueban el CHA2DS2-VASc
%     (puntaje clinico de referencia, sin ajustar), la clinica, la onda P + ECG
%     y la combinacion (validacion cruzada).
%  C) Orden de los eventos en el grupo FA,ACV (descriptivo).
%  D) Tipo de ACV: los ACV de pacientes con FA son mas a menudo EMBOLICOS?
%     (codigos CIE de diagnoses_icd: I63.4 / 434.1 = embolia cerebral).
%
% A y B usan solo ajuste + validacion (la particion de prueba no se toca).
% C y D no construyen ningun score: usan todos los pacientes.
%
% Entradas: caracteristicas_onda_P_v8_*.csv, Conjunto_final\comorbilidades_por_ecg.csv,
%           Excel\machine_measurements.csv, Excel\diagnoses_icd.csv
% Salida:   Score_onda_P\relacion_FA_ACV_*.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_COM   = fullfile(DIR_TESIS, 'Conjunto_final', 'comorbilidades_por_ecg.csv');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
RUTA_DX    = fullfile(DIR_TESIS, 'Excel', 'diagnoses_icd.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
K          = 5;
SEMILLA    = 11;
P_ENTRADA  = 0.05;
N_BOOT     = 1000;
% codigos CIE (prefijos) del tipo de ACV
ACV_EMBOLICO   = {["I634"], ["4341"]};                         % embolia cerebral
ACV_ISQUEMICO  = {["I63"], ["433","434","436"]};               % cualquier isquemico
ACV_HEMORRAGIA = {["I60","I61","I62"], ["430","431","432"]};
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
[~, k] = max([a.bytes]);
T0 = readtable(fullfile(a(k).folder, a(k).name), 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', a(k).name, height(T0));
T0 = T0(T0.fecha_inconsistente ~= 1, :);
Cm = readtable(RUTA_COM, 'TextType', 'string');
comorb = setdiff(Cm.Properties.VariableNames, {'study_id','subject_id','grupo','particion'}, 'stable');
[esta, pos] = ismember(T0.study_id, Cm.study_id);
for c = comorb, T0.(c{1}) = nan(height(T0), 1); T0.(c{1})(esta) = Cm.(c{1})(pos(esta)); end
o = detectImportOptions(RUTA_MM);
cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis'}, o.VariableNames, 'stable');
o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
mm = mm(ismember(mm.study_id, T0.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | (abs(x) > 5000)) = NaN; mm.(c{1}) = x; end
[esta, pos] = ismember(T0.study_id, mm.study_id);
for c = cm(2:end), T0.(['ecg_' c{1}]) = nan(height(T0),1); T0.(['ecg_' c{1}])(esta) = mm.(c{1})(pos(esta)); end
T0.cha2ds2vasc = cha2ds2vasc(T0);

% ajuste + validacion, con onda P, y los mismos grupos rotativos que cv_score_P.m
T = T0(T0.P_detectada == 1 & ismember(T0.particion, ["ajuste","validacion"]), :);
[~, ~, ip] = unique(T.subject_id); nE = accumarray(ip, 1); T.peso = 1 ./ nE(ip);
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
fprintf('ECG de ajuste + validacion con onda P: %d (%d pacientes)\n', height(T), numel(pac));
GR = ["Sin evento", "ACV", "FA", "FA,ACV"];

%% ================= A) RIESGO DE FA EN LOS ACV =================
fprintf('\n################  A) SCORE DE FA (fuera de muestra) SEGUN EL GRUPO  ################\n');
esF = ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]);
yF = double(ismember(T.grupo, ["FA", "FA,ACV"]));
[X, ~] = matriz(T, 'P+ECG');
T.score_FA = nan(height(T), 1); T.riesgo_FA_alto = nan(height(T), 1);
for f = 1:K
    tr = esF & T.fold ~= f;
    [sel, b] = eliminacion_atras(X(tr,:), yF(tr), T.peso(tr), P_ENTRADA);
    pts = max(1, round(b(2:end) / min(b(2:end))));
    corte = youden(X(tr, sel) * pts, yF(tr));
    te = T.fold == f;
    T.score_FA(te) = X(te, sel) * pts;
    T.riesgo_FA_alto(te) = double(T.score_FA(te) >= corte);
end
% un valor por paciente: mediana del score; riesgo alto si lo tiene en >= la mitad de sus ECG
[gp, sp, gg] = findgroups(T.subject_id, T.grupo);
Pa = table(sp, gg, splitapply(@median, T.score_FA, gp), splitapply(@mean, T.riesgo_FA_alto, gp) >= 0.5, ...
           'VariableNames', {'subject_id','grupo','score_FA','riesgo_alto'});
fprintf('%-12s %10s %12s %22s %18s\n', 'Grupo', 'pacientes', 'ECG', 'score FA mediana [RIC]', '% riesgo FA alto');
filasA = {};
for g = GR
    x = Pa.score_FA(Pa.grupo == g); r = Pa.riesgo_alto(Pa.grupo == g);
    q = cuantiles(x, [0.25 0.5 0.75]);
    fprintf('%-12s %10d %12d %14.0f [%g-%g] %17.1f%%\n', g, numel(x), sum(T.grupo == g), q(2), q(1), q(3), 100*mean(r));
    filasA(end+1, :) = {char(g), numel(x), sum(T.grupo == g), q(2), q(1), q(3), 100*mean(r)}; %#ok<SAGROW>
end
ref = Pa.grupo == "Sin evento";
fprintf('\nComparacion con sin evento (por paciente):\n');
for g = ["ACV", "FA,ACV", "FA"]
    m = Pa.grupo == g;
    s = [Pa.score_FA(m); Pa.score_FA(ref)]; y = [ones(sum(m),1); zeros(sum(ref),1)];
    [au, li, ls] = auc_ic(s, y, (1:numel(s))', N_BOOT);
    [OR, oli, ols, p] = odds_ratio(Pa.riesgo_alto(m), Pa.riesgo_alto(ref));
    fprintf('  %-7s AUC del score de FA %.3f (IC 95 %% %.3f-%.3f) | riesgo alto: OR %.2f (%.2f-%.2f), p %s\n', ...
            g, au, li, ls, OR, oli, ols, texto_p(p));
end
% ACV solo, segun la distancia al evento
fprintf('\nACV (solo) contra sin evento, segun la distancia del ECG al ACV (por ECG):\n');
VENT = [0 365; 365 1095; 1095 Inf];
for w = 1:size(VENT, 1)
    m = T.grupo == "ACV" & T.dias_al_evento >= VENT(w,1) & T.dias_al_evento < VENT(w,2);
    r0 = T.grupo == "Sin evento";
    s = [T.score_FA(m); T.score_FA(r0)]; y = [ones(sum(m),1); zeros(sum(r0),1)];
    fprintf('  %5g a %-5g dias: %5d ECG con ACV | AUC %.3f | riesgo alto %4.1f%% (sin evento %4.1f%%)\n', ...
            VENT(w,1), VENT(w,2), sum(m), auc_simple(s, y), 100*mean(T.riesgo_FA_alto(m)), 100*mean(T.riesgo_FA_alto(r0)));
end
writetable(cell2table(filasA, 'VariableNames', {'grupo','pacientes','ECG','score_FA_mediana','P25','P75','pct_riesgo_alto'}), ...
           fullfile(DIR_SALIDA, 'relacion_FA_ACV_A_score_FA_por_grupo.csv'));

%% ================= B) DENTRO DE LA FA: QUIEN TIENE DESPUES UN ACV =================
fprintf('\n################  B) PACIENTES CON FA: QUE PREDICE EL ACV POSTERIOR  ################\n');
D = T(T.grupo == "FA" | (T.grupo == "FA,ACV" & T.FA_antes_que_ACV == 1), :);
D.y = double(D.grupo == "FA,ACV");
fprintf('FA sola: %d ECG (%d pacientes) | FA y luego ACV: %d ECG (%d pacientes)\n', sum(D.y == 0), ...
        numel(unique(D.subject_id(D.y == 0))), sum(D.y == 1), numel(unique(D.subject_id(D.y == 1))));
% CHA2DS2-VASc (sin ajustar): por paciente, con IC por bootstrap de pacientes
[gp, sp] = findgroups(D.subject_id);
Pb = table(sp, splitapply(@max, D.y, gp), splitapply(@median, D.cha2ds2vasc, gp), ...
           'VariableNames', {'subject_id','y','cha'});
[au, li, ls] = auc_ic(Pb.cha, Pb.y, (1:height(Pb))', N_BOOT);
fprintf('CHA2DS2-VASc (sin ACV previo), por paciente: AUC %.3f (IC 95 %% %.3f-%.3f)\n', au, li, ls);
fprintf('  %-14s %10s %10s %14s\n', 'CHA2DS2-VASc', 'pacientes', 'con ACV', '% con ACV');
filasB = {};
for c = {[0 1], [2 3], [4 Inf]}
    m = Pb.cha >= c{1}(1) & Pb.cha <= c{1}(2);
    if isinf(c{1}(2)), et = sprintf('%d o mas', c{1}(1)); else, et = sprintf('%d a %d', c{1}); end
    fprintf('  %-14s %10d %10d %13.1f%%\n', et, sum(m), sum(Pb.y(m)), 100*mean(Pb.y(m)));
    filasB(end+1, :) = {['CHA2DS2-VASc ' et], sum(m), sum(Pb.y(m)), 100*mean(Pb.y(m))}; %#ok<SAGROW>
end
% modelos ajustados, por validacion cruzada
fprintf('\nValidacion cruzada (%d grupos; el score se arma con 4/5 y se evalua en 1/5):\n', K);
for var = {'Clinico', 'P+ECG', 'Clinico+P+ECG'}
    [X, nombres] = matriz(D, var{1});
    auc = nan(K, 1); elegidas = zeros(1, numel(nombres));
    for f = 1:K
        tr = D.fold ~= f; te = D.fold == f;
        if ~any(D.y(te) == 1), continue, end
        [sel, b] = eliminacion_atras(X(tr,:), D.y(tr), D.peso(tr), P_ENTRADA);
        if isempty(sel), auc(f) = 0.5; continue, end
        elegidas(sel) = elegidas(sel) + 1;
        pts = max(1, round(b(2:end) / min(b(2:end))));
        auc(f) = auc_simple(X(te, sel) * pts, D.y(te));
    end
    fprintf('  %-16s AUC %.3f +- %.3f | variables en >= %d rondas: %s\n', var{1}, mean(auc,'omitnan'), ...
            std(auc,'omitnan'), K-1, strjoin(nombres(elegidas >= K-1), ', '));
    filasB(end+1, :) = {['CV ' var{1}], NaN, NaN, mean(auc,'omitnan')}; %#ok<SAGROW>
end
writetable(cell2table(filasB, 'VariableNames', {'analisis','pacientes','con_ACV','valor'}), ...
           fullfile(DIR_SALIDA, 'relacion_FA_ACV_B_dentro_de_FA.csv'));

%% ================= C) ORDEN DE LOS EVENTOS =================
fprintf('\n################  C) ORDEN DE LOS EVENTOS EN FA,ACV (todos los pacientes)  ################\n');
P0 = T0(T0.grupo == "FA,ACV", :);
[~, iu] = unique(P0.subject_id); P0 = P0(iu, :);
fprintf('Pacientes FA,ACV: %d | FA antes del ACV: %d | ACV antes de la FA (o el mismo dia): %d | sin dato: %d\n', ...
        height(P0), sum(P0.FA_antes_que_ACV == 1), sum(P0.FA_antes_que_ACV == 0), sum(isnan(P0.FA_antes_que_ACV)));

%% ================= D) TIPO DE ACV =================
fprintf('\n################  D) TIPO DE ACV SEGUN LA PRESENCIA DE FA (todos los pacientes)  ################\n');
pacACV = unique(T0.subject_id(T0.grupo == "ACV")); pacFAACV = unique(T0.subject_id(T0.grupo == "FA,ACV"));
pacACV = setdiff(pacACV, pacFAACV);
fprintf('Leyendo diagnoses_icd (puede tardar)...\n');
o = detectImportOptions(RUTA_DX);
o.SelectedVariableNames = {'subject_id','icd_code','icd_version'};
o = setvartype(o, 'icd_code', 'string');
dx = readtable(RUTA_DX, o);
dx = dx(ismember(dx.subject_id, [pacACV; pacFAACV]), :);
dx.icd_code = upper(strrep(strtrim(dx.icd_code), '.', ''));
tiene = @(cods) (dx.icd_version == 10 & startsWith(dx.icd_code, cods{1})) | ...
                (dx.icd_version == 9  & startsWith(dx.icd_code, cods{2}));
pEmb = unique(dx.subject_id(tiene(ACV_EMBOLICO)));
pIsq = unique(dx.subject_id(tiene(ACV_ISQUEMICO)));
pHem = unique(dx.subject_id(tiene(ACV_HEMORRAGIA)));
filasD = {};
fprintf('%-12s %10s %16s %16s %22s\n', 'Grupo', 'pacientes', 'isquemico', 'hemorragico', 'embolico (% de isq.)');
gruposD = {'ACV (sin FA)', pacACV; 'FA,ACV', pacFAACV};
for r = 1:size(gruposD, 1)
    nom = gruposD{r,1}; p = gruposD{r,2};
    nI = sum(ismember(p, pIsq)); nH = sum(ismember(p, pHem)); nEm = sum(ismember(p, pEmb) & ismember(p, pIsq));
    fprintf('%-12s %10d %9d (%4.1f%%) %9d (%4.1f%%) %12d (%4.1f%%)\n', nom, numel(p), nI, 100*nI/numel(p), ...
            nH, 100*nH/numel(p), nEm, 100*nEm/max(nI,1));
    filasD(end+1, :) = {nom, numel(p), nI, nH, nEm, 100*nEm/max(nI,1)}; %#ok<SAGROW>
end
iA = pacACV(ismember(pacACV, pIsq)); iF = pacFAACV(ismember(pacFAACV, pIsq));
[OR, oli, ols, p] = odds_ratio(double(ismember(iF, pEmb)), double(ismember(iA, pEmb)));
fprintf('ACV isquemico embolico, FA,ACV contra ACV sin FA: OR %.2f (IC 95 %% %.2f-%.2f), p %s\n', OR, oli, ols, texto_p(p));
[OR, oli, ols, p] = odds_ratio(double(ismember(pacFAACV, pHem)), double(ismember(pacACV, pHem)));
fprintf('ACV hemorragico,           FA,ACV contra ACV sin FA: OR %.2f (IC 95 %% %.2f-%.2f), p %s\n', OR, oli, ols, texto_p(p));
fprintf('(un paciente puede tener codigos de mas de un tipo en distintas internaciones)\n');
writetable(cell2table(filasD, 'VariableNames', {'grupo','pacientes','isquemico','hemorragico','embolico','pct_embolico_de_isquemicos'}), ...
           fullfile(DIR_SALIDA, 'relacion_FA_ACV_D_tipo_ACV.csv'));
fprintf('\nGuardado en %s\n', DIR_SALIDA);


%% ======================= FUNCIONES =======================
function [au, li, ls] = auc_ic(s, y, ~, B)
% AUC con IC 95 % por bootstrap (cada fila es un paciente)
    au = auc_simple(s, y); n = numel(s); v = nan(B, 1);
    i1 = find(y == 1); i0 = find(y == 0);
    for r = 1:B
        j = [i1(randi(numel(i1), numel(i1), 1)); i0(randi(numel(i0), numel(i0), 1))];
        v(r) = auc_simple(s(j), y(j));
    end
    q = cuantiles(v, [0.025 0.975]); li = q(1); ls = q(2); %#ok<NASGU>
end

function [OR, li, ls, p] = odds_ratio(a, b)
% OR de tener la caracteristica (1) en el grupo a respecto del grupo b, IC de Woolf
% (con 0,5 sumado a cada casilla si alguna es 0) y p de chi cuadrado
    a = a(~isnan(a)); b = b(~isnan(b));
    n11 = sum(a == 1); n10 = sum(a == 0); n01 = sum(b == 1); n00 = sum(b == 0);
    O = [n11 n10; n01 n00];
    c = O; if any(c(:) == 0), c = c + 0.5; end
    OR = (c(1,1) * c(2,2)) / (c(1,2) * c(2,1));
    se = sqrt(sum(1 ./ c(:)));
    li = exp(log(OR) - 1.96 * se); ls = exp(log(OR) + 1.96 * se);
    if any(sum(O, 1) == 0) || any(sum(O, 2) == 0), p = NaN; return, end
    E = sum(O, 2) * sum(O, 1) / sum(O(:));
    p = erfc(sqrt(sum((O(:) - E(:)).^2 ./ E(:)) / 2));
end

function s = texto_p(p)
    if isnan(p), s = '-'; elseif p < 0.001, s = '<0,001'; else, s = sprintf('%.3f', p); end
end

function q = cuantiles(x, p)
    x = sort(x(~isnan(x))); n = numel(x); q = nan(size(p));
    if n == 0, return, end
    for k = 1:numel(p)
        pos = p(k) * (n - 1) + 1; i = floor(pos); f = pos - i;
        if i >= n, q(k) = x(n); else, q(k) = x(i) + f * (x(i+1) - x(i)); end
    end
end

function s = cha2ds2vasc(T)
% CHA2DS2-VASc sin el antecedente de ACV/AIT (el ACV es el evento)
    ed = T.edad_ecg;
    s = double(T.insuf_cardiaca == 1) + double(T.hipertension == 1) + 2*double(ed >= 75) + ...
        double(T.diabetes == 1) + double(T.cardiopatia_isquemica == 1 | T.enf_vascular_perif == 1) + ...
        double(ed >= 65 & ed < 75) + double(T.gender == "F");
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
    v = unique(s(~isnan(s)));
    ok = ~isnan(s); s = s(ok); y = y(ok);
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