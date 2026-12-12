%% guardar_score_FA_prueba_nueva.m
% Calcula el PUNTAJE del score de FA (onda P + ECG) de cada ECG de la prueba
% nueva y lo guarda en un CSV, para la comparacion pareada con el clasificador
% SVM (evaluar_svm_prueba_nueva.m, SCORE_CSV).
%
% Usa los PUNTOS del score congelado (los que imprimio la evaluacion del score en
% la prueba nueva) y las mismas definiciones de las variables que cv_score_P.m
% (vars_P y vars_ECG). Un dato faltante no suma puntos (igual que en el score).
%
% CONTROL: al final reproduce los resultados que dio el score en la prueba nueva
% (3834 ECG, AUC 0.614, con >= 7 puntos: VP 891 y FP 274). Si no coinciden, los
% puntos o las definiciones no son los mismos: no usar el CSV.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
ARCH_SAL   = fullfile(DIR_SALIDA, 'score_FA_prueba_nueva.csv');

% Puntos del score de FA (copiados de la salida de la evaluacion en la prueba nueva)
PUNTOS = struct( ...
    'dur_hasta_90',    3, 'dur_91_100',      1, 'dur_121_140',    2, 'dur_mas_140',  3, ...
    'voltI_menor_005', 8, 'voltI_005_010',   1, ...
    'PTFV1_4000_6000', 2, 'PTFV1_mas_6000',  2, ...
    'eje_menor_0',     3, 'disp_60_o_mas',   1, ...
    'QRS_120_o_mas',   2, 'QRS_100_119',     2, 'QTc_mayor_460',  4);
CORTE = 7;

% Valores que dio el score en la prueba nueva (para el control)
CTRL_N = 3834; CTRL_AUC = 0.614; CTRL_VP = 891; CTRL_FP = 274;
%% =============================================================

a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
a = a(contains({a.name}, 'prueba_nueva'));
[~, k] = max([a.bytes]); arch = fullfile(a(k).folder, a(k).name);
T = readtable(arch, 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', a(k).name, height(T));

% mismos filtros que la evaluacion del score
if ismember('fecha_inconsistente', T.Properties.VariableNames), T = T(T.fecha_inconsistente ~= 1, :); end
T = T(T.P_detectada == 1 & ismember(T.grupo, ["FA", "FA,ACV", "Sin evento"]), :);
y = double(ismember(T.grupo, ["FA", "FA,ACV"]));
fprintf('ECG con P detectada, FA o sin evento: %d (%d con FA, %d sin evento)\n', height(T), sum(y), sum(y == 0));

% mediciones del equipo (igual que cv_score_P.m)
o = detectImportOptions(RUTA_MM);
cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis'}, o.VariableNames, 'stable');
o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | abs(x) > 5000) = NaN; mm.(c{1}) = x; end
[esta, pos] = ismember(T.study_id, mm.study_id);
for c = cm(2:end), T.(['ecg_' c{1}]) = nan(height(T),1); T.(['ecg_' c{1}])(esta) = mm.(c{1})(pos(esta)); end

% variables por categorias (definiciones de cv_score_P.m)
dur = T.dur_P_ms; vI = T.volt_I_mV; ptf = T.PTFV1_uVms; eje = T.eje_P_calc; dis = T.dispersion_ms;
QRS = T.ecg_qrs_end - T.ecg_qrs_onset;
QTc = (T.ecg_t_end - T.ecg_qrs_onset) ./ sqrt(T.ecg_rr_interval / 1000);   % Bazett
V = struct( ...
    'dur_hasta_90',    dur <= 90, ...
    'dur_91_100',      dur > 90 & dur <= 100, ...
    'dur_121_140',     dur > 120 & dur <= 140, ...
    'dur_mas_140',     dur > 140, ...
    'voltI_menor_005', vI < 0.05, ...
    'voltI_005_010',   vI >= 0.05 & vI < 0.10, ...
    'PTFV1_4000_6000', ptf > 4000 & ptf <= 6000, ...
    'PTFV1_mas_6000',  ptf > 6000, ...
    'eje_menor_0',     eje < 0, ...
    'disp_60_o_mas',   dis >= 60, ...
    'QRS_120_o_mas',   QRS >= 120, ...
    'QRS_100_119',     QRS >= 100 & QRS < 120, ...
    'QTc_mayor_460',   QTc > 460);

puntos = zeros(height(T), 1);
for f = fieldnames(PUNTOS)'
    puntos = puntos + PUNTOS.(f{1}) * double(V.(f{1}));
end

% ---------------- control contra la evaluacion del score ----------------
auc = auc_simple(puntos, y);
VP = sum(puntos >= CORTE & y == 1); FP = sum(puntos >= CORTE & y == 0);
fprintf('\nCONTROL (tiene que coincidir con la evaluacion del score en la prueba nueva):\n');
fprintf('  ECG:            %5d  (esperado %d)\n', height(T), CTRL_N);
fprintf('  AUC:            %.3f  (esperado %.3f)\n', auc, CTRL_AUC);
fprintf('  >= %d puntos: VP %d (esperado %d) | FP %d (esperado %d)\n', CORTE, VP, CTRL_VP, FP, CTRL_FP);
ok = height(T) == CTRL_N && abs(auc - CTRL_AUC) < 0.002 && VP == CTRL_VP && FP == CTRL_FP;
if ok
    fprintf('  -> COINCIDE: el puntaje es el mismo que el del score.\n');
else
    fprintf(2, '  -> NO COINCIDE: revisar los puntos y las definiciones antes de usar el CSV.\n');
end

% resumen en los ECG hasta 3 anios (los que usa el clasificador)
cerca = y == 0 | T.dias_al_evento <= 1095;
fprintf('\nECG hasta 3 anios (mismo conjunto que el clasificador): %d | AUC del score %.3f\n', ...
        sum(cerca), auc_simple(puntos(cerca), y(cerca)));

S = table(T.study_id, T.subject_id, T.grupo, T.dias_al_evento, puntos, ...
    'VariableNames', {'study_id', 'subject_id', 'grupo', 'dias_al_evento', 'score_FA'});
writetable(S, ARCH_SAL);
fprintf('\nGuardado: %s (%d ECG)\n', ARCH_SAL, height(S));
fprintf('En evaluar_svm_prueba_nueva.m: SCORE_CSV = ''%s''; COL_SCORE = ''score_FA''; CORTE_SCORE = %d;\n', ARCH_SAL, CORTE);


%% ======================= funciones =======================
function a = auc_simple(s, y)
% Igual que cv_score_P.m (sin ponderar), para reproducir el AUC del score.
    v = unique(s);
    np = arrayfun(@(t) sum(s == t & y == 1), v); nn = arrayfun(@(t) sum(s == t & y == 0), v);
    a = sum(np .* (cumsum(nn) - nn + nn/2)) / (sum(np) * sum(nn));
end