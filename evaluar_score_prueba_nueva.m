%% evaluar_score_prueba_nueva.m
% COPIA de score_onda_P.m ya configurada para evaluar el score de FA CONGELADO
% (modelo_score_P.mat, corte >= 7, categorias 4 y 9) en la PRUEBA NUEVA:
% pacientes nunca usados para construir ni elegir el score.
%   - FASE fija en 'prueba': NO rehace el modelo, solo lo aplica.
%   - Lee el caracteristicas_onda_P_v8_prueba_nueva_*.csv (calcular_caracteristicas_prueba_nueva.m).
%   - Evalua solo FA (la prueba nueva no tiene grupo ACV).
%   - Guarda Score_onda_P\score_FA_prueba_nueva_por_puntaje.csv (no pisa la prueba original).
% Correrlo UNA sola vez e informar el resultado tal como sale.
%
%% score_onda_P.m
% Score de puntos de la onda P para predecir FA y ACV (un score por evento).
%
%   FASE = 'validacion'  (se corre todas las veces que haga falta)
%     1) AJUSTE: regresion logistica con las morfologias de la onda P
%        (variables 0/1), con eliminacion hacia atras: quedan solo las que
%        aumentan el riesgo (coeficiente > 0) con p < 0,05.
%     2) Los coeficientes se pasan a PUNTOS enteros: cada coeficiente se
%        divide por el menor de los que quedaron y se redondea.
%     3) VALIDACION: AUC del score, comparado con el MVP original, y eleccion
%        de la duracion (script o equipo) y del punto de corte (Youden).
%     4) Guarda el modelo congelado en modelo_score_P.mat.
%   FASE = 'prueba'  (UNA sola vez, al final, con el modelo ya congelado)
%     Aplica el modelo guardado a la particion de PRUEBA: AUC con IC 95 %
%     (bootstrap por paciente), sensibilidad y especificidad en el corte,
%     tabla de puntos y comparacion con el MVP. No cambia nada del modelo.
%
% Eventos: FA = grupos FA y FA,ACV ; ACV = grupos ACV y FA,ACV.
% Comparacion: contra los pacientes SIN EVENTO.
% Varios ECG por paciente: en el AJUSTE de los pesos cada ECG pesa
% 1 / (ECG de su paciente), asi cada paciente pesa lo mismo. Los RESULTADOS
% se informan en cantidad de REGISTROS (ECG): verdaderos y falsos positivos y
% negativos, sensibilidad y precision para cada punto de corte del score
% ("de 100 registros con X puntos o mas, N tuvieron FA").
% Un indicador sin dato (NaN, p. ej. PTFV1 no evaluable) cuenta como 0 puntos.
%
% Entrada: el CSV de calcular_caracteristicas_P.m (version v8, con la
% columna particion). Solo usa funciones basicas de MATLAB (sin toolboxes).
clear; clc;

%% ======================= CONFIGURACION =======================
FASE       = 'prueba';          % FIJO: solo evalua el modelo congelado (no lo rehace)
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
ARCH_CAR   = '';                % '' = el caracteristicas_onda_P_v8_*.csv mas reciente
DIR_SALIDA = fullfile(DIR_TESIS, 'Score_onda_P');
ARCH_MODELO = fullfile(DIR_SALIDA, 'modelo_score_P.mat');
P_ENTRADA  = 0.05;              % p maximo para que una variable quede en el score
N_BOOT     = 1000;              % bootstrap por paciente (solo en prueba)
CORTE_FA   = 7;                 % fijado en validacion ([] = corte de Youden)
CORTE_ACV  = 1;                 %      (fijarlo ANTES de la prueba, mirando la tabla de validacion)
CATEG_FA   = [4 9];             % categorias de riesgo: bajo < 4 | intermedio 4-8 | alto >= 9
CATEG_ACV  = [1 2];
% Particion donde se evalua en FASE = 'prueba':
%   "prueba"       = la prueba original (conjunto_particiones.csv)
%   "prueba_nueva" = pacientes nunca usados (armar_prueba_nueva.m). En ese caso poner en
%                    ARCH_CAR el CSV de caracteristicas de la prueba nueva; solo se evalua FA.
PARTICION_PRUEBA = "prueba_nueva";
BLOQUES_EXTRA = {'ECG'};       % ademas de la onda P: {} | {'ECG'} | {'ECG','ort'}
                               %  'ECG' = FC, QRS, QTc y eje del QRS (machine_measurements)
                               %  'ort' = morfologia ortogonal (morfologia_ortogonal.m)
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
RUTA_ORT   = fullfile(DIR_TESIS, 'Conjunto_final', 'ortogonal_por_ecg.csv');
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
if ~strcmp(FASE, 'prueba'), error('Este script solo evalua: FASE debe ser ''prueba''.'); end
if ~isfile(ARCH_MODELO), error('No encontre el modelo congelado %s', ARCH_MODELO); end
if isempty(ARCH_CAR)
    a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_prueba_nueva_*.csv'));
    if isempty(a), error(['No encontre caracteristicas_onda_P_v8_prueba_nueva_*.csv en %s.\n' ...
                          'Correr antes calcular_caracteristicas_prueba_nueva.m'], DIR_CAR); end
    [~, k] = max([a.bytes]); ARCH_CAR = fullfile(a(k).folder, a(k).name);   % el mas grande (no el de la corrida de prueba)
end
T = readtable(ARCH_CAR, 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', ARCH_CAR, height(T));
if ~ismember('particion', T.Properties.VariableNames)
    error('El CSV no tiene la columna particion: usar la version v8 de calcular_caracteristicas_P.m');
end

% variables extra del mismo ECG (si se piden)
if strcmp(FASE, 'prueba') && isfile(ARCH_MODELO)
    tmp = load(ARCH_MODELO, 'modelo'); f1 = fieldnames(tmp.modelo);
    if ~isempty(f1) && isfield(tmp.modelo.(f1{1}), 'extra'), BLOQUES_EXTRA = tmp.modelo.(f1{1}).extra;
    else, BLOQUES_EXTRA = {}; end
end
if any(strcmp(BLOQUES_EXTRA, 'ECG'))
    o = detectImportOptions(RUTA_MM);
    cm = intersect({'study_id','rr_interval','qrs_onset','qrs_end','t_end','qrs_axis'}, o.VariableNames, 'stable');
    o.SelectedVariableNames = cm; mm = readtable(RUTA_MM, o);
    mm = mm(ismember(mm.study_id, T.study_id), :); [~, iu] = unique(mm.study_id); mm = mm(iu, :);
    for c = cm(2:end), x = mm.(c{1}); x(x >= 29999 | (abs(x) > 5000)) = NaN; mm.(c{1}) = x; end
    [esta, pos] = ismember(T.study_id, mm.study_id);
    for c = cm(2:end), T.(['ecg_' c{1}]) = nan(height(T),1); T.(['ecg_' c{1}])(esta) = mm.(c{1})(pos(esta)); end
end
if any(strcmp(BLOQUES_EXTRA, 'ort'))
    O = readtable(RUTA_ORT);
    [esta, pos] = ismember(T.study_id, O.study_id);
    for c = {'ort_tipo','ort_frac_Y_bif'}
        T.(c{1}) = nan(height(T),1); T.(c{1})(esta) = O.(c{1})(pos(esta));
    end
end
if isempty(BLOQUES_EXTRA), fprintf('Variables: solo onda P\n');
else, fprintf('Variables: onda P + %s\n', strjoin(BLOQUES_EXTRA, ' + ')); end

% ECG utilizables: fecha consistente y onda P detectada
n0 = height(T);
if ismember('fecha_inconsistente', T.Properties.VariableNames)
    T = T(T.fecha_inconsistente ~= 1, :);
end
T = T(T.P_detectada == 1, :);
fprintf('Se excluyen %d ECG (fecha inconsistente o sin onda P detectada); quedan %d\n', n0 - height(T), height(T));

% peso de cada ECG = 1 / cantidad de ECG de su paciente
[~, ~, ip] = unique(T.subject_id);
nE = accumarray(ip, 1);
T.peso = 1 ./ nE(ip);

EVENTOS = struct('nombre', {'FA', 'ACV'}, 'positivos', {["FA", "FA,ACV"], ["ACV", "FA,ACV"]});
FUENTES = {'script', 'equipo'};
TIPOS   = {'binarias', 'categorias'};   % variables si/no o por categorias
VENTANAS = [0 365; 365 1095; 1095 Inf];   % dias al evento para el analisis por distancia

%% ======================= FASE VALIDACION =======================
if strcmp(FASE, 'validacion')
    modelo = struct();
    for e = 1:numel(EVENTOS)
        ev = EVENTOS(e);
        fprintf('\n################  SCORE DE %s  ################\n', ev.nombre);
        D = T(ismember(T.grupo, [ev.positivos, "Sin evento"]), :);
        D.y = double(ismember(D.grupo, ev.positivos));
        Aj = D(D.particion == "ajuste", :);  Va = D(D.particion == "validacion", :);
        fprintf('Ajuste: %d ECG (%d pacientes con %s, %d sin evento) | Validacion: %d ECG\n', ...
            height(Aj), numel(unique(Aj.subject_id(Aj.y == 1))), ev.nombre, ...
            numel(unique(Aj.subject_id(Aj.y == 0))), height(Va));

        mejor = [];
        uno = ones(height(Va), 1);
        okE = ~isnan(Va.edad_ecg);
        fprintf('Referencia: AUC de la edad sola en validacion = %.3f\n', ...
                auc_pond(round(Va.edad_ecg(okE)), Va.y(okE), uno(okE)));
        for t = 1:numel(TIPOS)
        for f = 1:numel(FUENTES)
            etiqueta = sprintf('variables %s, duracion del %s', TIPOS{t}, FUENTES{f});
            fprintf('\n--- %s ---\n', upper(etiqueta));
            [Xa, nombres] = variables(Aj, FUENTES{f}, TIPOS{t}, BLOQUES_EXTRA);
            [sel, b, se, pv] = eliminacion_atras(Xa, Aj.y, Aj.peso, nombres, P_ENTRADA);
            if isempty(sel), fprintf('Ninguna variable queda en el score.\n'); continue, end
            pts = max(1, round(b(2:end) / min(b(2:end))));
            Xv = variables(Va, FUENTES{f}, TIPOS{t}, BLOQUES_EXTRA);
            sv = Xv(:, sel) * pts;
            auc_v = auc_pond(sv, Va.y, uno);
            mvp_v = auc_pond(mvp(Va, FUENTES{f}), Va.y, uno);
            Tab = table(nombres(sel)', b(2:end), se(2:end), exp(b(2:end)), pv(2:end), pts, ...
                'VariableNames', {'variable','coef','EE','OR','p','puntos'});
            disp(Tab);
            fprintf('Puntaje maximo: %d | AUC en validacion: score %.3f | MVP %.3f\n', sum(pts), auc_v, mvp_v);
            if isempty(mejor) || auc_v > mejor.auc
                mejor = struct('fuente', FUENTES{f}, 'tipo', TIPOS{t}, 'extra', {BLOQUES_EXTRA}, 'variables', {nombres(sel)}, ...
                               'sel', sel, 'coef', b, 'puntos', pts, 'auc', auc_v, 'auc_mvp', mvp_v, 'tabla', Tab);
            end
        end
        end
        if isempty(mejor), continue, end

        % punto de corte (Youden) y tabla de puntos en VALIDACION
        Xv = variables(Va, mejor.fuente, mejor.tipo, mejor.extra); sv = Xv(:, mejor.sel) * mejor.puntos;
        corte = youden(sv, Va.y, ones(height(Va), 1));
        mejor.corte = corte;
        fprintf('\n>> Elegida: variables %s, duracion del %s (AUC %.3f vs MVP %.3f)\n', ...
                mejor.tipo, mejor.fuente, mejor.auc, mejor.auc_mvp);
        disp(mejor.tabla);
        fprintf('   Corte sugerido (Youden): %d puntos o mas\n', corte);
        TP = tabla_cortes(sv, Va.y, ev.nombre);
        fprintf('\nVALIDACION - %s: resultado para cada punto de corte (registros)\n', ev.nombre);
        disp(TP); frases(TP, corte, ev.nombre);
        por_distancia(sv, Va, corte, VENTANAS, ev.nombre);
        writetable(mejor.tabla, fullfile(DIR_SALIDA, sprintf('score_%s_puntos.csv', ev.nombre)));
        writetable(TP, fullfile(DIR_SALIDA, sprintf('score_%s_validacion_por_puntaje.csv', ev.nombre)));
        modelo.(ev.nombre) = mejor;
    end
    save(ARCH_MODELO, 'modelo');
    fprintf('\nModelo congelado en %s\n', ARCH_MODELO);
    fprintf('Cuando el modelo este decidido, poner FASE = ''prueba'' y correr UNA sola vez.\n');
end

%% ======================= FASE PRUEBA =======================
if strcmp(FASE, 'prueba')
    if ~isfile(ARCH_MODELO), error('Primero correr la fase de validacion.'); end
    load(ARCH_MODELO, 'modelo');
    rng(1);
    if PARTICION_PRUEBA ~= "prueba", fprintf('\n*** Evaluacion en la particion %s ***\n', PARTICION_PRUEBA); end
    for e = 1:numel(EVENTOS)
        ev = EVENTOS(e);
        if ~isfield(modelo, ev.nombre), continue, end
        if PARTICION_PRUEBA == "prueba_nueva" && ~strcmp(ev.nombre, 'FA'), continue, end   % sin grupo ACV
        m = modelo.(ev.nombre);
        if ~isfield(m, 'extra'), m.extra = {}; end
        D = T(ismember(T.grupo, [ev.positivos, "Sin evento"]) & T.particion == PARTICION_PRUEBA, :);
        D.y = double(ismember(D.grupo, ev.positivos));
        X = variables(D, m.fuente, m.tipo, m.extra); s = X(:, m.sel) * m.puntos; sm = mvp(D, m.fuente);

        uno = ones(height(D), 1);
        auc = auc_pond(s, D.y, uno); aucm = auc_pond(sm, D.y, uno);
        [ic, icm] = bootstrap_auc(s, sm, D, N_BOOT);
        if strcmp(ev.nombre, 'FA') && ~isempty(CORTE_FA), m.corte = CORTE_FA; end
        if strcmp(ev.nombre, 'ACV') && ~isempty(CORTE_ACV), m.corte = CORTE_ACV; end

        fprintf('\n################  PRUEBA: SCORE DE %s  ################\n', ev.nombre);
        fprintf('%d ECG de %d pacientes (%d con %s, %d sin evento)\n', height(D), numel(unique(D.subject_id)), ...
            numel(unique(D.subject_id(D.y == 1))), ev.nombre, numel(unique(D.subject_id(D.y == 0))));
        disp(m.tabla);
        fprintf('AUC score: %.3f (IC 95 %% %.3f-%.3f) | AUC MVP: %.3f (IC 95 %% %.3f-%.3f)\n', ...
            auc, ic(1), ic(2), aucm, icm(1), icm(2));
        TP = tabla_cortes(s, D.y, ev.nombre);
        fprintf('\nPRUEBA - %s: resultado para cada punto de corte (registros)\n', ev.nombre);
        disp(TP); frases(TP, m.corte, ev.nombre);
        por_distancia(s, D, m.corte, VENTANAS, ev.nombre);
        if strcmp(ev.nombre, 'FA'), lim = CATEG_FA; else, lim = CATEG_ACV; end
        categorias(s, D.y, lim, ev.nombre);
        writetable(TP, fullfile(DIR_SALIDA, sprintf('score_%s_%s_por_puntaje.csv', ev.nombre, PARTICION_PRUEBA)));
    end
    % exploratorio: el score de FA, aplicado a los pacientes que tuvieron ACV
    if isfield(modelo, 'FA') && PARTICION_PRUEBA == "prueba"
        m = modelo.FA;
        if ~isfield(m, 'extra'), m.extra = {}; end
        D = T(ismember(T.grupo, ["ACV", "FA,ACV", "Sin evento"]) & T.particion == PARTICION_PRUEBA, :);
        D.y = double(D.grupo ~= "Sin evento");
        X = variables(D, m.fuente, m.tipo, m.extra); s = X(:, m.sel) * m.puntos;
        fprintf('\n################  EXPLORATORIO: SCORE DE FA APLICADO AL ACV  ################\n');
        fprintf('AUC: %.3f (%d registros con ACV, %d sin evento)\n', ...
                auc_pond(s, D.y, ones(height(D),1)), sum(D.y == 1), sum(D.y == 0));
        TP = tabla_cortes(s, D.y, 'ACV'); disp(TP);
        categorias(s, D.y, CATEG_FA, 'ACV');
    end
end


%% ======================= FUNCIONES =======================
function [X, nombres] = variables(T, fuente, tipo, extra)
% Onda P (+ bloques extra) como variables 0/1 (NaN -> 0).
    if nargin < 4, extra = {}; end
    [X, nombres] = variables_P(T, fuente, tipo);
    for bl = extra
        switch bl{1}
            case 'ECG', [Xb, nb] = vars_ECG(T);
            case 'ort', [Xb, nb] = vars_ort(T);
            otherwise, error('Bloque desconocido: %s', bl{1});
        end
        X = [X Xb]; nombres = [nombres nb]; %#ok<AGROW>
    end
end

function [X, nombres] = vars_ECG(T)
% Otras mediciones del mismo ECG (machine_measurements); igual que cv_score_P.m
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

function [X, nombres] = vars_ort(T)
% Morfologia ortogonal de la P (referencia: tipo 1); igual que cv_score_P.m
    v = {
      'ort_tipo2', T.ort_tipo == 2;      'ort_tipo3', T.ort_tipo == 3
      'ort_atipica', T.ort_tipo == 0;    'ort_Y_bifasica', T.ort_frac_Y_bif >= 0.5 };
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function [X, nombres] = variables_P(T, fuente, tipo)
% Morfologias de la onda P como variables 0/1 (NaN -> 0).
%   'binarias'  : un indicador por marcador, con los cortes de la bibliografia
%   'categorias': varios niveles por marcador; la categoria normal es la de
%                 referencia (0 puntos) y cada otra categoria tiene su peso
    if strcmp(fuente, 'equipo')
        dur = T.equipo_dur_P_ms;
        PR  = T.equipo_qrs_onset - T.equipo_p_onset;
        PR(T.equipo_qrs_onset > 5000 | T.equipo_p_onset > 5000) = NaN;
    else
        dur = T.dur_P_ms; PR = T.PR_ms;
    end
    bif = T.bifasica_inferiores;
    if strcmp(tipo, 'binarias')
        v = {
          'BIA_parcial',          dur >= 120 & bif == 0
          'BIA_avanzado',         dur >= 120 & bif == 1
          'P_mayor_130',          dur > 130
          'P_corta_90',           dur <= 90
          'PR_mayor_200',         PR > 200
          'volt_I_bajo',          T.volt_I_bajo == 1
          'PTFV1_ARIC',           T.PTFV1_anormal_ARIC == 1
          'DTNPV1',               T.DTNPV1 == 1
          'eje_anormal',          T.eje_anormal == 1
          'dispersion_alta',      T.dispersion_alta == 1
          'PWPT_II_prolongado',   T.PWPT_II_prolongado == 1
          'P_mellada',            T.P_mellada == 1
          'ESV_presente',         T.ESV_presente == 1
        };
    else
        vI = T.volt_I_mV; ptf = T.PTFV1_uVms; eje = T.eje_P_calc; dis = T.dispersion_ms;
        v = {
          'dur_hasta_90',         dur <= 90                     % referencia: 101-120 ms
          'dur_91_100',           dur > 90 & dur <= 100
          'dur_121_140',          dur > 120 & dur <= 140
          'dur_mas_140',          dur > 140
          'bifasica_inferiores',  bif == 1
          'PR_menor_120',         PR < 120                      % referencia: 120-200 ms
          'PR_mayor_200',         PR > 200
          'voltI_menor_005',      vI < 0.05                     % referencia: >= 0,10 mV
          'voltI_005_010',        vI >= 0.05 & vI < 0.10
          'PTFV1_2000_4000',      ptf > 2000 & ptf <= 4000      % referencia: <= 2000 uV*ms
          'PTFV1_4000_6000',      ptf > 4000 & ptf <= 6000
          'PTFV1_mas_6000',       ptf > 6000
          'DTNPV1',               T.DTNPV1 == 1
          'eje_menor_0',          eje < 0                       % referencia: 0-75 grados
          'eje_mayor_75',         eje > 75 | T.BIA_avanzado == 1
          'disp_40_60',           dis >= 40 & dis < 60          % referencia: < 40 ms
          'disp_60_o_mas',        dis >= 60
          'PWPT_II_prolongado',   T.PWPT_II_prolongado == 1
          'P_mellada',            T.P_mellada == 1
          'ESV_presente',         T.ESV_presente == 1
        };
    end
    nombres = v(:,1)';
    X = double(cell2mat(cellfun(@(c) c(:), v(:,2)', 'UniformOutput', false)));
end

function por_distancia(s, D, corte, ventanas, ev)
% Rendimiento segun la distancia del ECG al evento: cada ventana de casos
% contra TODOS los registros sin evento.
    neg = D.y == 0;
    fprintf('\n%s segun la distancia al evento (corte %d puntos; contra los %d registros sin evento)\n', ...
            ev, corte, sum(neg));
    fprintf('  %-22s %8s %8s %8s %10s %10s\n', 'Dias al evento', 'casos', 'VP', 'FN', 'sensib.%', 'AUC');
    for k = 1:size(ventanas, 1)
        pos = D.y == 1 & D.dias_al_evento >= ventanas(k,1) & D.dias_al_evento < ventanas(k,2);
        if ~any(pos), continue, end
        r = pos | neg;
        a = auc_pond(s(r), double(pos(r)), ones(sum(r), 1));
        VP = sum(s(pos) >= corte); FN = sum(pos) - VP;
        fprintf('  %-22s %8d %8d %8d %10.1f %10.3f\n', sprintf('%g a %g', ventanas(k,1), ventanas(k,2)), ...
                sum(pos), VP, FN, 100*VP/sum(pos), a);
    end
    fprintf('  (especificidad igual en todas las filas: %.1f %%)\n', 100*mean(s(neg) < corte));
end

function s = mvp(T, fuente)
% Puntaje MVP (Alexander et al., 2019) con la duracion elegida (NaN -> 0).
    if strcmp(fuente, 'equipo'), dur = T.equipo_dur_P_ms; else, dur = T.dur_P_ms; end
    bif = T.bifasica_inferiores; vI = T.volt_I_mV;
    m  = 1*(dur >= 120 & bif == 0) + 2*(dur >= 120 & bif == 1);
    v  = 1*(vI >= 0.10 & vI <= 0.20) + 2*(vI < 0.10);
    du = 1*(dur >= 120 & dur <= 140) + 2*(dur > 140);
    s = m + v + du;
end

function [b, se, pv] = logit(X, y, w)
% Regresion logistica ponderada (Newton-Raphson). X sin columna de unos.
    Xc = [ones(size(X,1),1) X]; b = zeros(size(Xc,2),1);
    for it = 1:100
        p = 1 ./ (1 + exp(-Xc*b));
        W = w .* p .* (1 - p);
        H = Xc' * (W .* Xc) + 1e-8*eye(size(Xc,2));
        db = H \ (Xc' * (w .* (y - p)));
        b = b + db;
        if max(abs(db)) < 1e-8, break, end
    end
    p = 1 ./ (1 + exp(-Xc*b)); W = w .* p .* (1 - p);
    se = sqrt(diag(inv(Xc' * (W .* Xc))));
    pv = erfc(abs(b ./ se) / sqrt(2));          % p bilateral (prueba de Wald)
end

function [sel, b, se, pv] = eliminacion_atras(X, y, w, nombres, p_max)
% Saca de a una la variable con peor p (o con coeficiente <= 0) hasta que
% todas aumentan el riesgo con p < p_max.
    sel = find(std(X) > 0 & sum(X) >= 5);
    while ~isempty(sel)
        [b, se, pv] = logit(X(:, sel), y, w);
        malo = pv(2:end) .* (b(2:end) > 0) + 2 * (b(2:end) <= 0);   % coef <= 0 se saca primero
        [peor, j] = max(malo);
        if peor < p_max, return, end
        fprintf('   sale %-20s (coef %+.2f, p %.3f)\n', nombres{sel(j)}, b(j+1), pv(j+1));
        sel(j) = [];
    end
    b = []; se = []; pv = [];
end

function a = auc_pond(s, y, w)
% AUC ponderada para un puntaje entero (empates cuentan 1/2).
    v = unique(s);
    wp = arrayfun(@(t) sum(w(s == t & y == 1)), v);
    wn = arrayfun(@(t) sum(w(s == t & y == 0)), v);
    a = sum(wp .* (cumsum(wn) - wn + wn/2)) / (sum(wp) * sum(wn));
end

function [c, sens, espe] = youden(s, y, w)
    v = unique(s); J = -Inf;
    for t = v'
        se_ = sum(w(s >= t & y == 1)) / sum(w(y == 1));
        es_ = sum(w(s <  t & y == 0)) / sum(w(y == 0));
        if se_ + es_ - 1 > J, J = se_ + es_ - 1; c = t; sens = se_; espe = es_; end
    end
end

function categorias(s, y, lim, ev)
% Registros por categoria de riesgo: bajo < lim(1) | intermedio lim(1)..lim(2)-1 | alto >= lim(2)
    nom = {sprintf('Bajo (0-%d)', lim(1)-1), sprintf('Intermedio (%d-%d)', lim(1), lim(2)-1), ...
           sprintf('Alto (%d o mas)', lim(2))};
    g = 1 + (s >= lim(1)) + (s >= lim(2));
    fprintf('\nCategorias de riesgo (%s):\n', ev);
    fprintf('  %-22s %10s %10s %12s %12s\n', 'Categoria', 'registros', ['con ' ev], 'sin evento', ['% con ' ev]);
    for k = 1:3
        n = sum(g == k); c = sum(g == k & y == 1);
        fprintf('  %-22s %10d %10d %12d %11.1f%%\n', nom{k}, n, c, n - c, 100*c/max(n,1));
    end
end

function TP = tabla_cortes(s, y, ev)
% Para cada punto de corte c: el predictor dice "riesgo" si el puntaje >= c.
%   VP: tuvo el evento y puntaje >= c      FN: tuvo el evento y puntaje < c
%   FP: sin evento y puntaje >= c          VN: sin evento y puntaje < c
% Sensibilidad = VP/(VP+FN)   Precision = VP/(VP+FP)   Especificidad = VN/(VN+FP)
    c = unique(s);
    VP = arrayfun(@(t) sum(s >= t & y == 1), c);  FN = arrayfun(@(t) sum(s <  t & y == 1), c);
    FP = arrayfun(@(t) sum(s >= t & y == 0), c);  VN = arrayfun(@(t) sum(s <  t & y == 0), c);
    sens = 100 * VP ./ (VP + FN); prec = 100 * VP ./ max(VP + FP, 1); espe = 100 * VN ./ (VN + FP);
    nPunt = arrayfun(@(t) sum(s == t), c);
    LRp = (sens/100) ./ (1 - espe/100);           % razon de verosimilitud positiva
    LRp(FP == 0) = Inf;                           % sin falsos positivos: no se puede calcular
    TP = table(c, nPunt, VP, FP, FN, VN, round(sens,1), round(prec,1), round(espe,1), round(LRp,2), ...
        'VariableNames', {'corte_puntos','registros_con_ese_puntaje','VP','FP','FN','VN', ...
                          'sensibilidad_pct','precision_pct','especificidad_pct','LR_positiva'});
    TP.Properties.Description = ev;
end

function frases(TP, corte, ev)
% Lectura "en 100 registros" del corte elegido.
    k = find(TP.corte_puntos == corte, 1);
    if isempty(k), return, end
    r = TP(k, :);
    fprintf('\nCon el corte de %d puntos o mas:\n', corte);
    fprintf('  - De los %d registros con %s, %d tuvieron %d puntos o mas (VP) y %d no (FN):\n', ...
        r.VP + r.FN, ev, r.VP, corte, r.FN);
    fprintf('    de cada 100 registros con %s, el score marca a %d (sensibilidad).\n', ev, round(r.sensibilidad_pct));
    fprintf('  - De los %d registros que el score marco (%d puntos o mas), %d tuvieron %s (VP) y %d no (FP):\n', ...
        r.VP + r.FP, corte, r.VP, ev, r.FP);
    fprintf('    de cada 100 registros marcados, %d tuvieron %s (precision).\n', round(r.precision_pct), ev);
    base = 100 * (r.VP + r.FN) / (r.VP + r.FN + r.FP + r.VN);
    fprintf('    Sin score (marcando a todos) la precision seria %.1f %%: el score la sube %.1f puntos.\n', ...
            base, r.precision_pct - base);
    fprintf('    La precision depende de la proporcion de casos en la muestra; la sensibilidad, la\n');
    fprintf('    especificidad y la LR positiva (%.2f) no.\n', r.LR_positiva);
    fprintf('  - De los %d registros sin evento, %d quedaron por debajo del corte (VN) y %d no (FP).\n', ...
        r.VN + r.FP, r.VN, r.FP);
end

function [ic, icm] = bootstrap_auc(s, sm, D, nb)
% IC 95 % por bootstrap remuestreando PACIENTES.
    [pac, ~, ip] = unique(D.subject_id);
    filas = accumarray(ip, (1:height(D))', [], @(x) {x});
    a = nan(nb,1); am = a;
    for k = 1:nb
        r = vertcat(filas{randi(numel(pac), numel(pac), 1)});
        if numel(unique(D.y(r))) < 2, continue, end
        a(k)  = auc_pond(s(r),  D.y(r), ones(numel(r),1));
        am(k) = auc_pond(sm(r), D.y(r), ones(numel(r),1));
    end
    ic = prctile_simple(a); icm = prctile_simple(am);
end

function q = prctile_simple(x)
    x = sort(x(~isnan(x))); n = numel(x);
    q = [x(max(1, round(0.025*n))), x(max(1, round(0.975*n)))];
end