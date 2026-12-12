%% EXTRACCION DE CARACTERISTICAS DE LA ONDA P - ETAPA 1
% ==========================================================
% Recorre TODAS las señales ya filtradas (FIR 501) de:
%   Tesis\Señales_filtradas_FIR501\FA\*.mat
%   Tesis\Señales_filtradas_FIR501\ACV\*.mat
% y calcula, por registro, con el MISMO detector validado:
%
%   Derivacion II (puntos detectados latido a latido, mediana del registro)
%     - Duracion de la P (ms)                       Dur_II_ms
%     - Tiempo al pico de la P, PWPT-D2 (ms)        PWPT_II_ms
%     - Intervalo PR (ms)                           PR_II_ms
%     - Amplitud de la P (mV)                       Amp_II_mV
%     - Area neta de la P (mV*ms)                   Area_II_mVms
%   Global (inicio mas temprano / fin mas tardio en II, I, III, aVF, aVL,
%   V1, V2, como mide el electrocardiografo)
%     - Duracion global de la P (ms)                Dur_global_ms
%     - PR global (ms)                              PR_global_ms
%   Derivaciones I y aVF (medidas dentro de los limites de la P de II)
%     - Amplitud de la P en I (mV)                  Amp_I_mV
%     - Areas netas en I y aVF (mV*ms)              Area_I_mVms, Area_aVF_mVms
%     - Eje de la P (grados) = atan2(area aVF, area I)   Eje_P_grados
%
% Tambien guarda la presencia de P (misma regla de la evaluacion), las
% mediciones del equipo (p_onset, p_end, qrs_onset, p_axis) para validar,
% y los puntos de cada latido (R, inicio, pico y fin de P, inicio del QRS).
%
% Salidas (en Tesis\Caracteristicas_P):
%   caracteristicas_P.csv          una fila por registro
%   puntos_latidos_P.mat           puntos de cada latido (indices de muestra)
%   resumen_caracteristicas_P.csv  mediana [IQR] por grupo
%   validacion_mediciones_P.csv    concordancia con el equipo
%
% Se puede cortar y volver a correr: retoma desde el checkpoint.
% Si se cambian parametros, BORRAR checkpoint_caracteristicas.mat.
% ==========================================================

clear; clc; close all;

%% ================= CONFIGURACION =================
DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');
GRUPOS       = {'FA', 'ACV'};
MACHINE_FILE = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA   = fullfile(DIR_TESIS, 'Caracteristicas_P');

N_MAX_POR_GRUPO = Inf;   % Inf = todos los registros; ej. 30 para una prueba rapida
EXCLUIR_NAN     = true;  % excluir registros con datos faltantes en las derivaciones usadas
MIN_PCT_LATIDOS = 30;    % igual que en la evaluacion
GUARDAR_CADA    = 500;   % checkpoint cada N registros

% Umbrales de la bibliografia (para el resumen)
UMBRAL_DUR_MS   = 120;      % duracion prolongada
UMBRAL_AMP_I_MV = 0.1;      % voltaje bajo en I (PVL1)
EJE_NORMAL      = [0 75];   % eje normal de la P (grados)

%% ================= PARAMETROS DEL DETECTOR (los validados) =================
p.sigma_ms       = 20;
p.sigma_fino_ms  = 8;
p.ventana_max    = 0.35;
p.margen_qrs     = 0.005;
p.dur_min        = 0.040;
p.dur_max        = 0.180;
p.sep_min        = 0.025;
p.sep_max        = 0.140;
p.frac_pico      = 3;
p.frac_borde     = 0.20;
p.persist_ms     = 10;
p.amp_min_rel    = 0.02;
p.frac_qrs       = 0.12;
p.frac_qrs_ventana = 0.12;
p.qrs_negativo   = true;
p.mezcla_borde   = 0;
p.usar_Q_estimada = true;
p.umbral_modo    = 'relativo';
p.frac_max       = 0.25;
p.dist_min_ms    = 60;
p.dist_max_ms    = 250;
p.preferir_cercano = true;
p.frac_score     = 0.5;
p.qrs_on_envolvente = false;
p.borde_P        = 'umbral';
p.frac_amp_borde = 0.15;
p.multi_deriv    = false;
p.presencia_multi = true;
p.deriv_presencia = {'II','V1','III','aVF'};
p.presencia_max_iqr_RP_ms   = 60;
p.presencia_pct_alto        = 60;
p.presencia_max_iqr_alto_ms = 100;
p.deriv_medicion = {'II','I','III','aVF','aVL','V1','V2'};
p.multi_tol_ms   = 40;
p.relajar_extremos = false;

DERIV_TODAS = unique([p.deriv_presencia, p.deriv_medicion], 'stable');

%% ================= ARCHIVOS =================
if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
ARCH_CHECK = fullfile(DIR_SALIDA, 'checkpoint_caracteristicas.mat');
ARCH_CSV   = fullfile(DIR_SALIDA, 'caracteristicas_P.csv');
ARCH_LAT   = fullfile(DIR_SALIDA, 'puntos_latidos_P.mat');
ARCH_RES   = fullfile(DIR_SALIDA, 'resumen_caracteristicas_P.csv');
ARCH_VAL   = fullfile(DIR_SALIDA, 'validacion_mediciones_P.csv');
ARCH_OMIT  = fullfile(DIR_SALIDA, 'omitidos_caracteristicas_P.csv');

%% ================= MACHINE_MEASUREMENTS =================
fprintf('Leyendo machine_measurements...\n');
vars_q = {'study_id','p_onset','p_end','qrs_onset','p_axis'};
opts = detectImportOptions(MACHINE_FILE);
vars = intersect(vars_q, opts.VariableNames, 'stable');
opts.SelectedVariableNames = vars;
opts = setvartype(opts, vars(2:end), 'double');
mm = readtable(MACHINE_FILE, opts);
for v = vars(2:end)
    c = mm.(v{1});
    c(c >= 29999) = NaN;                               % 29999 = no medido
    if ~strcmp(v{1}, 'p_axis'), c(c < 0) = NaN; end    % el eje puede ser negativo
    mm.(v{1}) = c;
end
if ~ismember('p_axis', vars)
    fprintf('ATENCION: machine_measurements no tiene p_axis; no se validara el eje.\n');
    mm.p_axis = nan(height(mm), 1);
end
ids_mm = erase(strtrim(string(mm.study_id)), "s");

%% ================= REGISTROS =================
sel_id = strings(0,1); sel_gr = strings(0,1); sel_arch = strings(0,1);
rng(1);
for g = 1:numel(GRUPOS)
    d = dir(fullfile(DIR_SENALES, GRUPOS{g}, '*.mat'));
    if isempty(d)
        fprintf('ATENCION: no hay .mat en %s\n', fullfile(DIR_SENALES, GRUPOS{g}));
        continue
    end
    ids  = erase(string({d.name}'), ".mat");
    arch = string(fullfile({d.folder}', {d.name}'));
    idx  = (1:numel(ids))';
    if isfinite(N_MAX_POR_GRUPO) && numel(idx) > N_MAX_POR_GRUPO
        idx = sort(idx(randperm(numel(idx), N_MAX_POR_GRUPO)));
    end
    fprintf('%s: %d registros (se procesan %d)\n', GRUPOS{g}, numel(ids), numel(idx));
    sel_id   = [sel_id;   ids(idx)];                                %#ok<AGROW>
    sel_gr   = [sel_gr;   repmat(string(GRUPOS{g}), numel(idx), 1)]; %#ok<AGROW>
    sel_arch = [sel_arch; arch(idx)];                               %#ok<AGROW>
end
if isempty(sel_id), error('No hay registros.'); end
[~, sel_loc] = ismember(sel_id, ids_mm);       % 0 = sin dato del equipo
clave_sel = sel_id + "|" + sel_gr;

%% ================= CHECKPOINT =================
filas = {}; latidos = {}; hechos = strings(0,1); omitidos = strings(0,3);
if isfile(ARCH_CHECK)
    S = load(ARCH_CHECK);
    filas = S.filas; latidos = S.latidos; hechos = S.hechos; omitidos = S.omitidos;
    fprintf('Se retoma el checkpoint: %d procesados, %d omitidos.\n', numel(hechos), size(omitidos,1));
end
pend = find(~ismember(clave_sel, [hechos; omitidos(:,1) + "|" + omitidos(:,2)]));
fprintf('Pendientes: %d de %d registros\n\n', numel(pend), numel(sel_id));

%% ================= PROCESAMIENTO =================
t0 = tic;
for ii = 1:numel(pend)
    i  = pend(ii);
    id = sel_id(i);
    try
        S  = load(sel_arch(i), 'ecg_fir501', 'fs', 'sig_name');
        X  = double(S.ecg_fir501);
        fs = double(S.fs);
        nombres = strtrim(string(S.sig_name));

        [chs, noms] = canales_nombres(nombres, DERIV_TODAS);
        if ~any(strcmp(noms, 'II')), error('sin derivacion II'); end
        if any(isnan(X(:, chs)), 'all')
            if EXCLUIR_NAN, error('datos faltantes (NaN) en las derivaciones usadas'); end
            X(isnan(X)) = 0;
        end

        % ---- Deteccion en cada derivacion necesaria (una sola vez) ----
        det = containers.Map();
        for L = 1:numel(chs)
            det(noms{L}) = detectar_onda_P(X(:, chs(L)), fs, p);
        end
        r1 = det('II');

        % ---- Presencia de P (misma regla de la evaluacion) ----
        rl_pres = lista_det(det, p.deriv_presencia(2:end));
        [pct_P, iqr_rp] = presencia_desde_det(r1, rl_pres, fs, p);
        P_si = (pct_P >= MIN_PCT_LATIDOS && (isinf(p.presencia_max_iqr_RP_ms) || ...
                (~isnan(iqr_rp) && iqr_rp <= p.presencia_max_iqr_RP_ms))) || ...
               (pct_P >= p.presencia_pct_alto && ~isnan(iqr_rp) && ...
                iqr_rp <= p.presencia_max_iqr_alto_ms);

        % ---- Mediciones latido a latido en II ----
        ok  = find(~isnan(r1.inicio_P) & ~isnan(r1.fin_P) & ~isnan(r1.pico_P) & ~isnan(r1.qrs_on));
        cII = chs(strcmp(noms, 'II'));
        xII = movmean(quitar_linea_base(X(:, cII), fs), max(1, round(0.010*fs)));   % = xsm del detector
        dur  = (r1.fin_P(ok)  - r1.inicio_P(ok)) / fs * 1000;
        pwpt = (r1.pico_P(ok) - r1.inicio_P(ok)) / fs * 1000;
        pr   = (r1.qrs_on(ok) - r1.inicio_P(ok)) / fs * 1000;
        amp  = xII(r1.pico_P(ok)) - r1.iso(ok);
        area = nan(numel(ok), 1);
        for j = 1:numel(ok)
            k = ok(j);
            area(j) = sum(xII(r1.inicio_P(k):r1.fin_P(k)) - r1.iso(k)) / fs * 1000;
        end

        % ---- Duracion y PR globales (multiderivacion) ----
        rl_med = lista_det(det, p.deriv_medicion(2:end));
        [Dur_g, PR_g] = medir_global(r1, rl_med, fs, p);

        % ---- I y aVF dentro de los limites de la P de II ----
        [AmpI, AreaI] = medir_en_ventana(X, nombres, 'I',   r1, ok, fs);
        [~,    AreaF] = medir_en_ventana(X, nombres, 'aVF', r1, ok, fs);
        if isfinite(AreaI) && isfinite(AreaF) && ~(AreaI == 0 && AreaF == 0)
            Eje = atan2d(AreaF, AreaI);
        else
            Eje = NaN;
        end

        % ---- Referencia del equipo ----
        k_mm = sel_loc(i);
        if k_mm > 0
            eqDur = mm.p_end(k_mm) - mm.p_onset(k_mm);
            eqPR  = mm.qrs_onset(k_mm) - mm.p_onset(k_mm);
            eqEje = mm.p_axis(k_mm);
        else
            eqDur = NaN; eqPR = NaN; eqEje = NaN;
        end

        filas(end+1, :) = {char(id), char(sel_gr(i)), logical(P_si), pct_P, iqr_rp, ...
            numel(r1.Q), numel(ok), mediana(dur), desvio(dur), Dur_g, ...
            mediana(pwpt), mediana(pr), PR_g, mediana(amp), mediana(area), ...
            AmpI, AreaI, AreaF, Eje, eqDur, eqPR, eqEje}; %#ok<SAGROW>

        lat = struct('Study_ID', char(id), 'Grupo', char(sel_gr(i)), 'fs', fs, ...
            'R', r1.R(:), 'inicio_P', r1.inicio_P(:), 'pico_P', r1.pico_P(:), ...
            'fin_P', r1.fin_P(:), 'qrs_on', r1.qrs_on(:), 'iso', r1.iso(:));
        latidos{end+1, 1} = lat; %#ok<SAGROW>
        hechos(end+1, 1) = clave_sel(i); %#ok<SAGROW>

    catch ME
        omitidos(end+1, :) = [id, sel_gr(i), string(ME.message)]; %#ok<SAGROW>
        if size(omitidos, 1) <= 10
            fprintf('  %s (%s) omitido: %s\n', id, sel_gr(i), ME.message);
        end
    end

    if mod(ii, GUARDAR_CADA) == 0 || ii == numel(pend)
        save(ARCH_CHECK, 'filas', 'latidos', 'hechos', 'omitidos', '-v7.3');
    end
    if mod(ii, 200) == 0 || ii == numel(pend)
        t = toc(t0);
        fprintf('  %d/%d | procesados %d | omitidos %d | faltan ~%.0f min\n', ii, numel(pend), ...
            numel(hechos), size(omitidos, 1), t/ii*(numel(pend) - ii)/60);
    end
end
if isempty(filas), error('No se pudo procesar ningun registro.'); end

%% ================= TABLA POR REGISTRO =================
T = cell2table(filas, 'VariableNames', {'Study_ID','Grupo','P_presente','Pct_latidos_P', ...
    'IQR_RP_ms','N_latidos','N_latidos_con_P','Dur_II_ms','Dur_II_DE_ms','Dur_global_ms', ...
    'PWPT_II_ms','PR_II_ms','PR_global_ms','Amp_II_mV','Area_II_mVms', ...
    'Amp_I_mV','Area_I_mVms','Area_aVF_mVms','Eje_P_grados', ...
    'Equipo_DurP_ms','Equipo_PR_ms','Equipo_Eje_P_grados'});
clave_T = string(T.Study_ID) + "|" + string(T.Grupo);
[~, iu] = unique(clave_T, 'last');
T = T(sort(iu(ismember(clave_T(iu), clave_sel))), :);

% Marcadores (umbrales de la bibliografia)
T.Dur_global_prolongada = T.Dur_global_ms >= UMBRAL_DUR_MS;
T.Amp_I_baja            = T.Amp_I_mV <= UMBRAL_AMP_I_MV;
T.Eje_anormal           = T.Eje_P_grados < EJE_NORMAL(1) | T.Eje_P_grados > EJE_NORMAL(2);
sin_med = isnan(T.Dur_global_ms); T.Dur_global_prolongada(sin_med) = false;
sin_med = isnan(T.Amp_I_mV);      T.Amp_I_baja(sin_med) = false;
sin_med = isnan(T.Eje_P_grados);  T.Eje_anormal(sin_med) = false;

writetable(T, ARCH_CSV);
lat_all = [latidos{:}];
claves_lat = string({lat_all.Study_ID})' + "|" + string({lat_all.Grupo})';
[~, iu] = unique(claves_lat, 'last');
puntos = lat_all(sort(iu(ismember(claves_lat(iu), clave_sel)))); %#ok<NASGU>
save(ARCH_LAT, 'puntos', '-v7.3');
if ~isempty(omitidos)
    om = omitidos(ismember(omitidos(:,1) + "|" + omitidos(:,2), clave_sel), :);
    writetable(array2table(om, 'VariableNames', {'Study_ID','Grupo','Motivo'}), ARCH_OMIT);
end

%% ================= RESUMEN POR GRUPO (registros con P presente) =================
lin = repmat('=', 1, 100);
fprintf('\n%s\nCARACTERISTICAS DE LA ONDA P - registros con P presente - mediana [Q1 - Q3]\n%s\n', lin, lin);

vars_res = {'Dur_global_ms','Duracion global (ms)'; 'Dur_II_ms','Duracion en II (ms)';
            'PWPT_II_ms','Tiempo al pico en II (ms)'; 'PR_global_ms','PR global (ms)';
            'Amp_II_mV','Amplitud en II (mV)'; 'Area_II_mVms','Area en II (mV*ms)';
            'Amp_I_mV','Amplitud en I (mV)'; 'Eje_P_grados','Eje de la P (grados)'};

res = table();
fprintf('%-30s', '');
for g = 1:numel(GRUPOS)
    n_tot = nnz(strcmp(T.Grupo, GRUPOS{g}));
    n_P   = nnz(strcmp(T.Grupo, GRUPOS{g}) & T.P_presente);
    fprintf('| %-30s', sprintf('%s (n = %d de %d)', GRUPOS{g}, n_P, n_tot));
end
fprintf('\n%s\n', repmat('-', 1, 100));
for v = 1:size(vars_res, 1)
    fprintf('%-30s', vars_res{v,2});
    fila = {vars_res{v,1}};
    for g = 1:numel(GRUPOS)
        x = T.(vars_res{v,1})(strcmp(T.Grupo, GRUPOS{g}) & T.P_presente);
        x = x(~isnan(x));
        txt = sprintf('%.3g [%.3g - %.3g]', mediana(x), cuantil_simple(x, 0.25), cuantil_simple(x, 0.75));
        fprintf('| %-30s', txt);
        fila{end+1} = txt; %#ok<AGROW>
    end
    fprintf('\n');
    res = [res; cell2table(fila, 'VariableNames', [{'Variable'}, GRUPOS])]; %#ok<AGROW>
end
fprintf('%s\n', repmat('-', 1, 100));
marc = {'Dur_global_prolongada', sprintf('Duracion global >= %g ms', UMBRAL_DUR_MS);
        'Amp_I_baja',            sprintf('Amplitud en I <= %g mV', UMBRAL_AMP_I_MV);
        'Eje_anormal',           sprintf('Eje fuera de %g a %g grados', EJE_NORMAL)};
for v = 1:size(marc, 1)
    fprintf('%-30s', marc{v,2});
    fila = {marc{v,1}};
    for g = 1:numel(GRUPOS)
        m = strcmp(T.Grupo, GRUPOS{g}) & T.P_presente;
        txt = sprintf('%d (%.1f %%)', nnz(T.(marc{v,1})(m)), 100*mean(T.(marc{v,1})(m)));
        fprintf('| %-30s', txt);
        fila{end+1} = txt; %#ok<AGROW>
    end
    fprintf('\n');
    res = [res; cell2table(fila, 'VariableNames', [{'Variable'}, GRUPOS])]; %#ok<AGROW>
end
writetable(res, ARCH_RES);

%% ================= VALIDACION CONTRA EL EQUIPO =================
fprintf('\n%s\nCONCORDANCIA CON EL ELECTROCARDIOGRAFO (registros con P presente)\n%s\n', lin, lin);
fprintf('%-34s | %6s | %-22s | %8s | %s\n', 'Medicion', 'n', 'Diferencia media +- DE', 'MAE', ...
    'Limites de concordancia (95 %)');
pares = {'Dur_global_ms', 'Equipo_DurP_ms',      'Duracion global vs equipo (ms)', false;
         'Dur_II_ms',     'Equipo_DurP_ms',      'Duracion en II vs equipo (ms)',  false;
         'PR_global_ms',  'Equipo_PR_ms',        'PR global vs equipo (ms)',       false;
         'PR_II_ms',      'Equipo_PR_ms',        'PR en II vs equipo (ms)',        false;
         'Eje_P_grados',  'Equipo_Eje_P_grados', 'Eje de la P vs equipo (grados)', true};
val = table();
for v = 1:size(pares, 1)
    a = T.(pares{v,1}); b = T.(pares{v,2});
    m = T.P_presente & ~isnan(a) & ~isnan(b);
    d = a(m) - b(m);
    if pares{v,4}, d = mod(d + 180, 360) - 180; end      % diferencia angular
    if isempty(d), continue, end
    md = mean(d); sd = std(d); mae = mean(abs(d));
    fprintf('%-34s | %6d | %+8.1f +- %-11.1f | %8.1f | %+.1f a %+.1f\n', pares{v,3}, numel(d), ...
        md, sd, mae, md - 1.96*sd, md + 1.96*sd);
    val = [val; table(string(pares{v,3}), numel(d), md, sd, mae, md - 1.96*sd, md + 1.96*sd, ...
        'VariableNames', {'Medicion','n','Dif_media','DE','MAE','LdC_inf','LdC_sup'})]; %#ok<AGROW>
end
fprintf(['El equipo mide sobre las 12 derivaciones: la comparacion mas directa es con las\n' ...
         'mediciones globales.\n']);
writetable(val, ARCH_VAL);

% Bland-Altman de la duracion global y del eje
figure('Name', 'Concordancia con el equipo', 'Color', 'w', 'Position', [100 100 1150 450]);
ba = {'Dur_global_ms', 'Equipo_DurP_ms', 'Duracion de la P (ms)', false;
      'Eje_P_grados',  'Equipo_Eje_P_grados', 'Eje de la P (grados)', true};
for s_ = 1:2
    subplot(1, 2, s_);
    a = T.(ba{s_,1}); b = T.(ba{s_,2});
    m = T.P_presente & ~isnan(a) & ~isnan(b);
    d = a(m) - b(m);
    if ba{s_,4}, d = mod(d + 180, 360) - 180; end
    if isempty(d), axis off; title([ba{s_,3} ' - sin datos']); continue, end
    pm = (a(m) + b(m)) / 2;
    md = mean(d); sd = std(d);
    plot(pm, d, '.', 'Color', [0.20 0.45 0.75]); hold on; grid on;
    yline(md, 'k-', sprintf('media %+.1f', md));
    yline(md + 1.96*sd, 'r--', sprintf('%+.1f', md + 1.96*sd));
    yline(md - 1.96*sd, 'r--', sprintf('%+.1f', md - 1.96*sd));
    xlabel(['Promedio detector y equipo - ' ba{s_,3}]);
    ylabel('Detector - equipo');
    title(sprintf('Bland-Altman: %s (n = %d)', ba{s_,3}, numel(d)));
end

fprintf('\nResultados en %s\n', DIR_SALIDA);
fprintf('  %s\n  %s\n  %s\n  %s\n', ARCH_CSV, ARCH_LAT, ARCH_RES, ARCH_VAL);


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function v = mediana(x)
    x = x(~isnan(x));
    if isempty(x), v = NaN; else, v = median(x); end
end


function v = desvio(x)
    x = x(~isnan(x));
    if numel(x) < 2, v = NaN; else, v = std(x); end
end


function [chs, noms] = canales_nombres(nombres, lista)
% Indices de las derivaciones de 'lista' presentes en el registro.
    chs = []; noms = {};
    for k = 1:numel(lista)
        c = find(strcmpi(nombres, lista{k}), 1);
        if ~isempty(c)
            chs(end+1) = c;        %#ok<AGROW>
            noms{end+1} = lista{k}; %#ok<AGROW>
        end
    end
end


function rl = lista_det(det, lista)
% Detecciones de las derivaciones de 'lista' disponibles, en ese orden.
    rl = {};
    for k = 1:numel(lista)
        if isKey(det, lista{k}), rl{end+1} = det(lista{k}); end %#ok<AGROW>
    end
end


function [pct, iqr_rp] = presencia_desde_det(r1, rlist, fs, p)
% Misma regla que presencia_P / barrido_presencia de la evaluacion,
% usando detecciones ya calculadas (II en r1; V1, III, aVF en rlist).
    pct = NaN; iqr_rp = NaN;
    n = numel(r1.Q);
    if n == 0, return, end
    tieneP = ~isnan(r1.inicio_P(:));
    rp = (r1.R(:) - r1.inicio_P(:)) / fs * 1000;
    if p.presencia_multi
        tol = round(0.100*fs);
        for L = 1:numel(rlist)
            rL = rlist{L};
            okL = find(~isnan(rL.inicio_P));
            if isempty(okL), continue, end
            for k = find(~tieneP)'
                [d, j] = min(abs(rL.R(okL) - r1.R(k)));
                if d <= tol
                    tieneP(k) = true;
                    rp(k) = (rL.R(okL(j)) - rL.inicio_P(okL(j))) / fs * 1000;
                end
            end
        end
    end
    pct    = 100*nnz(tieneP)/n;
    iqr_rp = iqr_ms(rp(tieneP));
end


function [DurP, PR, iqr_PR, n] = medir_global(r1, rlist, fs, p)
% Medicion GLOBAL multiderivacion latido a latido (misma logica que
% medir_P_mediana_multi): inicio de P mas temprano, fin de P mas tardio e
% inicio de QRS mas temprano entre las derivaciones, descartando las que
% se apartan mas de p.multi_tol_ms (P) o 20 ms (QRS) de la mediana del
% latido. Luego, mediana sobre los latidos.
    DurP = NaN; PR = NaN; iqr_PR = NaN; n = 0;
    nb = numel(r1.R);
    if nb == 0, return, end
    nL  = 1 + numel(rlist);
    ON  = nan(nb,nL); OFF = nan(nb,nL); QON = nan(nb,nL);
    ON(:,1) = r1.inicio_P(:); OFF(:,1) = r1.fin_P(:); QON(:,1) = r1.qrs_on(:);
    tolR = round(0.100*fs);
    for L = 2:nL
        rL = rlist{L-1};
        if isempty(rL.R), continue, end
        for k = 1:nb
            [d, j] = min(abs(rL.R - r1.R(k)));
            if d <= tolR
                ON(k,L) = rL.inicio_P(j); OFF(k,L) = rL.fin_P(j);
                QON(k,L) = rL.qrs_on(j);
            end
        end
    end
    tolP = round(p.multi_tol_ms/1000*fs);
    tolQ = round(0.020*fs);
    dur = nan(nb,1); pr = nan(nb,1);
    for k = 1:nb
        on = ON(k,:); off = OFF(k,:);
        okP = ~isnan(on) & ~isnan(off);
        if ~any(okP), continue, end
        if nnz(okP) >= 3
            okP = okP & abs(on - median(on(okP))) <= tolP ...
                      & abs(off - median(off(okP))) <= tolP;
            if ~any(okP), continue, end
        end
        q = QON(k, ~isnan(QON(k,:)));
        if isempty(q), continue, end
        if numel(q) >= 3
            q_f = q(abs(q - median(q)) <= tolQ);
            if ~isempty(q_f), q = q_f; end
        end
        Pon = min(on(okP)); Poff = max(off(okP)); Qon = min(q);
        if Qon <= Pon || Poff <= Pon, continue, end
        dur(k) = (Poff - Pon)/fs*1000;
        pr(k)  = (Qon  - Pon)/fs*1000;
    end
    ok = ~isnan(dur) & ~isnan(pr);
    n  = nnz(ok);
    if n == 0, return, end
    DurP   = median(dur(ok));
    PR     = median(pr(ok));
    iqr_PR = cuantil_simple(pr(ok), 0.75) - cuantil_simple(pr(ok), 0.25);
end


function [amp, area] = medir_en_ventana(X, nombres, deriv, r1, ok, fs)
% Amplitud (desviacion de mayor valor absoluto, con signo) y area neta de
% la P en la derivacion 'deriv', dentro de los limites de la P detectados
% en II, respecto de la linea isoelectrica de esa derivacion (segmento PQ,
% o los 30 ms previos a la P si el PQ es demasiado corto). Mediana sobre
% los latidos.
    amp = NaN; area = NaN;
    c = find(strcmpi(nombres, deriv), 1);
    if isempty(c) || isempty(ok), return, end
    xs = movmean(quitar_linea_base(double(X(:,c)), fs), max(1, round(0.010*fs)));
    g3 = max(1, round(0.003*fs));
    a_k = nan(numel(ok),1); ar_k = nan(numel(ok),1);
    for j = 1:numel(ok)
        k = ok(j);
        ini = r1.inicio_P(k); fin = r1.fin_P(k); q = r1.qrs_on(k);
        pa = fin + g3; pb = q - g3;
        if pb - pa >= round(0.008*fs)
            iso = median(xs(pa:pb));
        else
            b1 = ini - round(0.005*fs); b0 = b1 - round(0.030*fs);
            if b0 < 1, continue, end
            iso = median(xs(b0:b1));
        end
        seg = xs(ini:fin) - iso;
        [~, im] = max(abs(seg));
        a_k(j)  = seg(im);
        ar_k(j) = sum(seg) / fs * 1000;
    end
    amp = mediana(a_k); area = mediana(ar_k);
end


function q = cuantil_simple(v, pr)
    v = sort(v(~isnan(v(:))));
    if isempty(v), q = NaN; return, end
    if numel(v) == 1, q = v; return, end
    pos = 1 + pr*(numel(v) - 1);
    q = interp1(1:numel(v), v, pos);
end



function v = iqr_ms(x)
    x = x(~isnan(x));
    if numel(x) < 3, v = NaN; return, end
    v = cuantil_simple(x, 0.75) - cuantil_simple(x, 0.25);
end



function r = detectar_onda_P(senal, fs, p)
% Deteccion de onda P (version 4, dos escalas + metodo de la tangente)
% sobre una señal ya filtrada. Identica a la de la evaluacion original.

    senal = double(senal(:));

    [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs);
    ubicaciones_R = round(ubicaciones_R(:));
    ubicaciones_Q = round(ubicaciones_Q(:));

    x   = quitar_linea_base(senal,fs);
    N   = length(x);
    xsm = movmean(x, max(1,round(0.010*fs)));

    W         = wavelet_gauss1(x,fs,p.sigma_ms/1000);
    [Wf,sgf]  = wavelet_gauss1(x,fs,p.sigma_fino_ms/1000);

    Rval    = ubicaciones_R(~isnan(ubicaciones_R));
    amp_R   = median(abs(x(Rval)));
    amp_min = p.amp_min_rel*amp_R;

    n       = length(ubicaciones_Q);
    persist = max(2,round(p.persist_ms/1000*fs));

    inicio_P  = nan(n,1);
    pico_P    = nan(n,1);
    fin_P     = nan(n,1);
    iso_k     = nan(n,1);
    qrs_on_k  = nan(n,1);
    polaridad = nan(n,1);
    motivo    = zeros(n,1);
    Q_estimada = false(n,1);

    aW = sort(abs(W));
    ruido_W = median(aW(1:max(1,floor(numel(aW)/2))));

    for k = 1:n

        Q = ubicaciones_Q(k);

        if isnan(Q) && isfield(p,'usar_Q_estimada') && p.usar_Q_estimada ...
                && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k);
            a0 = max(1, Rk - round(0.120*fs));
            [mq0, iq0] = max(abs(Wf(a0:Rk)));
            j0 = a0 + iq0 - 1;
            while j0 > a0 && abs(Wf(j0)) > p.frac_qrs*mq0
                j0 = j0 - 1;
            end
            if j0 < Rk
                Q = j0;
                ubicaciones_Q(k) = Q;
                Q_estimada(k) = true;
            end
        end

        if isnan(Q), motivo(k)=1; continue, end

        qrs_on_vent = NaN;
        if isfield(p,'qrs_on_envolvente') && p.qrs_on_envolvente ...
                && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k);
            a0 = max(1, Rk - round(0.200*fs));
            a1 = min(N, Rk + round(0.100*fs));
            env = movmax(abs(Wf(a0:a1)), max(1, round(0.020*fs)));
            [mq, iq] = max(env);
            j = iq;
            while j > 1 && env(j) > p.frac_qrs*mq
                j = j - 1;
            end
            qrs_on = a0 + j - 1 + floor(round(0.020*fs)/2);
            qrs_on = min(qrs_on, Rk);
        else
            a0 = max(1, Q - round(0.060*fs));
            a1 = min(N, Q + round(0.030*fs));
            [mq,iq] = max(abs(Wf(a0:a1)));
            iq = a0 + iq - 1;
            j = iq;
            while j > a0 && abs(Wf(j)) > p.frac_qrs*mq
                j = j - 1;
            end
            qrs_on = min(j,Q);
            j = iq;
            while j > a0 && abs(Wf(j)) > p.frac_qrs_ventana*mq
                j = j - 1;
            end
            qrs_on_vent = min(j,Q);
        end
        if isnan(qrs_on_vent)
            qrs_on_vent = qrs_on;
        end
        if isfield(p,'qrs_negativo') && p.qrs_negativo && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k);
            s0 = max(1, Rk - round(0.120*fs));
            s1 = min(N, Rk + round(0.100*fs));
            if -min(x(s0:s1)) > 1.5*max(x(s0:s1))
                a0  = max(1, Rk - round(0.200*fs));
                a1  = min(N, Rk + round(0.100*fs));
                w20 = max(1, round(0.020*fs));
                env = movmax(abs(Wf(a0:a1)), w20);
                [mq, iq] = max(env);
                j = iq;
                while j > 1 && env(j) > p.frac_qrs*mq, j = j - 1; end
                on_m = a0 + j - 1 + floor(w20/2);
                j = iq;
                while j > 1 && env(j) > p.frac_qrs_ventana*mq, j = j - 1; end
                on_v = a0 + j - 1 + floor(w20/2);
                qrs_on      = min(qrs_on, on_m);
                qrs_on_vent = min(qrs_on_vent, on_v);
            end
        end
        qrs_on_k(k) = qrs_on;

        ini_v = max(1, Q - round(p.ventana_max*fs));
        if k > 1 && ~isnan(ubicaciones_R(k-1))
            RR    = Q - ubicaciones_R(k-1);
            ini_v = max(ini_v, ubicaciones_R(k-1) + round(0.55*RR));
        end
        fin_v = qrs_on_vent - round(p.margen_qrs*fs);

        if fin_v - ini_v < round(0.12*fs), motivo(k)=2; continue, end

        idx = ini_v:fin_v;
        xs  = xsm(idx);
        w   = W(idx);
        L   = numel(idx);

        if isfield(p,'umbral_modo') && strcmpi(p.umbral_modo,'relativo')
            th_pico = max(p.frac_max*max(abs(w)), p.frac_pico*ruido_W);
        else
            th_pico = p.frac_pico*median(abs(w));
        end

        c   = w(2:end-1);
        pos = find(c > w(1:end-2) & c >= w(3:end) & c >  th_pico) + 1;
        neg = find(c < w(1:end-2) & c <= w(3:end) & c < -th_pico) + 1;
        ext = sort([pos(:); neg(:)]);

        if numel(ext) < 2 && isfield(p,'relajar_extremos') && p.relajar_extremos
            pos = find(c > w(1:end-2) & c >= w(3:end) & c > 0) + 1;
            neg = find(c < w(1:end-2) & c <= w(3:end) & c < 0) + 1;
            ext = sort([pos(:); neg(:)]);
        end

        if numel(ext) < 2, motivo(k)=3; continue, end

        cand_a = []; cand_b = []; cand_s = [];
        for jj = 1:numel(ext)-1
            e1 = ext(jj);
            e2 = ext(jj+1);
            if sign(w(e1)) == sign(w(e2)), continue, end
            sep = (e2-e1)/fs;
            if sep < p.sep_min || sep > p.sep_max, continue, end
            if isfield(p,'dist_min_ms')
                centro = ini_v + round((e1+e2)/2) - 1;
                dist   = (qrs_on - centro)/fs*1000;
                if dist < p.dist_min_ms || dist > p.dist_max_ms, continue, end
            end
            cand_a(end+1) = e1; %#ok<AGROW>
            cand_b(end+1) = e2; %#ok<AGROW>
            cand_s(end+1) = min(abs(w(e1)),abs(w(e2))); %#ok<AGROW>
        end

        if isempty(cand_s), motivo(k)=4; continue, end

        if isfield(p,'preferir_cercano') && p.preferir_cercano
            elegibles = find(cand_s >= p.frac_score*max(cand_s));
            [~, ie]   = max(cand_b(elegibles));
            sel       = elegibles(ie);
        else
            [~, sel] = max(cand_s);
        end

        ia = cand_a(sel);
        ib = cand_b(sel);
        ia_g = ini_v + ia - 1;
        ib_g = ini_v + ib - 1;
        s = sign(w(ia));

        jj = salida_umbral(s*w(ia:-1:1), p.frac_borde*abs(w(ia)), persist);
        ini_cg = ini_v + (ia - jj + 1) - 1;
        jj = salida_umbral(-s*w(ib:end), p.frac_borde*abs(w(ib)), persist);
        fin_cg = ini_v + (ib + jj - 1) - 1;

        g3 = max(1,round(0.003*fs));
        pq_a = fin_cg + g3;
        pq_b = qrs_on - g3;
        if pq_b - pq_a >= round(0.008*fs)
            iso = median(xsm(pq_a:pq_b));
        else
            pp_b = ini_cg - round(0.005*fs);
            pp_a = pp_b - round(0.030*fs);
            if pp_a < 1 || pp_b <= pp_a, motivo(k)=9; continue, end
            iso = median(xsm(pp_a:pp_b));
        end

        r20   = round(0.020*fs);
        seg_a = max(1,ia_g-r20):min(N,ia_g+r20);
        seg_b = max(1,ib_g-r20):min(N,ib_g+r20);
        if s > 0
            [~,ma] = max(Wf(seg_a));
            [~,mb] = min(Wf(seg_b));
        else
            [~,ma] = min(Wf(seg_a));
            [~,mb] = max(Wf(seg_b));
        end
        fa = seg_a(ma);
        fb = seg_b(mb);
        pend_a = Wf(fa)/sgf;
        pend_b = Wf(fb)/sgf;

        ini_t = fa + (iso - xsm(fa))/pend_a;
        fin_t = fb + (iso - xsm(fb))/pend_b;
        if ~isfinite(ini_t), ini_t = ini_cg; end
        if ~isfinite(fin_t), fin_t = fin_cg; end
        ini_t = min(max(ini_t, ini_cg), fa);
        fin_t = max(min(fin_t, fin_cg), fb);

        ini_g = round(ini_t + p.mezcla_borde*(ini_cg - ini_t));
        fin_g = round(fin_t + p.mezcla_borde*(fin_cg - fin_t));
        fin_g = min(fin_g, qrs_on - 1);

        dur = (fin_g - ini_g)/fs;
        if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end

        pq_a = fin_g + g3;
        pq_b = qrs_on - g3;
        if pq_b - pq_a >= round(0.008*fs)
            iso_final = median(xsm(pq_a:pq_b));
        else
            iso_final = iso;
        end

        seg = w(ia:ib);
        zc  = find(seg(1:end-1).*seg(2:end) <= 0, 1, 'first');
        if isempty(zc), motivo(k)=4; continue, end
        c0 = ia + zc - 1;
        rr = round(0.015*fs);
        aa = max(1, c0-rr);
        bb = min(L, c0+rr);
        if s > 0
            [~,m] = max(xs(aa:bb));
        else
            [~,m] = min(xs(aa:bb));
        end
        pico_g = ini_v + (aa + m - 1) - 1;

        if pico_g <= ini_g || pico_g >= fin_g, motivo(k)=5; continue, end

        amp = xsm(pico_g) - iso_final;
        if abs(amp) < amp_min, motivo(k)=6; continue, end
        if sign(amp) ~= s,     motivo(k)=7; continue, end

        if isfield(p,'borde_P') && strcmpi(p.borde_P,'umbral')
            g10 = round(0.010*fs); g30 = round(0.030*fs);
            b_a = max(1, ini_cg - g30):max(1, ini_cg - 1);
            if numel(b_a) < 3, b_a = max(1,ini_cg-g10):ini_cg; end
            base_a = median(xsm(b_a));
            b_b = min(N, fin_cg + 1):min(N, max(fin_cg + 1, qrs_on - 1));
            if numel(b_b) < 3, base_b = iso_final; else, base_b = median(xsm(b_b)); end
            thr_a = p.frac_amp_borde*abs(xsm(pico_g) - base_a);
            thr_b = p.frac_amp_borde*abs(xsm(pico_g) - base_b);
            j = pico_g;
            while j > ini_cg && s*(xsm(j) - base_a) > thr_a
                j = j - 1;
            end
            ini_g = j;
            j = pico_g;
            while j < min(fin_cg, qrs_on - 1) && s*(xsm(j) - base_b) > thr_b
                j = j + 1;
            end
            fin_g = j;
            dur = (fin_g - ini_g)/fs;
            if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end
        end

        inicio_P(k)  = ini_g;
        pico_P(k)    = pico_g;
        fin_P(k)     = fin_g;
        iso_k(k)     = iso_final;
        polaridad(k) = s;
    end

    % Validacion entre latidos
    PR     = (ubicaciones_Q - pico_P)/fs;
    valido = ~isnan(PR);
    n_incoherentes = 0;
    if nnz(valido) >= 4
        m   = median(PR(valido));
        d   = 1.4826*median(abs(PR(valido)-m));
        tol = max(0.040, 3*d);
        pol_med = sign(median(polaridad(valido)));
        malos = valido & (abs(PR-m) > tol | polaridad ~= pol_med);
        n_incoherentes = nnz(malos);
        motivo(malos)   = 8;
        inicio_P(malos) = NaN;
        pico_P(malos)   = NaN;
        fin_P(malos)    = NaN;
    end

    r.x              = x;
    r.W              = W;
    r.Wf             = Wf;
    r.R              = ubicaciones_R;
    r.Q              = ubicaciones_Q;
    r.qrs_on         = qrs_on_k;
    r.inicio_P       = inicio_P;
    r.pico_P         = pico_P;
    r.fin_P          = fin_P;
    r.iso            = iso_k;
    r.polaridad      = polaridad;
    r.motivo         = motivo;
    r.amp_R          = amp_R;
    r.amp_min        = amp_min;
    r.n_incoherentes = n_incoherentes;
    r.Q_estimada     = Q_estimada;
end



function [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs)
% Mismo algoritmo que detectar_QRS (pasa-banda 5-20 Hz, derivada, cuadrado,
% integracion de 150 ms, R = maximo cercano, Q = minimo previo mas cercano).
    senal = double(senal(:));

    [b, a] = butter(3, [5 20]/(fs/2), 'bandpass');
    senal_qrs = filtfilt(b, a, senal);

    derivada        = diff(senal_qrs);
    senal_cuadrada  = derivada .^ 2;
    senal_integrada = movmean(senal_cuadrada, round(0.150 * fs));

    distancia_minima = round(0.250 * fs);
    umbral = 0.30 * max(senal_integrada);

    [~, ubicaciones_qrs] = findpeaks(senal_integrada, ...
        'MinPeakHeight', umbral, 'MinPeakDistance', distancia_minima);

    ubicaciones_R = zeros(size(ubicaciones_qrs));
    ventana_R = round(0.100 * fs);
    for k = 1:length(ubicaciones_qrs)
        inicio = max(1, ubicaciones_qrs(k) - ventana_R);
        fin    = min(length(senal), ubicaciones_qrs(k) + ventana_R);
        [~, posicion] = max(senal(inicio:fin));
        ubicaciones_R(k) = inicio + posicion - 1;
    end
    ubicaciones_R = unique(ubicaciones_R);

    ventana_Q          = round(0.100 * fs);
    distancia_minima_Q = round(0.010 * fs);
    distancia_maxima_Q = round(0.100 * fs);
    ubicaciones_Q = nan(size(ubicaciones_R));

    for k = 1:length(ubicaciones_R)
        R = ubicaciones_R(k);
        inicio_Q = max(1, R - ventana_Q);
        fin_Q    = R - distancia_minima_Q;
        if fin_Q <= inicio_Q, continue, end

        segmento_Q = senal(inicio_Q:fin_Q);
        suavizado = max(1, round(0.008 * fs));
        segmento_suave = movmean(segmento_Q, suavizado);
        linea_base = median(segmento_Q);

        [~, loc_minimos] = findpeaks(-segmento_suave, 'MinPeakDistance', round(0.012 * fs));
        if isempty(loc_minimos), continue, end
        loc_minimos = loc_minimos + inicio_Q - 1;

        distancia_R = R - loc_minimos;
        candidatos = loc_minimos(distancia_R >= distancia_minima_Q & ...
                                 distancia_R <= distancia_maxima_Q);
        if isempty(candidatos), continue, end

        profundidad = linea_base - senal(candidatos);
        amplitud_R = abs(senal(R) - linea_base);
        umbral_Q   = max(0.01 * amplitud_R, 0.002);
        candidatos_validos = candidatos(profundidad >= umbral_Q);
        if isempty(candidatos_validos), continue, end

        [~, indice_Q] = min(R - candidatos_validos);
        ubicaciones_Q(k) = candidatos_validos(indice_Q);
    end
end



function y = quitar_linea_base(x,fs)
    lb = movmedian(x, 2*floor(0.100*fs)+1);
    lb = movmedian(lb, 2*floor(0.300*fs)+1);
    y  = x - lb;
end



function [W,sg] = wavelet_gauss1(x,fs,sigma_s)
    sg  = max(1.5, sigma_s*fs);
    M   = ceil(4*sg);
    t   = (-M:M)';
    g   = exp(-t.^2/(2*sg^2));
    g   = g/sum(g);
    psi = -(t/sg^2).*g;
    W   = conv(x(:), psi, 'same')*sg;
end



function idx = salida_umbral(v,th,persist)
    idx = primera_racha(v,th,persist);
    if ~isnan(idx), return, end
    idx = primera_racha(v,th,1);
    if ~isnan(idx), return, end
    a = abs(v(:));
    for i = 2:numel(a)-1
        if a(i) <= a(i-1) && a(i) <= a(i+1)
            idx = i;
            return
        end
    end
    [~,idx] = min(a);
end



function idx = primera_racha(v,th,persist)
    cont = 0;
    idx  = NaN;
    for i = 1:numel(v)
        if v(i) < th
            cont = cont + 1;
        else
            cont = 0;
        end
        if cont >= persist
            idx = i - persist + 1;
            return
        end
    end
end