%% EVALUACION DE LOS DETECTORES DE QRS Y ONDA P - SEÑALES YA FILTRADAS (FIR 501)
% ==========================================================
% Reemplaza a evaluacion_detectores_final.m y a la version de precision
% para las señales guardadas por filtrar_fir501.m:
%
%   Tesis\Señales_filtradas_FIR501\FA\*.mat
%   Tesis\Señales_filtradas_FIR501\ACV\*.mat
%
% Cada .mat tiene ecg_fir501 (muestras x derivaciones, YA FILTRADO con el
% FIR de 501 coeficientes), fs y sig_name. Aca NO se vuelve a filtrar: el
% detector se aplica directamente sobre ecg_fir501.
%
% Referencia: machine_measurements (un valor por registro).
%   P presente : p_onset, p_end y qrs_onset validos (29999 = no medido)
%   P ausente  : p_onset y p_end no medidos
%
% Metricas (con IC 95 % de Wilson), por grupo (FA, ACV y total):
%   QRS  : sensibilidad y precision latido a latido (registros con P).
%   P    : sensibilidad y precision de PRESENCIA de la onda P, por registro.
%          La precision solo tiene sentido si hay registros SIN P
%          (EV_INCLUIR_SIN_P = true); si no, es 100 % por construccion.
%
% Se puede cortar y volver a correr: retoma desde checkpoint_evaluacion.mat.
% Si se cambian parametros del detector, BORRAR ese archivo antes de correr.
% ==========================================================

clear; clc; close all;

%% ================= CONFIGURACION =================
DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');
GRUPOS       = {'FA', 'ACV'};
MACHINE_FILE = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA   = fullfile(DIR_SENALES, 'evaluacion');

EV_DERIVACION      = 'II';
EV_TOL_RR_PCT      = 5;      % tolerancia del RR por registro (%)
EV_TOL_P_MS        = 20;     % tolerancia de PR y duracion de P (ms)
EV_MIN_PCT_LATIDOS = 30;     % % de latidos con P para "P presente"
EV_INCLUIR_SIN_P   = true;   % incluir registros sin P (necesario para la precision de presencia)
EV_EXCLUIR_NAN     = true;   % excluir registros con datos faltantes (NaN) en las derivaciones usadas
EV_N_CON_P         = 300;    % registros CON P por grupo FA / ACV (Inf = todos)
EV_N_SIN_P         = 0;      % registros SIN P tomados de las carpetas FA / ACV (0 = ninguno)
% Registros SIN onda P de validacion (carpeta propia). Pueden ser .mat ya
% filtrados (ecg_fir501) o .hea + .dat originales: en ese caso se filtran
% aca con filtrar_ecg (FIR 501), igual que el resto.
DIR_SIN_P          = fullfile(DIR_TESIS, 'validacion_sin_p');
EV_N_SIN_P_VAL     = Inf;    % cuantos usar de esa carpeta (Inf = todos)
EV_SEMILLA         = 2;      % seleccion aleatoria reproducible
EV_GUARDAR_CADA    = 200;    % checkpoint cada N registros
OBJ_QRS            = 99;     % objetivo de sensibilidad y precision del QRS (%)
OBJ_P              = 90;     % objetivo de sensibilidad y precision de la onda P (%)
% Registros usados para AJUSTAR el detector (se excluyen: la evaluacion debe
% hacerse con registros que el detector no "vio"). Deben estar en la carpeta
% desde donde se corre el script; si no estan, se avisa y no se excluyen.
EV_EXCLUIR_CSV     = {'registros_ajuste.csv', 'evaluacion_detectores_filtros.csv'};

%% ================= PARAMETROS DEL DETECTOR (los mismos de la evaluacion) =================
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
p.medicion_P     = 'mediana';   % mediana latido a latido en II
p.ubic_min_lat       = 1;
p.ubic_max_iqr_PR_ms = Inf;
p.corr_PR_ms  = 0;
p.corr_Dur_ms = 0;
p.relajar_extremos = false;

%% ================= ARCHIVOS DE SALIDA =================
if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
ARCH_CHECK = fullfile(DIR_SALIDA, 'checkpoint_evaluacion.mat');
ARCH_REG   = fullfile(DIR_SALIDA, 'evaluacion_FIR501_registros.csv');
ARCH_RES   = fullfile(DIR_SALIDA, 'evaluacion_FIR501_resumen.csv');
ARCH_OMIT  = fullfile(DIR_SALIDA, 'evaluacion_FIR501_omitidos.csv');

%% ================= MACHINE_MEASUREMENTS =================
fprintf('Leyendo machine_measurements...\n');
vars = {'study_id','rr_interval','p_onset','p_end','qrs_onset'};
opts = detectImportOptions(MACHINE_FILE);
opts.SelectedVariableNames = vars;
opts = setvartype(opts, vars(2:end), 'double');
mm = readtable(MACHINE_FILE, opts);
for v = vars(2:end)
    c = mm.(v{1}); c(c >= 29999 | c < 0) = NaN; mm.(v{1}) = c;
end
ids_mm = erase(strtrim(string(mm.study_id)), "s");

%% ================= REGISTROS A EXCLUIR (ajuste) =================
excluir = strings(0,1);
for a = 1:numel(EV_EXCLUIR_CSV)
    if isfile(EV_EXCLUIR_CSV{a})
        t_ex = readtable(EV_EXCLUIR_CSV{a}, 'VariableNamingRule', 'preserve');
        excluir = [excluir; string(t_ex.Study_ID)]; %#ok<AGROW>
    else
        fprintf('ATENCION: no se encontro %s (no se excluyen esos registros de ajuste).\n', ...
            EV_EXCLUIR_CSV{a});
    end
end
excluir = unique(excluir);

%% ================= SELECCION DE REGISTROS =================
rng(EV_SEMILLA);
sel_id = strings(0,1); sel_gr = strings(0,1); sel_arch = strings(0,1); sel_loc = zeros(0,1);

fprintf('\n');
for g = 1:numel(GRUPOS)
    d = dir(fullfile(DIR_SENALES, GRUPOS{g}, '*.mat'));
    if isempty(d)
        fprintf('ATENCION: no hay .mat en %s\n', fullfile(DIR_SENALES, GRUPOS{g}));
        continue
    end
    ids  = erase(string({d.name}'), ".mat");
    arch = string(fullfile({d.folder}', {d.name}'));

    [tf, loc] = ismember(ids, ids_mm);
    rr = nan(size(ids)); pon = rr; pof = rr; qon = rr;
    rr(tf)  = mm.rr_interval(loc(tf));
    pon(tf) = mm.p_onset(loc(tf));
    pof(tf) = mm.p_end(loc(tf));
    qon(tf) = mm.qrs_onset(loc(tf));

    conP = tf & ~isnan(pon) & ~isnan(pof) & ~isnan(qon) & ~isnan(rr);
    sinP = tf & isnan(pon) & isnan(pof) & ~isnan(rr);
    excl = ismember(ids, excluir);
    % Muestreo por separado de registros con P y sin P
    idx_c = find(conP & ~excl);
    idx_s = find(sinP & ~excl);
    if ~EV_INCLUIR_SIN_P, idx_s = idx_s([]); end
    idx_c = idx_c(randperm(numel(idx_c), min(EV_N_CON_P, numel(idx_c))));
    idx_s = idx_s(randperm(numel(idx_s), min(EV_N_SIN_P, numel(idx_s))));
    idx = sort([idx_c; idx_s]);
    if EV_INCLUIR_SIN_P && EV_N_SIN_P > 0 && numel(idx_s) < 20
        fprintf('  ATENCION (%s): solo %d registros sin P; la precision de presencia sera poco confiable.\n', ...
            GRUPOS{g}, numel(idx_s));
    end

    fprintf(['%s: %d archivos | con P %d | sin P %d | sin dato en machine_measurements %d | ' ...
             'otros (P incompleta o sin RR) %d | excluidos por ajuste %d | se evaluan %d con P + %d sin P\n'], ...
        GRUPOS{g}, numel(ids), nnz(conP), nnz(sinP), nnz(~tf), ...
        nnz(tf & ~conP & ~sinP), nnz(excl & (conP | sinP)), numel(idx_c), numel(idx_s));

    sel_id   = [sel_id;   ids(idx)];                          %#ok<AGROW>
    sel_gr   = [sel_gr;   repmat(string(GRUPOS{g}), numel(idx), 1)]; %#ok<AGROW>
    sel_arch = [sel_arch; arch(idx)];                         %#ok<AGROW>
    sel_loc  = [sel_loc;  loc(idx)];                          %#ok<AGROW>
end

% ---- Registros SIN P de validacion (carpeta propia) ----
if EV_INCLUIR_SIN_P && isfolder(DIR_SIN_P)
    d = [dir(fullfile(DIR_SIN_P, '**', '*.mat')); dir(fullfile(DIR_SIN_P, '**', '*.hea'))];
    if isempty(d)
        fprintf('ATENCION: no hay .mat ni .hea en %s\n', DIR_SIN_P);
    else
        ids  = regexprep(string({d.name}'), '\.(mat|hea)$', '');
        arch = string(fullfile({d.folder}', {d.name}'));
        [ids, iu] = unique(ids, 'stable');   % si hay .mat y .hea del mismo registro, se usa el .mat
        arch = arch(iu);

        [tf, loc] = ismember(ids, ids_mm);
        rr = nan(size(ids)); pon = rr; pof = rr;
        rr(tf)  = mm.rr_interval(loc(tf));
        pon(tf) = mm.p_onset(loc(tf));
        pof(tf) = mm.p_end(loc(tf));
        sinP = tf & isnan(pon) & isnan(pof) & ~isnan(rr);
        excl = ismember(ids, excluir);

        idx = find(sinP & ~excl);
        idx = sort(idx(randperm(numel(idx), min(EV_N_SIN_P_VAL, numel(idx)))));

        fprintf(['SIN_P (validacion_sin_p): %d registros | sin P segun el equipo %d | ' ...
                 'con P o P incompleta (se descartan) %d | sin dato en machine_measurements %d | ' ...
                 'excluidos por ajuste %d | se evaluan %d\n'], ...
            numel(ids), nnz(sinP), nnz(tf & ~sinP), nnz(~tf), nnz(excl & sinP), numel(idx));

        sel_id   = [sel_id;   ids(idx)];
        sel_gr   = [sel_gr;   repmat("SIN_P", numel(idx), 1)];
        sel_arch = [sel_arch; arch(idx)];
        sel_loc  = [sel_loc;  loc(idx)];
    end
elseif EV_INCLUIR_SIN_P
    fprintf('ATENCION: no se encontro la carpeta %s (no habra registros sin P).\n', DIR_SIN_P);
end

if isempty(sel_id), error('No hay registros para evaluar.'); end

%% ================= CHECKPOINT =================
filas = {}; hechos_ids = strings(0,1); omitidos = strings(0,3);
if isfile(ARCH_CHECK)
    S = load(ARCH_CHECK);
    filas = S.filas; hechos_ids = S.hechos_ids; omitidos = S.omitidos;
    fprintf('\nSe retoma el checkpoint: %d evaluados, %d omitidos.\n', ...
        numel(hechos_ids), size(omitidos,1));
end

% Clave = Study_ID|Grupo (un mismo ECG puede estar en las carpetas FA y ACV)
clave_sel = sel_id + "|" + sel_gr;
pend = find(~ismember(clave_sel, [hechos_ids; omitidos(:,1) + "|" + omitidos(:,2)]));
n_dobles = numel(intersect(sel_id(sel_gr == "FA"), sel_id(sel_gr == "ACV")));
if n_dobles > 0
    fprintf('Nota: %d ECG seleccionados estan en las carpetas FA y ACV a la vez.\n', n_dobles);
end
fprintf('\nPendientes: %d de %d registros\n\n', numel(pend), numel(sel_id));

%% ================= EVALUACION =================
t0 = tic; nuevos = 0;

for ii = 1:numel(pend)
    i  = pend(ii);
    id = sel_id(i);

    try
        [X, fs, nombres, ya_filtrada] = leer_registro(sel_arch(i));

        c_II = find(strcmpi(nombres, EV_DERIVACION), 1);
        if isempty(c_II), error('sin derivacion %s', EV_DERIVACION); end
        chs = canales_lista(nombres, c_II, p.deriv_presencia);
        Xp  = X(:, chs);

        if any(isnan(Xp(:)))
            if EV_EXCLUIR_NAN
                error('datos faltantes (NaN) en las derivaciones usadas');
            else
                Xp(isnan(Xp)) = 0;
            end
        end
        if ~ya_filtrada                          % .hea/.dat originales
            [~, ~, Xp] = filtrar_ecg(Xp, fs, '');  % mismo FIR 501 que el resto
            Xp = double(Xp);
        end

        % ---- Deteccion en II ----
        rk = detectar_onda_P(Xp(:,1), fs, p);
        n_lat = numel(rk.Q);

        % ---- Presencia de P (multiderivacion + P anclada al QRS) ----
        [pct_P, iqr_rp] = presencia_P(Xp, fs, p, rk);
        P_det = (pct_P >= EV_MIN_PCT_LATIDOS && ...
                 (isinf(p.presencia_max_iqr_RP_ms) || ...
                  (~isnan(iqr_rp) && iqr_rp <= p.presencia_max_iqr_RP_ms))) || ...
                (pct_P >= p.presencia_pct_alto && ~isnan(iqr_rp) && ...
                 iqr_rp <= p.presencia_max_iqr_alto_ms);

        % ---- Ubicacion (mediana latido a latido en II) ----
        [DurP_det, PR_det, iqr_PR, n_med] = medir_P_mediana(rk, fs);
        PR_det   = PR_det   - p.corr_PR_ms;
        DurP_det = DurP_det - p.corr_Dur_ms;
        ubic_conf = ubicacion_confiable(PR_det, DurP_det, iqr_PR, n_med, p);

        % ---- Referencia del equipo ----
        k_mm     = sel_loc(i);
        RR_ref   = mm.rr_interval(k_mm);
        DurP_ref = mm.p_end(k_mm) - mm.p_onset(k_mm);
        PR_ref   = mm.qrs_onset(k_mm) - mm.p_onset(k_mm);
        P_ref    = ~isnan(DurP_ref);

        err_PR   = PR_det - PR_ref;
        err_DurP = DurP_det - DurP_ref;

        if P_ref && P_det,      clase1 = 'VP';
        elseif P_ref && ~P_det, clase1 = 'FN';
        elseif ~P_ref && P_det, clase1 = 'FP';
        else,                   clase1 = 'VN';
        end
        if strcmp(clase1, 'VP')
            if ~ubic_conf
                clase2 = 'FN';                   % P presente pero sin ubicar
            elseif abs(err_PR) <= EV_TOL_P_MS && abs(err_DurP) <= EV_TOL_P_MS
                clase2 = 'VP';
            else
                clase2 = 'FP+FN';                % P mal ubicada
            end
        else
            clase2 = clase1;
        end

        % ---- QRS ----
        if numel(rk.R) >= 2
            RR_det = median(diff(rk.R)) / fs * 1000;
        else
            RR_det = NaN;
        end
        err_RR_pct = 100 * abs(RR_det - RR_ref) / RR_ref;
        QRS_ok     = err_RR_pct <= EV_TOL_RR_PCT;

        % QRS latido a latido estimado con el RR del equipo
        RRs = RR_ref/1000*fs;
        Rk  = sort(rk.R(:));
        N_k = size(Xp,1);
        if numel(Rk) >= 2 && isfinite(RRs)
            dRR    = diff(Rk);
            FP_qrs = nnz(dRR < 0.6*RRs);
            FN_qrs = sum(max(0, round(dRR/RRs) - 1));
            FN_qrs = FN_qrs + max(0, floor((Rk(1) - 1)/RRs - 0.5)) ...
                            + max(0, floor((N_k - Rk(end))/RRs - 0.5));
            TP_qrs = numel(Rk) - FP_qrs;
        else
            FP_qrs = NaN; FN_qrs = NaN; TP_qrs = NaN;
        end

        filas(end+1, :) = {char(id), char(sel_gr(i)), n_lat, pct_P, iqr_rp, ...
            RR_ref, RR_det, err_RR_pct, QRS_ok, P_ref, P_det, ...
            DurP_ref, DurP_det, err_DurP, PR_ref, PR_det, err_PR, ...
            ubic_conf, clase1, clase2, TP_qrs, FP_qrs, FN_qrs}; %#ok<SAGROW>
        hechos_ids(end+1, 1) = id + "|" + sel_gr(i); %#ok<SAGROW>
        nuevos = nuevos + 1;

    catch ME
        omitidos(end+1, :) = [id, sel_gr(i), string(ME.message)]; %#ok<SAGROW>
        if size(omitidos,1) <= 10
            fprintf('  %s omitido: %s\n', id, ME.message);
        end
    end

    if mod(ii, EV_GUARDAR_CADA) == 0 || ii == numel(pend)
        save(ARCH_CHECK, 'filas', 'hechos_ids', 'omitidos');
    end
    if mod(ii, 100) == 0 || ii == numel(pend)
        t = toc(t0);
        fprintf('  %d/%d | evaluados %d | omitidos %d | faltan ~%.0f min\n', ...
            ii, numel(pend), numel(hechos_ids), size(omitidos,1), ...
            t/max(ii,1)*(numel(pend)-ii)/60);
    end
end

if isempty(filas), error('No se pudo evaluar ningun registro.'); end

%% ================= TABLA POR REGISTRO =================
T = cell2table(filas, 'VariableNames', {'Study_ID','Grupo','Latidos', ...
    'Pct_latidos_P','IQR_RP_ms','RR_equipo_ms','RR_detectado_ms','Error_RR_pct', ...
    'QRS_correcto','P_equipo','P_detectada','DurP_equipo_ms','DurP_detectada_ms', ...
    'Error_DurP_ms','PR_equipo_ms','PR_detectado_ms','Error_PR_ms', ...
    'Ubicacion_confiable','Clase_presencia','Clase_ubicacion', ...
    'QRS_VP','QRS_FP','QRS_FN'});

% Solo los registros de la seleccion ACTUAL (el checkpoint puede tener
% registros de corridas anteriores con otra seleccion)
clave_T = string(T.Study_ID) + "|" + string(T.Grupo);
ok_T = find(ismember(clave_T, clave_sel));
[~, iu] = unique(clave_T(ok_T), 'last');     % sin duplicados
T = T(sort(ok_T(iu)), :);
if ~isempty(omitidos)
    omitidos = omitidos(ismember(omitidos(:,1) + "|" + omitidos(:,2), clave_sel), :);
end
fprintf('\nRegistros usados en las metricas: %d (omitidos de la seleccion: %d)\n', ...
    height(T), size(omitidos,1));
writetable(T, ARCH_REG);

if ~isempty(omitidos)
    writetable(array2table(omitidos, 'VariableNames', {'Study_ID','Grupo','Motivo'}), ARCH_OMIT);
end

%% ================= METRICAS =================
nombres_g = [GRUPOS, {'Total'}];
R = struct([]);
for g = 1:numel(nombres_g)
    % Los registros SIN P de validacion se suman a cada grupo (FA, ACV y
    % total): son los que permiten medir falsos positivos (precision y
    % especificidad de presencia).
    if strcmp(nombres_g{g}, 'Total')
        t = T;
    else
        t = T(ismember(T.Grupo, {nombres_g{g}, 'SIN_P'}), :);
    end
    if height(t) == 0, continue, end
    r = metricas_grupo(t);
    r.Grupo = nombres_g{g};
    r.n_omit = nnz(strcmp(nombres_g{g}, 'Total') | omitidos(:,2) == string(nombres_g{g}));
    if isempty(R), R = r; else, R(end+1) = r; end %#ok<AGROW>
end

%% ================= INFORME =================
fmt  = @(s, lo, hi) sprintf('%6.2f %% (%6.2f-%6.2f)', s, lo, hi);
lin  = repmat('=', 1, 110);
sep  = repmat('-', 1, 110);
ng   = numel(R);
ANCHO = 26;

fprintf('\n%s\n', lin);
fprintf(' RESULTADOS - SENSIBILIDAD Y PRECISION DE LOS DETECTORES\n');
fprintf(' Señal filtrada con FIR 501 - derivacion %s - entre parentesis: IC 95 %% (Wilson)\n', EV_DERIVACION);
fprintf('%s\n', lin);

% ---- Muestra ----
fprintf('\nMUESTRA EVALUADA\n');
for k = 1:ng
    fprintf('  %-6s %4d registros con onda P  +  %3d registros sin onda P\n', ...
        R(k).Grupo, R(k).nConP, R(k).nSinP);
end
fprintf('  Los registros sin onda P son los mismos para FA y ACV. Omitidos (NaN o errores): %d\n', ...
    R(end).n_omit);

% ---- Tabla principal ----
fprintf('\n%-24s', '');
for k = 1:ng, fprintf('| %-*s', ANCHO, R(k).Grupo); end
fprintf('\n%s\n', sep);
filas_inf = {'QRS     Sensibilidad', 'SeQ';
             'QRS     Precision',    'PrQ';
             'Onda P  Sensibilidad', 'SeP';
             'Onda P  Precision',    'PrP'};
for f = 1:size(filas_inf, 1)
    c = filas_inf{f,2};
    fprintf('%-24s', filas_inf{f,1});
    for k = 1:ng
        fprintf('| %-*s', ANCHO, fmt(R(k).(c), R(k).([c 'l']), R(k).([c 'h'])));
    end
    fprintf('\n');
    if f == 2, fprintf('%s\n', sep); end
end
fprintf('%s\n', sep);
fprintf('QRS: latido a latido, en los registros con onda P.  Onda P: por registro.\n');
if any([R.nSinP] == 0)
    fprintf('(NaN = sin registros sin onda P: la precision de la onda P no es evaluable.)\n');
end

% ---- Detalle de los conteos ----
fprintf('\nDETALLE\n');
for k = 1:ng
    fprintf(['  %-6s QRS: %5d latidos | %3d perdidos (FN) | %3d de mas (FP)     ' ...
             'Onda P: VP %3d | FN %3d | FP %3d | VN %3d\n'], R(k).Grupo, ...
        R(k).latQ, R(k).FNq, R(k).FPq, R(k).VP, R(k).FN, R(k).FP, R(k).VN);
end

% ---- Objetivos ----
marca = @(v, o) ternario(v >= o, 'cumple', 'NO cumple');
fprintf('\nOBJETIVOS (QRS >= %g %% | onda P >= %g %%)\n', OBJ_QRS, OBJ_P);
for k = 1:ng
    fprintf('  %-6s QRS: sensibilidad %s, precision %s   |   Onda P: sensibilidad %s, precision %s\n', ...
        R(k).Grupo, marca(R(k).SeQ, OBJ_QRS), marca(R(k).PrQ, OBJ_QRS), ...
        marca(R(k).SeP, OBJ_P), marca(R(k).PrP, OBJ_P));
end
fprintf(['Nota: la precision de la onda P depende de la proporcion de registros con y sin\n' ...
         'onda P de la muestra (ver MUESTRA EVALUADA).\n']);

% ---- Texto para la tesis ----
fprintf('\n%s\nTEXTO PARA LA TESIS\n%s\n', lin, lin);
k = ng;   % total
fprintf(['Los detectores se evaluaron sobre las señales filtradas con el filtro FIR de 501 ' ...
         'coeficientes (%d registros con onda P y %d sin onda P; %d excluidos por datos ' ...
         'faltantes o errores de lectura), tomando como referencia las mediciones automaticas ' ...
         'del electrocardiografo incluidas en MIMIC-IV-ECG (machine_measurements).\n'], ...
    R(k).nConP, R(k).nSinP, R(k).n_omit);
for k = 1:ng
    fprintf(['%s: QRS sensibilidad %.2f %% (IC 95 %%: %.2f-%.2f %%) y precision %.2f %% ' ...
             '(IC 95 %%: %.2f-%.2f %%) sobre %d latidos; onda P sensibilidad %.1f %% ' ...
             '(IC 95 %%: %.1f-%.1f %%)'], R(k).Grupo, R(k).SeQ, R(k).SeQl, R(k).SeQh, ...
        R(k).PrQ, R(k).PrQl, R(k).PrQh, R(k).latQ, R(k).SeP, R(k).SePl, R(k).SePh);
    if ~isnan(R(k).PrP)
        fprintf(' y precision %.1f %% (IC 95 %%: %.1f-%.1f %%)', R(k).PrP, R(k).PrPl, R(k).PrPh);
    end
    fprintf('.\n');
end

% ---- Resumen en CSV ----
writetable(struct2table(R), ARCH_RES);
fprintf('\nDetalle por registro: %s\nResumen: %s\n', ARCH_REG, ARCH_RES);
if ~isempty(omitidos), fprintf('Omitidos: %s\n', ARCH_OMIT); end

% ---- Figura ----
figure('Name', 'Sensibilidad y precision - FIR 501', 'Color', 'w', 'Position', [100 100 1100 450]);
paneles = {[[R.SeQ]' [R.PrQ]'], 'Detector de QRS (latido a latido)', OBJ_QRS;
           [[R.SeP]' [R.PrP]'], 'Detector de onda P (por registro)', OBJ_P};
for s_ = 1:2
    subplot(1, 2, s_);
    datos_ = paneles{s_,1};
    hb = bar(1:ng, datos_);
    set(gca, 'XTick', 1:ng, 'XTickLabel', {R.Grupo});
    hb(1).FaceColor = [0.20 0.45 0.75]; hb(2).FaceColor = [0.95 0.60 0.20];
    hold on; grid on;
    lo_ = max(0, floor(min([datos_(:); paneles{s_,3}]) - 3));
    ylim([lo_ 101]);
    plot([0.5 ng+0.5], paneles{s_,3}*[1 1], 'k--', 'LineWidth', 1);
    try
        for j_ = 1:2
            text(hb(j_).XEndPoints, hb(j_).YEndPoints, compose('%.1f', hb(j_).YData), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
        end
    catch
    end
    ylabel('%'); title(paneles{s_,2});
    legend({'Sensibilidad', 'Precision', sprintf('Objetivo %g %%', paneles{s_,3})}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal');
end


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end


function [X, fs, nombres, ya_filtrada] = leer_registro(ruta)
% .mat de filtrar_fir501.m (ecg_fir501, ya filtrado) o .hea + .dat WFDB
% originales (sin filtrar).
    ruta = char(ruta);
    [~, ~, ext] = fileparts(ruta);
    if strcmpi(ext, '.mat')
        S = load(ruta);
        if isfield(S, 'ecg_fir501')
            X = double(S.ecg_fir501); ya_filtrada = true;
        else
            error('el .mat no tiene ecg_fir501');
        end
        fs = double(S.fs);
        nombres = strtrim(string(S.sig_name));
    else
        [X, fs, sn] = leer_wfdb(ruta);
        nombres = strtrim(string(sn));
        ya_filtrada = false;
    end
end


function [ecg, fs, sig_name] = leer_wfdb(ruta_hea)
% Lector WFDB minimo (formato 16, como MIMIC-IV-ECG). Devuelve mV.
    L = strtrim(readlines(ruta_hea));
    L = L(L ~= "" & ~startsWith(L, "#"));
    cab = split(L(1));
    nsig = str2double(cab(2));
    fs   = str2double(extractBefore(cab(3) + "/", "/"));
    gain = zeros(1,nsig); base = zeros(1,nsig); sig_name = cell(1,nsig);
    for s = 1:nsig
        c = split(L(1+s));
        if ~startsWith(c(2), "16"), error('formato %s no soportado', c(2)); end
        dat = c(1);
        gtxt = extractBefore(c(3) + "/", "/");
        if contains(gtxt, "(")
            base(s) = str2double(extractBetween(gtxt, "(", ")"));
            gtxt = extractBefore(gtxt, "(");
        else
            base(s) = str2double(c(5));
        end
        gain(s) = str2double(gtxt); if gain(s) == 0, gain(s) = 200; end
        if numel(c) >= 9, sig_name{s} = char(strjoin(c(9:end), " ")); else, sig_name{s} = sprintf('ch%d', s); end
    end
    fid = fopen(fullfile(fileparts(ruta_hea), dat), 'r', 'ieee-le');
    if fid < 0, error('no se pudo abrir %s', dat); end
    x = fread(fid, [nsig, Inf], 'int16=>double')'; fclose(fid);
    x(x == -32768) = NaN;
    ecg = (x - base) ./ gain;
end


function r = metricas_grupo(t)
    z = 1.96;
    conP = logical(t.P_equipo);
    r.nConP = nnz(conP); r.nSinP = nnz(~conP);

    % QRS latido a latido (registros con P = ritmo sinusal)
    q = conP & ~isnan(t.QRS_VP);
    VPq = sum(t.QRS_VP(q)); FPq = sum(t.QRS_FP(q)); FNq = sum(t.QRS_FN(q));
    [r.SeQ, r.SeQl, r.SeQh] = wilson(VPq, VPq + FNq, z);
    [r.PrQ, r.PrQl, r.PrQh] = wilson(VPq, VPq + FPq, z);
    r.latQ = VPq + FNq; r.FNq = FNq; r.FPq = FPq;

    % Presencia
    c1 = string(t.Clase_presencia);
    VP = nnz(c1 == "VP"); FN = nnz(c1 == "FN"); FP = nnz(c1 == "FP"); VN = nnz(c1 == "VN");
    [r.SeP, r.SePl, r.SePh] = wilson(VP, VP + FN, z);
    if r.nSinP > 0
        [r.PrP, r.PrPl, r.PrPh] = wilson(VP, VP + FP, z);
        [r.EsP, r.EsPl, r.EsPh] = wilson(VN, VN + FP, z);
    else
        r.PrP = NaN; r.PrPl = NaN; r.PrPh = NaN;
        r.EsP = NaN; r.EsPl = NaN; r.EsPh = NaN;
    end
    r.VP = VP; r.FN = FN; r.FP = FP; r.VN = VN;
end


function [pct, iqr_rp] = presencia_P(X, fs, p, r1)
% % de latidos con P (II, o II + otras derivaciones si p.presencia_multi) y
% estabilidad del intervalo R - inicio de P (IQR, ms). Misma regla que
% barrido_presencia de la evaluacion original, reutilizando la deteccion en II.
    pct = NaN; iqr_rp = NaN;
    n = numel(r1.Q);
    if n == 0, return, end
    tieneP = ~isnan(r1.inicio_P(:));
    rp = (r1.R(:) - r1.inicio_P(:)) / fs * 1000;
    if p.presencia_multi
        tol = round(0.100*fs);
        for L = 2:size(X,2)
            rL = detectar_onda_P(X(:,L), fs, p);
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


function [s, lo, hi] = wilson(x, n, z)
    if n == 0, s = NaN; lo = NaN; hi = NaN; return, end
    ph = x/n;
    c  = (ph + z^2/(2*n)) / (1 + z^2/n);
    h  = z*sqrt(ph*(1-ph)/n + z^2/(4*n^2)) / (1 + z^2/n);
    s = 100*ph; lo = 100*(c-h); hi = 100*(c+h);
end


function [DurP, PR, iqr_PR, n] = medir_P_mediana(rk, fs)
    ok = ~isnan(rk.inicio_P) & ~isnan(rk.fin_P) & ~isnan(rk.qrs_on);
    n  = nnz(ok);
    if n == 0
        DurP = NaN; PR = NaN; iqr_PR = NaN; return
    end
    pr_lat = (rk.qrs_on(ok) - rk.inicio_P(ok)) / fs * 1000;
    DurP   = median(rk.fin_P(ok) - rk.inicio_P(ok)) / fs * 1000;
    PR     = median(pr_lat);
    iqr_PR = cuantil_simple(pr_lat, 0.75) - cuantil_simple(pr_lat, 0.25);
end


function ok = ubicacion_confiable(PR, Dur, iqr_PR, n, p)
    ok = ~isnan(PR) && ~isnan(Dur) && n >= p.ubic_min_lat && ...
         (isinf(p.ubic_max_iqr_PR_ms) || (~isnan(iqr_PR) && iqr_PR <= p.ubic_max_iqr_PR_ms));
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


function canales = canales_lista(nombres, canal_principal, lista)
    canales = canal_principal;
    nom = strtrim(string(nombres));
    for k = 1:numel(lista)
        c = find(strcmpi(nom, lista{k}), 1);
        if ~isempty(c) && ~ismember(c, canales)
            canales(end+1) = c; %#ok<AGROW>
        end
    end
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