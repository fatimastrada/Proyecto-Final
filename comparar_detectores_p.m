%% COMPARACION DE TRES DETECTORES DE ONDA P (VERSION FINAL)
% ==========================================================
% Compara tres metodos para encontrar la onda P con la delineacion final:
%
%   1) Wavelet (detector de la tesis): delineacion final de delinear_P.m,
%      exactamente la misma que usan evaluar_ubicacion_P.m,
%      evaluar_detectores_FIR501.m y extraer_caracteristicas_P.m.
%   2) Plantilla y correlacion: plantilla del registro (mediana de los
%      latidos alineados en el inicio del QRS) y correlacion latido a latido
%      (correlacion >= 0.7, desplazamiento +-40 ms).
%   3) Area del trapecio (Vazquez-Seisdedos et al., 2011): pico por
%      amplitud y limites por el maximo del area del trapecio (referencia a
%      80 ms del punto de maxima pendiente).
%
% Para que la comparacion sea justa, los tres comparten:
%   - la deteccion de QRS, el inicio del QRS y la ventana de busqueda
%   - los criterios de aceptacion, la validacion entre latidos y la regla
%     de presencia por registro
%   - la combinacion de las 7 derivaciones y la regularizacion entre
%     latidos de la configuracion final (mejora_P_configuracion.mat)
%   - una correccion de sesgo PROPIA, estimada en los registros de AJUSTE
%     (la del wavelet es la de la configuracion final; la de los otros dos,
%     la mediana de su error en el ajuste), nunca en los de validacion.
%
% EXCL_QRS_MS: 0 = wavelet original; 40 = umbral de la wavelet calculado sin
% los ultimos 40 ms de la ventana (arrastre del QRS). Solo cambia el
% detector 1: los detectores 2 y 3 toman de detectar_onda_P unicamente el
% QRS, el inicio del QRS y la ventana, que no dependen de ese umbral. Cada
% valor guarda sus marcas, su barrido y sus figuras por separado (sufijo).
%
% Registros: los 600 de validacion con onda P; referencia y conteo iguales
% a evaluar_ubicacion_P.m. Los ECG posteriores al evento, que se movieron
% de carpeta al armar el conjunto final, se buscan tambien en DIR_POST.
% P verdadera: inicio y fin dentro de +-TOL_ELEGIDA % de la duracion de la
% P del equipo.
%
% Requiere delinear_P.m (con el parametro excluir_qrs_umbral_ms) en el path
% y mejora_P_configuracion.mat.
% ==========================================================

clear; clc; close all;

%% ================= CONFIGURACION =================
EXCL_QRS_MS  = 40;           % 0 = wavelet original | 40 = con la correccion del umbral

DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_POST     = fullfile(DIR_TESIS, ['Se' char(241) 'ales_Posteriores_Alevento(filtradas)']);
DIR_EVAL     = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas']);
ARCHIVO_EVAL = fullfile(DIR_EVAL, 'evaluacion_FIR501_registros.csv');
MACHINE_FILE = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
ARCH_CONFIG  = fullfile(DIR_EVAL, 'mejora_P_configuracion.mat');
AJUSTE_CSV   = {fullfile(DIR_EVAL, 'registros_ajuste.csv'), ...
                fullfile(DIR_EVAL, 'evaluacion_detectores_filtros.csv')};

if EXCL_QRS_MS > 0, SUFIJO = sprintf('_excl%d', EXCL_QRS_MS); else, SUFIJO = ''; end
ARCH_MARCAS  = fullfile(DIR_EVAL, ['comparacion_detectores_P_final' SUFIJO '.mat']);
ARCH_BARRIDO = fullfile(DIR_EVAL, ['comparacion_detectores_P_final_barrido' SUFIJO '.csv']);
ARCH_ORIG    = fullfile(DIR_EVAL, 'comparacion_detectores_P_final_barrido.csv');   % para comparar

TOLERANCIAS   = [5 10 15 20 25 30 40 50];     % % de la duracion de la P del equipo
TOL_ELEGIDA   = 25;                           % P verdadera: inicio y fin dentro de +-25 %
RECALCULAR    = false;                        % true = vuelve a correr los detectores
GRUPOS        = {'FA', 'ACV'};
MIN_PCT_LATIDOS = 30;
if EXCL_QRS_MS > 0
    NOMBRES_DET = {sprintf('Wavelet (excl %d ms)', EXCL_QRS_MS), 'Plantilla y correlacion', 'Area del trapecio'};
else
    NOMBRES_DET = {'Wavelet (actual)', 'Plantilla y correlacion', 'Area del trapecio'};
end

%% ================= PARAMETROS DEL DETECTOR WAVELET (los validados) =================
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
p.excluir_qrs_umbral_ms = EXCL_QRS_MS;

%% ================= PARAMETROS DE LOS DETECTORES 2 Y 3 =================
q.dur_min        = p.dur_min;
q.dur_max        = p.dur_max;
q.amp_min_rel    = p.amp_min_rel;
q.frac_amp_borde = p.frac_amp_borde;
q.corr_min       = 0.70;
q.lag_ms         = 40;
q.min_latidos    = 3;
q.ref_trap_ms    = 80;
q.flanco_ms      = 120;

%% ================= CONFIGURACION DE LA DELINEACION =================
if ~isfile(ARCH_CONFIG)
    error('No se encontro %s. Correr antes mejorar_ubicacion_P.m.', ARCH_CONFIG);
end
if exist('delinear_P', 'file') ~= 2, error('No se encontro delinear_P.m (debe estar en el path).'); end
if EXCL_QRS_MS > 0 && ~contains(fileread(which('delinear_P')), 'excluir_qrs_umbral_ms')
    error('El delinear_P.m del path no tiene el parametro excluir_qrs_umbral_ms (version vieja).');
end
load(ARCH_CONFIG, 'CFG');
pC = p; pC.frac_amp_borde_ini = CFG.fr_ini; pC.frac_amp_borde_fin = CFG.fr_fin;
fprintf('Detector wavelet: excluir_qrs_umbral_ms = %d\n', EXCL_QRS_MS);
fprintf('Delineacion ajustada: combinacion %s, regularizacion %s, umbral %g %% / %g %%\n', ...
    CFG.comb, CFG.reg, 100*CFG.fr_ini, 100*CFG.fr_fin);
TOLERANCIAS = unique([TOLERANCIAS, TOL_ELEGIDA]);
nD = numel(NOMBRES_DET);

%% ================= DETECCION (una sola vez) =================
recalc = RECALCULAR || ~isfile(ARCH_MARCAS);
if ~recalc
    S_ = load(ARCH_MARCAS);
    recalc = ~isequal(S_.CFG_marcas, CFG);
    if isfield(S_, 'excl_marcas'), recalc = recalc || S_.excl_marcas ~= EXCL_QRS_MS; end
    if recalc, fprintf('La configuracion cambio: se vuelve a detectar.\n'); end
end
if ~recalc
    MV = S_.MV; MA = S_.MA;
    fprintf('Se usan las marcas guardadas (validacion %d, ajuste %d registros): %s\n', ...
        numel(MV), numel(MA), ARCH_MARCAS);
else
    fprintf('Leyendo machine_measurements...\n');
    vars = {'study_id','p_onset','p_end','qrs_onset'};
    o_ = detectImportOptions(MACHINE_FILE);
    o_.SelectedVariableNames = vars;
    o_ = setvartype(o_, vars(2:end), 'double');
    mm = readtable(MACHINE_FILE, o_);
    for v = vars(2:end)
        c = mm.(v{1}); c(c >= 29999 | c < 0) = NaN; mm.(v{1}) = c;
    end
    mm.id = erase(strtrim(string(mm.study_id)), "s");

    % Indice de los ECG movidos a la carpeta de posteriores al evento
    mapa = containers.Map('KeyType', 'char', 'ValueType', 'char');
    if isfolder(DIR_POST)
        ex = dir(fullfile(DIR_POST, '**', '*.mat'));
        [nomU, iu] = unique({ex.name});
        for j = 1:numel(nomU), mapa(nomU{j}) = fullfile(ex(iu(j)).folder, nomU{j}); end
        fprintf('ECG en la carpeta de posteriores al evento: %d\n', numel(nomU));
    else
        fprintf('ATENCION: no se encontro %s\n', DIR_POST);
    end

    % Validacion: registros con onda P
    opts = detectImportOptions(ARCHIVO_EVAL, 'VariableNamingRule', 'preserve');
    opts = setvartype(opts, {'Study_ID', 'Grupo'}, 'string');
    Tv = readtable(ARCHIVO_EVAL, opts);
    Tv = Tv(a_logico(Tv.P_equipo) & ismember(strtrim(Tv.Grupo), string(GRUPOS)), :);
    ids_v = strtrim(Tv.Study_ID); gr_v = strtrim(Tv.Grupo);
    rut_v = strings(numel(ids_v), 1); n_post_v = 0;
    for k = 1:numel(ids_v)
        f_ = fullfile(DIR_SENALES, char(gr_v(k)), [char(ids_v(k)) '.mat']);
        if ~isfile(f_) && isKey(mapa, [char(ids_v(k)) '.mat'])
            f_ = mapa([char(ids_v(k)) '.mat']); n_post_v = n_post_v + 1;
        end
        rut_v(k) = string(f_);
    end
    fprintf('Validacion: %d registros (%d en la carpeta de posteriores al evento)\n', numel(ids_v), n_post_v);

    % Ajuste: los mismos registros que usa mejorar_ubicacion_P.m
    ids_aj = strings(0,1);
    for a = 1:numel(AJUSTE_CSV)
        if isfile(AJUSTE_CSV{a})
            t_ = readtable(AJUSTE_CSV{a}, 'VariableNamingRule', 'preserve');
            ids_aj = [ids_aj; erase(strtrim(string(t_.Study_ID)), "s")]; %#ok<AGROW>
        else
            fprintf('ATENCION: no se encontro %s.\n', AJUSTE_CSV{a});
        end
    end
    % Si no estan los CSV, se toman los registros de ajuste de la corrida
    % original (MA guardado en comparacion_detectores_P_final.mat).
    ARCH_MARCAS_ORIG = fullfile(DIR_EVAL, 'comparacion_detectores_P_final.mat');
    if isempty(ids_aj) && isfile(ARCH_MARCAS_ORIG)
        S0 = load(ARCH_MARCAS_ORIG, 'MA');
        if isfield(S0, 'MA') && ~isempty(S0.MA)
            ids_aj = erase(strtrim(string({S0.MA.Study_ID})'), "s");
            fprintf('Registros de ajuste tomados de la corrida original: %d (%s)\n', ...
                numel(ids_aj), ARCH_MARCAS_ORIG);
        end
    end
    ids_aj = setdiff(unique(ids_aj), ids_v);
    ids_a = strings(0,1); gr_a = strings(0,1); rut_a = strings(0,1); n_post_a = 0;
    for k = 1:numel(ids_aj)
        encontrado = false;
        for g = 1:numel(GRUPOS)
            f_ = fullfile(DIR_SENALES, GRUPOS{g}, [char(ids_aj(k)) '.mat']);
            if isfile(f_)
                ids_a(end+1,1) = ids_aj(k); gr_a(end+1,1) = string(GRUPOS{g}); %#ok<SAGROW>
                rut_a(end+1,1) = string(f_); %#ok<SAGROW>
                encontrado = true;
                break
            end
        end
        if ~encontrado && isKey(mapa, [char(ids_aj(k)) '.mat'])
            f_ = mapa([char(ids_aj(k)) '.mat']);
            if contains(lower(f_), 'acv'), g_ = "ACV"; else, g_ = "FA"; end
            ids_a(end+1,1) = ids_aj(k); gr_a(end+1,1) = g_; %#ok<SAGROW>
            rut_a(end+1,1) = string(f_); %#ok<SAGROW>
            n_post_a = n_post_a + 1;
        end
    end
    if isempty(ids_a), error('No hay registros de ajuste disponibles.'); end

    fprintf('\nAjuste: %d registros (%d en la carpeta de posteriores al evento)\n', numel(ids_a), n_post_a);
    MA = procesar_registros(ids_a, gr_a, rut_a, mm, p, pC, q, CFG, MIN_PCT_LATIDOS);
    fprintf('\nValidacion: %d registros\n', numel(ids_v));
    MV = procesar_registros(ids_v, gr_v, rut_v, mm, p, pC, q, CFG, MIN_PCT_LATIDOS);
    CFG_marcas = CFG; %#ok<NASGU>
    excl_marcas = EXCL_QRS_MS; %#ok<NASGU>
    save(ARCH_MARCAS, 'MV', 'MA', 'CFG_marcas', 'excl_marcas');
end

%% ================= CORRECCION DE SESGO (estimada en el AJUSTE) =================
% El wavelet ya trae la correccion de la configuracion final (delinear_P.m).
% A los otros dos se les resta la mediana de su error en el ajuste.
C = zeros(nD, 2);
for d_ = 2:nD, C(d_, :) = sesgo_mediano(MA, d_); end
c_ctrl = sesgo_mediano(MA, 1);
fprintf('\nCorreccion de sesgo (inicio / fin), estimada en el ajuste (%d registros):\n', numel(MA));
fprintf('  %-25s %+6.1f / %+6.1f ms  (configuracion final; error residual en el ajuste: %+.1f / %+.1f ms)\n', ...
    NOMBRES_DET{1}, CFG.c_on*CFG.sesgo, CFG.c_off*CFG.sesgo, c_ctrl(1), c_ctrl(2));
for d_ = 2:nD
    fprintf('  %-25s %+6.1f / %+6.1f ms\n', NOMBRES_DET{d_}, C(d_,1), C(d_,2));
end

%% ================= METRICAS (validacion) =================
niveles    = {'Latido', 'Registro'};
crit       = {'Inicio', 'Fin', 'Inicio y fin'};
grupos_inf = [GRUPOS, {'Total'}];
gv = string({MV.Grupo})';
z = 1.96;
filas = {};
for d_ = 1:nD
    for n_ = 1:2
        for g_ = 1:numel(grupos_inf)
            if strcmp(grupos_inf{g_}, 'Total'), Ms = MV; else, Ms = MV(gv == string(grupos_inf{g_})); end
            for t_ = 1:numel(TOLERANCIAS)
                [VP, FP, FN, tolmed, nRef, nDet] = contar(Ms, d_, C(d_,:), TOLERANCIAS(t_), niveles{n_});
                for k = 1:3
                    [se, sl, sh] = wilson(VP(k), VP(k) + FN(k), z);
                    [pr, pl, ph] = wilson(VP(k), VP(k) + FP(k), z);
                    filas(end+1, :) = {string(NOMBRES_DET{d_}), string(niveles{n_}), ...
                        string(grupos_inf{g_}), string(crit{k}), TOLERANCIAS(t_), tolmed, ...
                        VP(k), FP(k), FN(k), se, sl, sh, pr, pl, ph, nRef, 100*nDet/max(nRef,1)}; %#ok<SAGROW>
                end
            end
        end
    end
end
R = cell2table(filas, 'VariableNames', {'Detector','Nivel','Grupo','Criterio','Tolerancia', ...
    'Tol_mediana_ms','VP','FP','FN','Sensibilidad','Se_IC_inf','Se_IC_sup','Precision', ...
    'Pr_IC_inf','Pr_IC_sup','N_con_P','Pct_con_P_detectada'});
writetable(R, ARCH_BARRIDO);

%% ================= INFORME =================
lin = repmat('=', 1, 110); sep = repmat('-', 1, 110);
sel = @(det, niv, gr, cri, tol) R(R.Detector == string(det) & R.Nivel == string(niv) & ...
    R.Grupo == string(gr) & R.Criterio == string(cri) & R.Tolerancia == tol, :);

q0 = sel(NOMBRES_DET{1}, 'Latido', 'Total', 'Inicio y fin', TOL_ELEGIDA);
fprintf('\n%s\n COMPARACION DE DETECTORES DE ONDA P (version final) - %d latidos con P (%d registros)\n', ...
    lin, q0.N_con_P, numel(MV));
fprintf(' Detector wavelet: excluir_qrs_umbral_ms = %d\n', EXCL_QRS_MS);
fprintf(' Combinacion %s, regularizacion %s; correccion de sesgo propia de cada detector (ajuste)\n', ...
    CFG.comb, CFG.reg);
fprintf(' P verdadera: inicio y fin dentro de +-%g %% de la duracion de la P del equipo\n%s\n', TOL_ELEGIDA, lin);

fprintf('\nRESULTADO CON LA TOLERANCIA ELEGIDA (+-%g %%) - Total\n', TOL_ELEGIDA);
fprintf('%-25s %-9s| %-25s | %-25s | %-11s | %s\n', 'Detector', 'Nivel', ...
    'Sensibilidad (IC 95%)', 'Precision (IC 95%)', 'P detectada', 'Error inicio / fin (media +- DE, ms)');
fprintf('%s\n', sep);
for n_ = 1:2
    for d_ = 1:nD
        fk = sel(NOMBRES_DET{d_}, niveles{n_}, 'Total', 'Inicio y fin', TOL_ELEGIDA);
        [e_on, e_off] = errores(MV, d_, C(d_,:), niveles{n_});
        fprintf('%-25s %-9s| %6.1f %% (%5.1f - %5.1f)   | %6.1f %% (%5.1f - %5.1f)   | %8.1f %%  | %+5.1f +- %4.1f / %+5.1f +- %4.1f\n', ...
            NOMBRES_DET{d_}, niveles{n_}, fk.Sensibilidad, fk.Se_IC_inf, fk.Se_IC_sup, ...
            fk.Precision, fk.Pr_IC_inf, fk.Pr_IC_sup, fk.Pct_con_P_detectada, ...
            e_on(1), e_on(2), e_off(1), e_off(2));
    end
    fprintf('%s\n', sep);
end
fprintf(['P detectada = %% de latidos (o registros) con P de referencia en los que el detector\n' ...
         'marco una P, bien o mal ubicada: es el maximo que puede alcanzar la sensibilidad.\n']);

fprintf('\nPOR GRUPO (+-%g %%, inicio y fin)\n', TOL_ELEGIDA);
fprintf('%-25s %-9s', 'Detector', 'Nivel');
for g_ = 1:numel(GRUPOS), fprintf('| %-22s', sprintf('%s  Sens.    Prec.', GRUPOS{g_})); end
fprintf('\n%s\n', sep);
for n_ = 1:2
    for d_ = 1:nD
        fprintf('%-25s %-9s', NOMBRES_DET{d_}, niveles{n_});
        for g_ = 1:numel(GRUPOS)
            fk = sel(NOMBRES_DET{d_}, niveles{n_}, GRUPOS{g_}, 'Inicio y fin', TOL_ELEGIDA);
            fprintf('|      %5.1f %%  %5.1f %% ', fk.Sensibilidad, fk.Precision);
        end
        fprintf('\n');
    end
end

for n_ = 1:2
    fprintf('\nBARRIDO DE TOLERANCIAS - POR %s - inicio y fin - Total\n', upper(niveles{n_}));
    fprintf('%-20s', 'Tolerancia');
    for d_ = 1:nD, fprintf('| %-25s', NOMBRES_DET{d_}); end
    fprintf('\n%-20s', '');
    for d_ = 1:nD, fprintf('| %-25s', '  Sens.      Prec.'); end
    fprintf('\n%s\n', sep);
    for t_ = 1:numel(TOLERANCIAS)
        fk1 = sel(NOMBRES_DET{1}, niveles{n_}, 'Total', 'Inicio y fin', TOLERANCIAS(t_));
        fprintf('%4g %% (~%5.1f ms)   ', TOLERANCIAS(t_), fk1.Tol_mediana_ms);
        for d_ = 1:nD
            fk = sel(NOMBRES_DET{d_}, niveles{n_}, 'Total', 'Inicio y fin', TOLERANCIAS(t_));
            fprintf('| %6.1f %%   %6.1f %%     ', fk.Sensibilidad, fk.Precision);
        end
        fprintf('\n');
    end
end
fprintf(['\nControl: el detector wavelet debe dar lo mismo que evaluar_ubicacion_P.m con el mismo\n' ...
         'EXCL_QRS_MS. Resultados completos (inicio, fin, grupos e IC): %s\n'], ARCH_BARRIDO);

%% ================= COMPARACION CON LA CORRIDA ORIGINAL =================
% Wavelet: original vs corregido. Plantilla y trapecio no deberian cambiar
% (sirven de control: si cambian, algo distinto al umbral se modifico).
if EXCL_QRS_MS > 0 && isfile(ARCH_ORIG)
    R0 = readtable(ARCH_ORIG, 'TextType', 'string');
    nom0 = {'Wavelet (actual)', 'Plantilla y correlacion', 'Area del trapecio'};
    fprintf('\n%s\n COMPARACION CON LA CORRIDA ORIGINAL (inicio y fin, +-%g %%, Total)\n%s\n', ...
        lin, TOL_ELEGIDA, lin);
    fprintf('%-25s %-9s| %-28s | %-28s\n', 'Detector', 'Nivel', ...
        'Sensibilidad orig -> nuevo', 'Precision orig -> nuevo');
    fprintf('%s\n', sep);
    for n_ = 1:2
        for d_ = 1:nD
            f1 = sel(NOMBRES_DET{d_}, niveles{n_}, 'Total', 'Inicio y fin', TOL_ELEGIDA);
            f0 = R0(R0.Detector == string(nom0{d_}) & R0.Nivel == string(niveles{n_}) & ...
                    R0.Grupo == "Total" & R0.Criterio == "Inicio y fin" & R0.Tolerancia == TOL_ELEGIDA, :);
            if isempty(f0) || isempty(f1), continue, end
            fprintf('%-25s %-9s| %5.1f %% -> %5.1f %% (%+5.1f)    | %5.1f %% -> %5.1f %% (%+5.1f)\n', ...
                NOMBRES_DET{d_}, niveles{n_}, f0.Sensibilidad, f1.Sensibilidad, ...
                f1.Sensibilidad - f0.Sensibilidad, f0.Precision, f1.Precision, f1.Precision - f0.Precision);
        end
        fprintf('%s\n', sep);
    end
elseif EXCL_QRS_MS > 0
    fprintf('\n(No se encontro %s para comparar con la corrida original.)\n', ARCH_ORIG);
end

%% ================= FIGURAS: BARRIDO DE TOLERANCIA =================
% Una figura por nivel (registro y latido): sensibilidad y precision de los
% tres detectores segun la tolerancia (inicio y fin, total). La banda es el
% IC 95 % y la linea punteada marca la tolerancia elegida, con los valores
% de cada detector escritos al lado. Se guardan en figuras_P<sufijo>
% (PNG 600 ppi y PDF).
DIR_FIG = fullfile(DIR_EVAL, ['figuras_P' SUFIJO]);
if ~isfolder(DIR_FIG), mkdir(DIR_FIG); end
colores  = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];
marcas   = {'o', 's', '^'};
metricas = {'Sensibilidad', 'Precision'};
etiq     = {'Sensibilidad', 'Precisión'};
pref_ic  = {'Se', 'Pr'};
for n_ = 1:2
    figB = figure('Name', ['Barrido de tolerancia - por ' lower(niveles{n_})], 'Color', 'w', ...
        'Units', 'centimeters', 'Position', [2 2 18 8.5]);
    for m_ = 1:2
        subplot(1, 2, m_); hold on;
        h = gobjects(nD, 1);
        for d_ = 1:nD
            qd = R(R.Detector == string(NOMBRES_DET{d_}) & R.Nivel == string(niveles{n_}) & ...
                   R.Grupo == "Total" & R.Criterio == "Inicio y fin", :);
            qd = sortrows(qd, 'Tolerancia');
            x  = qd.Tolerancia(:); y = qd.(metricas{m_})(:);
            lo = qd.([pref_ic{m_} '_IC_inf'])(:); hi = qd.([pref_ic{m_} '_IC_sup'])(:);
            fill([x; flipud(x)], [lo; flipud(hi)], colores(d_,:), 'FaceAlpha', 0.15, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
            h(d_) = plot(x, y, ['-' marcas{d_}], 'Color', colores(d_,:), ...
                'MarkerFaceColor', colores(d_,:), 'LineWidth', 1.5, 'MarkerSize', 5);
            y_el = y(x == TOL_ELEGIDA);
            if ~isempty(y_el)
                text(TOL_ELEGIDA + 1, y_el(1), sprintf('%.1f', y_el(1)), 'Color', colores(d_,:), ...
                    'FontSize', 8, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
            end
        end
        xline(TOL_ELEGIDA, 'k--', sprintf('%g %%', TOL_ELEGIDA), 'HandleVisibility', 'off', ...
            'LabelVerticalAlignment', 'bottom');
        hold off; grid on; box on;
        ylim([0 100]); xlim([min(TOLERANCIAS) max(TOLERANCIAS)]); xticks(TOLERANCIAS);
        xlabel('Tolerancia (% de la duración de la P del equipo)');
        ylabel([etiq{m_} ' (%)']); title(etiq{m_});
        set(gca, 'FontSize', 10);
        if m_ == 1, legend(h, NOMBRES_DET, 'Location', 'southeast'); end
    end
    sgtitle(sprintf('Detectores de onda P: barrido de tolerancia por %s (inicio y fin; banda: IC 95 %%)', ...
        lower(niveles{n_})));
    drawnow;
    guardar_figura(figB, fullfile(DIR_FIG, ['barrido_tolerancia_por_' lower(niveles{n_})]));
end
fprintf('Figuras del barrido guardadas en: %s\n', DIR_FIG);


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function guardar_figura(fig, base)
% Guarda la figura en PNG (600 ppi) y PDF. Si el PDF vectorial falla (suele
% pasar con las bandas semitransparentes), lo guarda como imagen de alta resolucion.
    drawnow;
    try
        exportgraphics(fig, [base '.png'], 'Resolution', 600);
    catch ME
        warning('No se pudo guardar el PNG (%s): %s', base, ME.message);
    end
    if ~isvalid(fig)
        warning('La figura se cerro durante la exportacion: %s', base);
        return
    end
    try
        exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    catch
        if isvalid(fig)
            try
                exportgraphics(fig, [base '.pdf'], 'ContentType', 'image', 'Resolution', 600);
            catch ME
                warning('No se pudo guardar el PDF (%s): %s', base, ME.message);
            end
        end
    end
end


function M = procesar_registros(ids, grs, rutas, mm, p, pC, q, CFG, min_pct) %#ok<INUSL>
% Detector 1: delineacion final (delinear_P.m, con la correccion de sesgo
% de la configuracion). Detectores 2 y 3: mismos QRS, inicio del QRS y
% ventana del detector validado, misma combinacion y regularizacion (sin
% correccion: se resta despues la estimada en el ajuste). Se omiten las
% derivaciones con datos faltantes, igual que delinear_P.m.
    [~, loc] = ismember(ids, mm.id);
    Mc = {}; n = numel(ids); t0 = tic;
    for i = 1:n
        try
            if loc(i) == 0, error('sin dato en machine_measurements'); end
            pon = mm.p_onset(loc(i)); pof = mm.p_end(loc(i)); qon = mm.qrs_onset(loc(i));
            if any(isnan([pon pof qon])), error('sin onda P de referencia'); end
            S = load(rutas(i), 'ecg_fir501', 'fs', 'sig_name');
            X = double(S.ecg_fir501); fs = double(S.fs);
            nombres = strtrim(string(S.sig_name));
            D = struct('P_det', {}, 'm', {});

            % 1) Wavelet: delineacion final
            dl = delinear_P(X, nombres, fs, p, CFG, min_pct);
            D(1).P_det = dl.P_det;
            D(1).m = comparar_latidos(dl.inicio_P, dl.fin_P, dl.qrs_on, dl.R, fs, qon - pon, qon - pof);

            % 2) y 3) Plantilla y trapecio, con los mismos QRS y ventanas
            [chs, noms] = canales_nombres(nombres, p.deriv_medicion);
            if isempty(noms) || ~strcmp(noms{1}, 'II'), error('sin derivacion II'); end
            okD = ~any(isnan(X(:, chs)), 1); okD(1) = true;
            chs = chs(okD); noms = noms(okD);
            Xu = X(:, chs); Xu(isnan(Xu)) = 0;
            m2 = containers.Map(); m3 = containers.Map();
            for L = 1:numel(chs)
                rL = detectar_onda_P(Xu(:, L), fs, p);              % QRS y ventanas validados
                m2(noms{L}) = detectar_P_plantilla(Xu(:, L), fs, rL, q);
                m3(noms{L}) = detectar_P_trapecio(Xu(:, L), fs, rL, q);
            end
            alt = {m2, m3};
            for a_ = 1:2
                mp = alt{a_}; d_ = a_ + 1;
                r1 = mp('II');
                [pct, iqr_] = presencia_desde_det(r1, lista_det(mp, p.deriv_presencia(2:end)), fs, p);
                D(d_).P_det = regla_presencia(pct, iqr_, p, min_pct);
                [ON, OFF, QON] = matriz_marcas(r1, lista_det(mp, noms(2:end)), fs);
                [Pon, Poff, Qon] = combinar(ON, OFF, QON, CFG.comb, fs, p);
                [Pon, Poff] = regularizar(Pon, Poff, Qon, CFG.reg, fs, 20);
                D(d_).m = comparar_latidos(Pon, Poff, Qon, r1.R, fs, qon - pon, qon - pof);
            end
            Mc{end+1, 1} = struct('Study_ID', char(ids(i)), 'Grupo', char(grs(i)), ...
                'Dur_ref_ms', pof - pon, 'D', D); %#ok<AGROW>
        catch ME
            fprintf('  %s omitido: %s\n', ids(i), ME.message);
        end
        if mod(i, 50) == 0 || i == n
            t = toc(t0); fprintf('  %d/%d | faltan ~%.0f min\n', i, n, t/i*(n - i)/60);
        end
    end
    M = [Mc{:}];
end


function [ON, OFF, QON] = matriz_marcas(r1, rlist, fs)
% Inicios y fines de P e inicios del QRS de cada derivacion, alineados a
% los latidos de II (latido x derivacion; II en la primera columna).
    nb = numel(r1.R); nL = 1 + numel(rlist);
    ON = nan(nb, nL); OFF = nan(nb, nL); QON = nan(nb, nL);
    ON(:,1) = r1.inicio_P(:); OFF(:,1) = r1.fin_P(:); QON(:,1) = r1.qrs_on(:);
    tolR = round(0.100*fs);
    for L = 2:nL
        rL = rlist{L-1};
        if isempty(rL.R), continue, end
        for k = 1:nb
            [dd, j] = min(abs(rL.R - r1.R(k)));
            if dd <= tolR
                ON(k,L) = rL.inicio_P(j); OFF(k,L) = rL.fin_P(j); QON(k,L) = rL.qrs_on(j);
            end
        end
    end
end


function c = sesgo_mediano(M, d_)
% Error mediano de inicio y de fin (ms) del detector d_ en los latidos con P.
    a = []; b = [];
    for r = 1:numel(M)
        m = M(r).D(d_).m; d = m.det(:) & m.evaluable(:);
        a = [a; m.err_on(d)]; b = [b; m.err_off(d)]; %#ok<AGROW>
    end
    c = [median(a), median(b)];
    c(isnan(c)) = 0;
end


function [VP, FP, FN, tolmed, nRef, nDet] = contar(Ms, d_, c, tol_pct, nivel)
% VP, FP y FN [inicio, fin, inicio y fin] del detector d_, con correccion c.
    VP = zeros(1,3); FP = zeros(1,3); FN = zeros(1,3);
    tols = []; nRef = 0; nDet = 0;
    porLatido = strcmp(nivel, 'Latido');
    for r = 1:numel(Ms)
        Dd = Ms(r).D(d_); m = Dd.m;
        tol = tol_pct/100 * Ms(r).Dur_ref_ms; tols(end+1) = tol; %#ok<AGROW>
        d = m.det(:) & m.evaluable(:);
        eon = m.err_on(:) - c(1); eoff = m.err_off(:) - c(2);
        if porLatido
            okOn = d & abs(eon) <= tol; okOff = d & abs(eoff) <= tol;
            oks = [nnz(okOn), nnz(okOff), nnz(okOn & okOff)];
            VP = VP + oks; FP = FP + nnz(d) - oks; FN = FN + nnz(m.evaluable) - oks;
            nRef = nRef + nnz(m.evaluable); nDet = nDet + nnz(d);
        else
            nRef = nRef + 1;
            if Dd.P_det && any(d)
                nDet = nDet + 1;
                ok = [abs(median(eon(d))) <= tol, abs(median(eoff(d))) <= tol];
                ok(3) = ok(1) && ok(2);
                VP = VP + ok; FP = FP + ~ok; FN = FN + ~ok;
            else
                FN = FN + 1;
            end
        end
    end
    tolmed = median(tols);
end


function [e_on, e_off] = errores(M, d_, c, nivel)
% [media, DE] del error de inicio y de fin (ms), con la correccion c.
    a = []; b = [];
    for r = 1:numel(M)
        Dd = M(r).D(d_); m = Dd.m; d = m.det(:) & m.evaluable(:);
        if ~any(d), continue, end
        if strcmp(nivel, 'Latido')
            a = [a; m.err_on(d) - c(1)]; b = [b; m.err_off(d) - c(2)]; %#ok<AGROW>
        elseif Dd.P_det
            a(end+1,1) = median(m.err_on(d)) - c(1); b(end+1,1) = median(m.err_off(d)) - c(2); %#ok<AGROW>
        end
    end
    e_on = [mean(a), std(a)]; e_off = [mean(b), std(b)];
end


function [Pon, Poff, Qon] = combinar(ON, OFF, QON, modo, fs, p)
% Combina las marcas de las derivaciones de cada latido.
    nb = size(ON, 1);
    Pon = nan(nb,1); Poff = nan(nb,1); Qon = nan(nb,1);
    tolP = round(p.multi_tol_ms/1000*fs); tolQ = round(0.020*fs);
    dmin = p.dur_min*fs; dmax = p.dur_max*fs;
    for k = 1:nb
        if strcmp(modo, 'II')
            Qon(k) = QON(k, 1);
            a = ON(k, 1); b = OFF(k, 1);
            if ~isnan(a) && ~isnan(b) && ~isnan(Qon(k)) && b - a >= dmin && b - a <= dmax && Qon(k) > a
                Pon(k) = a; Poff(k) = b;
            end
            continue
        end
        q = QON(k, ~isnan(QON(k,:)));
        if isempty(q), continue, end
        if numel(q) >= 3
            q_f = q(abs(q - median(q)) <= tolQ);
            if ~isempty(q_f), q = q_f; end
        end
        Qon(k) = min(q);
        on = ON(k,:); off = OFF(k,:);
        ok = ~isnan(on) & ~isnan(off) & (off - on) >= dmin & (off - on) <= dmax;
        if ~any(ok), continue, end
        if nnz(ok) >= 3
            ok = ok & abs(on - median(on(ok))) <= tolP & abs(off - median(off(ok))) <= tolP;
            if ~any(ok), continue, end
        end
        o = sort(on(ok), 'ascend'); f = sort(off(ok), 'descend');
        switch modo
            case 'extremo'
                a = o(1); b = f(1);
            case 'segundo'
                if numel(o) >= 3, a = o(2); b = f(2); else, a = o(1); b = f(1); end
            case 'mediana'
                a = median(on(ok)); b = median(off(ok));
        end
        if Qon(k) <= a || b <= a, continue, end
        Pon(k) = a; Poff(k) = b;
    end
end


function [Pon, Poff] = regularizar(Pon, Poff, Qon, modo, fs, recorte_ms)
% Lleva la ubicacion de la P de los latidos hacia la mediana del registro
% (distancias al inicio del QRS). No agrega P en latidos sin deteccion.
    d = ~isnan(Pon) & ~isnan(Poff) & ~isnan(Qon);
    if strcmp(modo, 'ninguna') || nnz(d) < 3, return, end
    don = Qon - Pon; doff = Qon - Poff;
    mon = median(don(d)); moff = median(doff(d));
    switch modo
        case 'mediana'
            s_on = d; s_off = d;
        case 'recorte'
            lim = recorte_ms/1000*fs;
            s_on = d & abs(don - mon) > lim;
            s_off = d & abs(doff - moff) > lim;
    end
    Pon(s_on)   = Qon(s_on)  - mon;
    Poff(s_off) = Qon(s_off) - moff;
end


function P_si = regla_presencia(pct_P, iqr_rp, p, min_pct)
% Misma regla de presencia de la evaluacion.
    P_si = (pct_P >= min_pct && (isinf(p.presencia_max_iqr_RP_ms) || ...
            (~isnan(iqr_rp) && iqr_rp <= p.presencia_max_iqr_RP_ms))) || ...
           (pct_P >= p.presencia_pct_alto && ~isnan(iqr_rp) && ...
            iqr_rp <= p.presencia_max_iqr_alto_ms);
    P_si = logical(P_si);
end


function out = salida_vacia(r)
% Estructura de salida comun: QRS e inicio del QRS del detector validado.
    n = numel(r.R);
    out.R = r.R(:); out.Q = r.Q(:); out.qrs_on = r.qrs_on(:);
    out.inicio_P = nan(n,1); out.pico_P = nan(n,1); out.fin_P = nan(n,1);
    out.iso = nan(n,1); out.polaridad = nan(n,1);
end


function [ini, fin] = ventanas_busqueda(r, fs)
% Misma ventana de busqueda del detector wavelet: desde 350 ms antes de la Q
% (sin empezar antes del 55 % del intervalo R previo - Q) hasta 5 ms antes
% del inicio del QRS; se descartan ventanas de menos de 120 ms.
    R = r.R(:); Q = r.Q(:); qon = r.qrs_on(:); n = numel(R);
    ini = nan(n,1); fin = nan(n,1);
    for k = 1:n
        if isnan(Q(k)) || isnan(qon(k)), continue, end
        a = max(1, Q(k) - round(0.350*fs));
        if k > 1 && ~isnan(R(k-1))
            a = max(a, R(k-1) + round(0.55*(Q(k) - R(k-1))));
        end
        b = qon(k) - round(0.005*fs);
        if b - a >= round(0.12*fs), ini(k) = a; fin(k) = b; end
    end
end


function out = validar_entre_latidos(out, fs)
% Misma validacion entre latidos del detector wavelet.
    PR = (out.Q - out.pico_P)/fs;
    valido = ~isnan(PR);
    if nnz(valido) >= 4
        m   = median(PR(valido));
        d   = 1.4826*median(abs(PR(valido) - m));
        tol = max(0.040, 3*d);
        pol = sign(median(out.polaridad(valido)));
        malos = valido & (abs(PR - m) > tol | out.polaridad ~= pol);
        out.inicio_P(malos) = NaN; out.pico_P(malos) = NaN; out.fin_P(malos) = NaN;
    end
end


function out = detectar_P_plantilla(senal, fs, r, q)
% Detector 2: plantilla del registro (mediana de los latidos alineados en el
% inicio del QRS) y correlacion latido a latido.
    out = salida_vacia(r);
    x   = quitar_linea_base(double(senal(:)), fs);
    xsm = movmean(x, max(1, round(0.010*fs)));
    N   = numel(xsm);
    Rv  = r.R(~isnan(r.R));
    if isempty(Rv), return, end
    amp_min = q.amp_min_rel * median(abs(x(Rv)));
    [ini, fin] = ventanas_busqueda(r, fs);
    ok = find(~isnan(ini));
    if numel(ok) < q.min_latidos, return, end

    % Plantilla: tramos de igual longitud que terminan 5 ms antes del QRS
    lens = fin(ok) - ini(ok) + 1;
    L    = round(median(lens));
    usa  = ok(lens >= L);
    if numel(usa) < q.min_latidos, return, end
    S = zeros(L, numel(usa));
    for j = 1:numel(usa)
        S(:, j) = xsm(fin(usa(j)) - L + 1 : fin(usa(j)));
    end
    tpl = median(S, 2);

    % Delineacion sobre la plantilla
    g    = max(2, round(0.015*fs));
    off5 = round(0.005*fs);
    iso  = median(tpl(end - g + 1:end));        % segmento PQ (ultimos 15 ms)
    dev  = tpl - iso;
    i1 = max(1, L - round(0.250*fs) + off5);    % entre 250 y 60 ms antes del QRS
    i2 = min(L, L - round(0.060*fs) + off5);
    if i2 <= i1, return, end
    [~, im] = max(abs(dev(i1:i2))); ip = i1 + im - 1;
    s = sign(dev(ip)); A = abs(dev(ip));
    if s == 0 || A < amp_min, return, end
    j = ip; while j > 1 && s*dev(j) > q.frac_amp_borde*A, j = j - 1; end; ion = j;
    j = ip; while j < L && s*dev(j) > q.frac_amp_borde*A, j = j + 1; end; ioff = j;
    dur = (ioff - ion)/fs;
    if dur < q.dur_min || dur > q.dur_max, return, end

    % Correlacion latido a latido
    mg  = round(0.020*fs);
    t0  = max(1, ion - mg); t1 = min(L, ioff + mg);
    P_t = tpl(t0:t1) - mean(tpl(t0:t1));
    nP  = norm(P_t);
    if nP == 0, return, end
    lag = round(q.lag_ms/1000*fs);
    qon = r.qrs_on(:);
    for k = ok(:)'
        base = fin(k) - L;                       % muestra i de la plantilla <-> base + i
        best = -Inf; bl = 0;
        for d = -lag:lag
            a = base + t0 + d; b = base + t1 + d;
            if a < 1 || b > N || b > qon(k) - 1, continue, end
            seg = xsm(a:b); seg = seg - mean(seg);
            cc  = (seg' * P_t) / (norm(seg)*nP + eps);
            if cc > best, best = cc; bl = d; end
        end
        if best < q.corr_min, continue, end
        on_k = base + ion + bl; off_k = base + ioff + bl; pk = base + ip + bl;
        if on_k < 1 || off_k >= qon(k), continue, end
        a = max(off_k + 1, qon(k) - g); b = qon(k) - 1;
        if b - a + 1 >= 3
            iso_k = median(xsm(a:b));
        else
            iso_k = median(xsm(max(1, on_k - g):on_k));
        end
        amp_k = xsm(pk) - iso_k;
        if sign(amp_k) ~= s || abs(amp_k) < amp_min, continue, end
        out.inicio_P(k) = on_k; out.pico_P(k) = pk; out.fin_P(k) = off_k;
        out.iso(k) = iso_k; out.polaridad(k) = s;
    end
    out = validar_entre_latidos(out, fs);
end


function out = detectar_P_trapecio(senal, fs, r, q)
% Detector 3: pico por amplitud y limites por el metodo del area del
% trapecio (Vazquez-Seisdedos et al., 2011), latido a latido.
    out = salida_vacia(r);
    x   = quitar_linea_base(double(senal(:)), fs);
    xsm = movmean(x, max(1, round(0.010*fs)));
    Rv  = r.R(~isnan(r.R));
    if isempty(Rv), return, end
    amp_min = q.amp_min_rel * median(abs(x(Rv)));
    der = gradient(xsm);
    [ini, fin] = ventanas_busqueda(r, fs);
    qon = r.qrs_on(:);
    g    = max(2, round(0.015*fs));
    wfl  = round(q.flanco_ms/1000*fs);
    wref = round(q.ref_trap_ms/1000*fs);
    for k = find(~isnan(ini))'
        a = ini(k); b = fin(k);
        iso = median(xsm(max(a, qon(k) - g):qon(k) - 1));      % segmento PQ
        c1 = max(a, qon(k) - round(0.250*fs)); c2 = min(b, qon(k) - round(0.060*fs));
        if c2 <= c1, continue, end
        [~, im] = max(abs(xsm(c1:c2) - iso)); pk = c1 + im - 1;
        s = sign(xsm(pk) - iso); A = abs(xsm(pk) - iso);
        if s == 0 || A < amp_min, continue, end

        % Maxima pendiente de cada flanco
        a1 = max(a, pk - wfl);
        b2 = min(b, pk + wfl);
        if pk - a1 < 2 || b2 - pk < 2, continue, end
        [~, im] = max(s*der(a1:pk)); m1 = a1 + im - 1;
        [~, im] = min(s*der(pk:b2)); m2 = pk + im - 1;

        % Inicio: maximo del area del trapecio con referencia anterior
        rr = max(a, m1 - wref);
        if m1 - rr < 2, continue, end
        ii  = (rr:m1)';
        Aon = 0.5 * s*(xsm(m1) - xsm(ii)) .* (m1 + ii - 2*rr);
        [~, im] = max(Aon); on_k = ii(im);

        % Fin: maximo del area del trapecio con referencia posterior
        re = min(qon(k) - 1, m2 + wref);
        if re - m2 < 2, continue, end
        ii   = (m2:re)';
        Aoff = 0.5 * s*(xsm(m2) - xsm(ii)) .* (2*re - ii - m2);
        [~, im] = max(Aoff); off_k = ii(im);

        dur = (off_k - on_k)/fs;
        if dur < q.dur_min || dur > q.dur_max, continue, end
        if ~(on_k < pk && pk < off_k), continue, end
        out.inicio_P(k) = on_k; out.pico_P(k) = pk; out.fin_P(k) = off_k;
        out.iso(k) = iso; out.polaridad(k) = s;
    end
    out = validar_entre_latidos(out, fs);
end


function v = a_logico(x)
% Convierte una columna leida del CSV (logica, numerica o texto) a logica.
    if islogical(x), v = x; return, end
    if isnumeric(x), v = x ~= 0 & ~isnan(x); return, end
    s = lower(strtrim(string(x)));
    v = s == "true" | s == "1";
end


function m = comparar_latidos(Pon, Poff, Qon, R, fs, PRref, FINref)
% Para cada latido: si el detector marco P (det), si el latido es evaluable
% (la P de referencia cae dentro de la senal) y los errores de inicio y fin
% (detector - referencia, ms). La referencia se ubica desde el inicio del
% QRS detectado en ese latido.
    Pon = Pon(:); Poff = Poff(:); Qon = Qon(:); R = R(:);
    nb = numel(R);
    m.det       = ~isnan(Pon) & ~isnan(Poff) & ~isnan(Qon);
    m.evaluable = true(nb, 1);
    m.err_on    = nan(nb, 1);
    m.err_off   = nan(nb, 1);
    if isnan(PRref), return, end                % registro sin P de referencia
    anc = Qon;
    sin_anc = isnan(anc);
    anc(sin_anc) = R(sin_anc) - round(0.040*fs);   % solo para decidir si el latido es evaluable
    m.evaluable = (anc - PRref/1000*fs) >= 1;
    e_on  = Qon - PRref/1000*fs;
    e_off = Qon - FINref/1000*fs;
    m.err_on(m.det)  = (Pon(m.det)  - e_on(m.det))  / fs * 1000;
    m.err_off(m.det) = (Poff(m.det) - e_off(m.det)) / fs * 1000;
end


function s = ternario(c, a, b) %#ok<DEFNU>
    if c, s = a; else, s = b; end
end


function [s, lo, hi] = wilson(x, n, z)
    if n == 0, s = NaN; lo = NaN; hi = NaN; return, end
    ph = x/n;
    c  = (ph + z^2/(2*n)) / (1 + z^2/n);
    h  = z*sqrt(ph*(1-ph)/n + z^2/(4*n^2)) / (1 + z^2/n);
    s = 100*ph; lo = 100*(c-h); hi = 100*(c+h);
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
% sobre una senal ya filtrada. En este script solo se usa para darle a los
% detectores 2 y 3 el QRS, el inicio del QRS y la ventana de busqueda (el
% detector 1 usa la copia de delinear_P.m). Incluye el mismo parametro
% excluir_qrs_umbral_ms para que las dos copias sean identicas.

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
            % Termino relativo sin los ultimos excluir_qrs_umbral_ms de la ventana
            % (arrastre del QRS en la wavelet). 0 = comportamiento original.
            w_ref = w;
            if isfield(p,'excluir_qrs_umbral_ms') && p.excluir_qrs_umbral_ms > 0
                excl  = round(p.excluir_qrs_umbral_ms/1000*fs);
                w_ref = w(1:max(1, numel(w) - excl));
            end
            th_pico = max(p.frac_max*max(abs(w_ref)), p.frac_pico*ruido_W);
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
            fr_ini = p.frac_amp_borde; fr_fin = p.frac_amp_borde;   % umbral de limites
            if isfield(p, 'frac_amp_borde_ini'), fr_ini = p.frac_amp_borde_ini; end
            if isfield(p, 'frac_amp_borde_fin'), fr_fin = p.frac_amp_borde_fin; end
            thr_a = fr_ini*abs(xsm(pico_g) - base_a);
            thr_b = fr_fin*abs(xsm(pico_g) - base_b);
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
        % latido pegado al comienzo de la senal: tramo demasiado corto para buscar la Q
        if numel(segmento_suave) <= round(0.012 * fs) + 1, continue, end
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