%% SENSIBILIDAD Y PRECISION DE LA UBICACION DE LA ONDA P (VERSION FINAL)
% ==========================================================
% Evalua la delineacion final de la onda P (delinear_P.m con la
% configuracion de mejora_P_configuracion.mat) frente a las marcas del
% electrocardiografo (machine_measurements: p_onset, p_end, qrs_onset).
%
% Registros: los 600 de validacion con onda P (evaluacion_FIR501_registros.csv).
% Referencia: ubicada en cada latido desde el inicio del QRS detectado
%     inicio P de referencia = inicio QRS - (qrs_onset - p_onset)
%     fin P de referencia    = inicio QRS - (qrs_onset - p_end)
% P verdadera: inicio y fin dentro de +-TOL_ELEGIDA % de la duracion de la P
% del equipo en ese registro. Si la P detectada supera la tolerancia no se
% toma como onda P (cuenta como FP y como FN).
%   Sensibilidad = VP / (VP + FN)      Precision = VP / (VP + FP)
% Por latido y por registro (mediana de los latidos del registro).
%
% EXCL_QRS_MS: 0 = detector evaluado originalmente; 40 = umbral de la
% wavelet calculado sin los ultimos 40 ms de la ventana (arrastre del QRS).
% Cada valor guarda sus marcas y su barrido en archivos distintos (sufijo),
% asi los resultados del detector original no se pisan.
%
% Requiere delinear_P.m (con el parametro excluir_qrs_umbral_ms) en el path
% y haber corrido mejorar_ubicacion_P.m.
% ==========================================================

clear; clc; close all;

%% ================= CONFIGURACION =================
EXCL_QRS_MS = 40;            % 0 = detector original | 40 = con la correccion del umbral

DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_EVAL     = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas']);
ARCHIVO_EVAL = fullfile(DIR_EVAL, 'evaluacion_FIR501_registros.csv');
% Los ECG posteriores al evento se movieron a otra carpeta al armar el
% conjunto final, pero forman parte de los 600 registros de validacion del
% detector: se buscan tambien ahi para evaluar siempre el mismo conjunto.
DIR_POST     = fullfile(DIR_TESIS, ['Se' char(241) 'ales_Posteriores_Alevento(filtradas)']);
MACHINE_FILE = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
ARCH_CONFIG  = fullfile(DIR_EVAL, 'mejora_P_configuracion.mat');
if EXCL_QRS_MS > 0, SUFIJO = sprintf('_excl%d', EXCL_QRS_MS); else, SUFIJO = ''; end
ARCH_MARCAS  = fullfile(DIR_EVAL, ['ubicacion_P_marcas_final' SUFIJO '.mat']);
ARCH_BARRIDO = fullfile(DIR_EVAL, ['ubicacion_P_barrido_final' SUFIJO '.csv']);

TOLERANCIAS = [5 10 15 20 25 30 40 50];   % % de la duracion de la P del equipo
TOL_ELEGIDA = 25;                         % P verdadera: inicio y fin dentro de +-25 %
RECALCULAR  = false;
GRUPOS      = {'FA', 'ACV'};
MIN_PCT_LATIDOS = 30;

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
p.excluir_qrs_umbral_ms = EXCL_QRS_MS;

TOLERANCIAS = unique([TOLERANCIAS, TOL_ELEGIDA]);

%% ================= CONFIGURACION DE LA DELINEACION =================
if ~isfile(ARCH_CONFIG), error('No se encontro %s. Correr antes mejorar_ubicacion_P.m.', ARCH_CONFIG); end
if exist('delinear_P', 'file') ~= 2, error('No se encontro delinear_P.m (debe estar en el path).'); end
if EXCL_QRS_MS > 0 && ~contains(fileread(which('delinear_P')), 'excluir_qrs_umbral_ms')
    error('El delinear_P.m del path no tiene el parametro excluir_qrs_umbral_ms (version vieja).');
end
load(ARCH_CONFIG, 'CFG');
fprintf('Detector: excluir_qrs_umbral_ms = %d (%s)\n', EXCL_QRS_MS, ...
        ternario(EXCL_QRS_MS > 0, 'con la correccion del umbral', 'original'));

%% ================= DELINEACION (una sola vez) =================
recalc = RECALCULAR || ~isfile(ARCH_MARCAS);
if ~recalc
    S_ = load(ARCH_MARCAS);
    recalc = ~isequal(S_.CFG_marcas, CFG);
    if isfield(S_, 'excl_marcas'), recalc = recalc || S_.excl_marcas ~= EXCL_QRS_MS; end
    if recalc, fprintf('La configuracion cambio: se vuelve a delinear.\n'); end
end
if ~recalc
    M = S_.M;
    fprintf('Se usan las marcas guardadas (%d registros): %s\n', numel(M), ARCH_MARCAS);
else
    opts = detectImportOptions(ARCHIVO_EVAL, 'VariableNamingRule', 'preserve');
    opts = setvartype(opts, {'Study_ID', 'Grupo'}, 'string');
    T = readtable(ARCHIVO_EVAL, opts);
    T = T(a_logico(T.P_equipo) & ismember(strtrim(T.Grupo), string(GRUPOS)), :);
    ids = strtrim(T.Study_ID); grupos = strtrim(T.Grupo); n = numel(ids);
    fprintf('Registros de validacion con onda P: %d\n', n);

    fprintf('Leyendo machine_measurements...\n');
    vars = {'study_id','p_onset','p_end','qrs_onset'};
    o_ = detectImportOptions(MACHINE_FILE);
    o_.SelectedVariableNames = vars;
    o_ = setvartype(o_, vars(2:end), 'double');
    mm = readtable(MACHINE_FILE, o_);
    for v = vars(2:end)
        c = mm.(v{1}); c(c >= 29999 | c < 0) = NaN; mm.(v{1}) = c;
    end
    [~, loc] = ismember(ids, erase(strtrim(string(mm.study_id)), "s"));

    % indice de los ECG que se movieron a la carpeta de posteriores al evento
    mapa = containers.Map('KeyType', 'char', 'ValueType', 'char');
    if isfolder(DIR_POST)
        ex = dir(fullfile(DIR_POST, '**', '*.mat'));
        [nomU, iu] = unique({ex.name});
        for j = 1:numel(nomU), mapa(nomU{j}) = fullfile(ex(iu(j)).folder, nomU{j}); end
        fprintf('ECG en la carpeta de posteriores al evento: %d\n', numel(nomU));
    else
        fprintf('ATENCION: no se encontro %s\n', DIR_POST);
    end
    n_post = 0;

    Mc = {}; t0 = tic;
    for i = 1:n
        try
            if loc(i) == 0, error('sin dato en machine_measurements'); end
            pon = mm.p_onset(loc(i)); pof = mm.p_end(loc(i)); qon = mm.qrs_onset(loc(i));
            ruta = fullfile(DIR_SENALES, char(grupos(i)), [char(ids(i)) '.mat']);
            if ~isfile(ruta) && isKey(mapa, [char(ids(i)) '.mat'])
                ruta = mapa([char(ids(i)) '.mat']); n_post = n_post + 1;
            end
            S = load(ruta, 'ecg_fir501', 'fs', 'sig_name');
            fs = double(S.fs);
            dl = delinear_P(S.ecg_fir501, S.sig_name, fs, p, CFG, MIN_PCT_LATIDOS);
            m = comparar_latidos(dl.inicio_P, dl.fin_P, dl.qrs_on, dl.R, fs, qon - pon, qon - pof);
            Mc{end+1, 1} = struct('Study_ID', char(ids(i)), 'Grupo', char(grupos(i)), ...
                'Dur_ref_ms', pof - pon, 'P_det', dl.P_det, 'm', m); %#ok<SAGROW>
        catch ME
            fprintf('  %s omitido: %s\n', ids(i), ME.message);
        end
        if mod(i, 50) == 0 || i == n
            t = toc(t0); fprintf('  %d/%d | faltan ~%.0f min\n', i, n, t/i*(n - i)/60);
        end
    end
    M = [Mc{:}];
    fprintf('Registros evaluados: %d de %d (%d leidos de la carpeta de posteriores al evento)\n', ...
            numel(M), n, n_post);
    CFG_marcas = CFG; %#ok<NASGU>
    excl_marcas = EXCL_QRS_MS; %#ok<NASGU>
    save(ARCH_MARCAS, 'M', 'CFG_marcas', 'excl_marcas');
end

%% ================= METRICAS =================
niveles = {'Latido', 'Registro'}; crit = {'Inicio', 'Fin', 'Inicio y fin'};
grupos_inf = [GRUPOS, {'Total'}]; gM = string({M.Grupo})'; z = 1.96;
filas = {};
for n_ = 1:2
    for g_ = 1:numel(grupos_inf)
        if strcmp(grupos_inf{g_}, 'Total'), Ms = M; else, Ms = M(gM == string(grupos_inf{g_})); end
        for t_ = 1:numel(TOLERANCIAS)
            [VP, FP, FN, tolmed, nRef] = contar(Ms, TOLERANCIAS(t_), niveles{n_});
            for k = 1:3
                [se, sl, sh] = wilson(VP(k), VP(k) + FN(k), z);
                [pr, pl, ph] = wilson(VP(k), VP(k) + FP(k), z);
                filas(end+1, :) = {string(niveles{n_}), string(grupos_inf{g_}), string(crit{k}), ...
                    TOLERANCIAS(t_), tolmed, VP(k), FP(k), FN(k), se, sl, sh, pr, pl, ph, nRef}; %#ok<SAGROW>
            end
        end
    end
end
R = cell2table(filas, 'VariableNames', {'Nivel','Grupo','Criterio','Tolerancia','Tol_mediana_ms', ...
    'VP','FP','FN','Sensibilidad','Se_IC_inf','Se_IC_sup','Precision','Pr_IC_inf','Pr_IC_sup','N_con_P'});
writetable(R, ARCH_BARRIDO);

%% ================= INFORME =================
lin = repmat('=', 1, 100); sep = repmat('-', 1, 100);
fprintf('\n%s\n SENSIBILIDAD Y PRECISION DE LA UBICACION DE LA ONDA P - VERSION FINAL\n', lin);
fprintf(' Detector: excluir_qrs_umbral_ms = %d\n', EXCL_QRS_MS);
fprintf(' Delineacion: combinacion %s, regularizacion %s, umbral %g %% / %g %%, sesgo %+.1f / %+.1f ms\n', ...
    CFG.comb, CFG.reg, 100*CFG.fr_ini, 100*CFG.fr_fin, CFG.c_on*CFG.sesgo, CFG.c_off*CFG.sesgo);
fprintf(' Referencia: electrocardiografo (machine_measurements) - %d registros con onda P\n%s\n', numel(M), lin);

for n_ = 1:2
    niv = string(niveles{n_});
    q = R(R.Nivel == niv & R.Grupo == "Total", :);
    [e_on, e_off] = errores(M, char(niv));
    fprintf('\nPOR %s - %d %s con onda P de referencia\n', upper(char(niv)), q.N_con_P(1), ...
        ternario(niv == "Latido", 'latidos', 'registros'));
    fprintf('Error detector - equipo (media +- DE): inicio %+.1f +- %.1f ms | fin %+.1f +- %.1f ms\n', ...
        e_on(1), e_on(2), e_off(1), e_off(2));
    fprintf('%s\n%-20s | %-21s | %-21s | %-21s\n', sep, 'Tolerancia', '      Inicio', '       Fin', '    Inicio y fin');
    fprintf('%-20s | %-21s | %-21s | %-21s\n%s\n', '', '  Sens.      Prec.', '  Sens.      Prec.', '  Sens.      Prec.', sep);
    for t_ = 1:numel(TOLERANCIAS)
        qt = q(q.Tolerancia == TOLERANCIAS(t_), :);
        fprintf('%4g %% (~%5.1f ms)    ', TOLERANCIAS(t_), qt.Tol_mediana_ms(1));
        for k = 1:3
            fk = qt(qt.Criterio == string(crit{k}), :);
            fprintf('| %6.1f %%   %6.1f %% ', fk.Sensibilidad, fk.Precision);
        end
        fprintf('\n');
    end
end

fprintf('\n%s\n RESULTADO: inicio y fin dentro de +-%g %% de la duracion de la P del equipo\n', lin, TOL_ELEGIDA);
fprintf(' Una P fuera de la tolerancia no se toma como onda P (cuenta como FP y como FN).\n%s\n', lin);
fprintf('%-10s %-7s | %-26s | %-26s | %s\n', 'Nivel', 'Grupo', 'Sensibilidad (IC 95%)', ...
    'Precision (IC 95%)', 'VP / FP / FN');
for n_ = 1:2
    for g_ = 1:numel(grupos_inf)
        fk = R(R.Nivel == string(niveles{n_}) & R.Grupo == string(grupos_inf{g_}) & ...
               R.Criterio == "Inicio y fin" & R.Tolerancia == TOL_ELEGIDA, :);
        fprintf('%-10s %-7s | %6.1f %% (%5.1f - %5.1f)    | %6.1f %% (%5.1f - %5.1f)    | %d / %d / %d\n', ...
            niveles{n_}, grupos_inf{g_}, fk.Sensibilidad, fk.Se_IC_inf, fk.Se_IC_sup, ...
            fk.Precision, fk.Pr_IC_inf, fk.Pr_IC_sup, fk.VP, fk.FP, fk.FN);
    end
end
fk = R(R.Nivel == "Latido" & R.Grupo == "Total" & R.Criterio == "Inicio y fin" & R.Tolerancia == TOL_ELEGIDA, :);
fprintf('(tolerancia mediana: +-%.1f ms)\nResultados completos con IC: %s\n', fk.Tol_mediana_ms, ARCH_BARRIDO);

%% ================= COMPARACION CON EL DETECTOR ORIGINAL =================
ARCH_ORIG = fullfile(DIR_EVAL, 'ubicacion_P_barrido_final.csv');
if EXCL_QRS_MS > 0 && isfile(ARCH_ORIG)
    R0 = readtable(ARCH_ORIG, 'TextType', 'string');
    fprintf('\n%s\n COMPARACION: original vs excluir_qrs_umbral_ms = %d (inicio y fin, +-%g %%)\n%s\n', ...
        lin, EXCL_QRS_MS, TOL_ELEGIDA, lin);
    fprintf('%-10s %-7s | %-22s | %-22s\n', 'Nivel', 'Grupo', 'Sensibilidad orig -> nuevo', 'Precision orig -> nuevo');
    for n_ = 1:2
        for g_ = 1:numel(grupos_inf)
            f1 = R(R.Nivel == string(niveles{n_}) & R.Grupo == string(grupos_inf{g_}) & ...
                   R.Criterio == "Inicio y fin" & R.Tolerancia == TOL_ELEGIDA, :);
            f0 = R0(R0.Nivel == string(niveles{n_}) & R0.Grupo == string(grupos_inf{g_}) & ...
                    R0.Criterio == "Inicio y fin" & R0.Tolerancia == TOL_ELEGIDA, :);
            if isempty(f0), continue, end
            fprintf('%-10s %-7s | %5.1f %% -> %5.1f %% (%+5.1f) | %5.1f %% -> %5.1f %% (%+5.1f)\n', ...
                niveles{n_}, grupos_inf{g_}, f0.Sensibilidad, f1.Sensibilidad, ...
                f1.Sensibilidad - f0.Sensibilidad, f0.Precision, f1.Precision, f1.Precision - f0.Precision);
        end
    end
elseif EXCL_QRS_MS > 0
    fprintf('\n(No se encontro %s para comparar con el detector original.)\n', ARCH_ORIG);
end

%% ================= FIGURA =================
figure('Name', sprintf('Ubicacion de la onda P - excl %d ms', EXCL_QRS_MS), 'Color', 'w', ...
       'Position', [80 80 1150 700]);
estilos = {'-o', '-s', '-^'};
colores = [0.20 0.45 0.75; 0.95 0.60 0.20; 0.30 0.65 0.30];
metricas = {'Sensibilidad', 'Precision'};
for n_ = 1:2
    for m_ = 1:2
        subplot(2, 2, (n_ - 1)*2 + m_); hold on; grid on;
        for k = 1:3
            q = R(R.Nivel == string(niveles{n_}) & R.Grupo == "Total" & R.Criterio == string(crit{k}), :);
            plot(q.Tolerancia, q.(metricas{m_}), estilos{k}, 'Color', colores(k,:), ...
                'LineWidth', 1.4, 'MarkerFaceColor', colores(k,:));
        end
        xline(TOL_ELEGIDA, 'k--', sprintf('%g %%', TOL_ELEGIDA), 'HandleVisibility', 'off');
        ylim([0 100]); xlim([min(TOLERANCIAS) max(TOLERANCIAS)]);
        xlabel('Tolerancia (% de la duracion de la P)'); ylabel([metricas{m_} ' (%)']);
        title(sprintf('%s por %s', metricas{m_}, lower(niveles{n_})));
        legend(crit, 'Location', 'southeast');
    end
end


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function [VP, FP, FN, tolmed, nRef] = contar(Ms, tol_pct, nivel)
% VP, FP y FN [inicio, fin, inicio y fin].
    VP = zeros(1,3); FP = zeros(1,3); FN = zeros(1,3); tols = []; nRef = 0;
    porLatido = strcmp(nivel, 'Latido');
    for r = 1:numel(Ms)
        m = Ms(r).m;
        tol = tol_pct/100 * Ms(r).Dur_ref_ms; tols(end+1) = tol; %#ok<AGROW>
        d = m.det(:) & m.evaluable(:);
        if porLatido
            okOn = d & abs(m.err_on(:)) <= tol; okOff = d & abs(m.err_off(:)) <= tol;
            oks = [nnz(okOn), nnz(okOff), nnz(okOn & okOff)];
            VP = VP + oks; FP = FP + nnz(d) - oks; FN = FN + nnz(m.evaluable) - oks;
            nRef = nRef + nnz(m.evaluable);
        else
            nRef = nRef + 1;
            if Ms(r).P_det && any(d)
                ok = [abs(median(m.err_on(d))) <= tol, abs(median(m.err_off(d))) <= tol];
                ok(3) = ok(1) && ok(2);
                VP = VP + ok; FP = FP + ~ok; FN = FN + ~ok;
            else
                FN = FN + 1;
            end
        end
    end
    tolmed = median(tols);
end


function [e_on, e_off] = errores(M, nivel)
% [media, DE] del error de inicio y de fin (ms).
    a = []; b = [];
    for r = 1:numel(M)
        m = M(r).m; d = m.det(:) & m.evaluable(:);
        if ~any(d), continue, end
        if strcmp(nivel, 'Latido')
            a = [a; m.err_on(d)]; b = [b; m.err_off(d)]; %#ok<AGROW>
        elseif M(r).P_det
            a(end+1,1) = median(m.err_on(d)); b(end+1,1) = median(m.err_off(d)); %#ok<AGROW>
        end
    end
    e_on = [mean(a), std(a)]; e_off = [mean(b), std(b)];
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


function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end


function [s, lo, hi] = wilson(x, n, z)
    if n == 0, s = NaN; lo = NaN; hi = NaN; return, end
    ph = x/n;
    c  = (ph + z^2/(2*n)) / (1 + z^2/n);
    h  = z*sqrt(ph*(1-ph)/n + z^2/(4*n^2)) / (1 + z^2/n);
    s = 100*ph; lo = 100*(c-h); hi = 100*(c+h);
end