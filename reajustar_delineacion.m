%% reajustar_delineacion.m
% Vuelve a elegir la configuracion de la delineacion de la onda P usando SOLO
% registros de la particion de AJUSTE, con el objetivo de que el inicio, el
% fin y la DURACION se parezcan mas a los del equipo (machine_measurements).
% Despues evalua la configuracion elegida (y la actual) en registros de
% VALIDACION, que no participan de la eleccion. La particion de PRUEBA no se usa.
%
% Configuracion actual (mejora_P_configuracion.mat):
%   comb = 'mediana', reg = 'mediana', fr_ini = fr_fin = 0.25, sesgo +22.5 / -1.0 ms
%
% Alternativas que se prueban:
%   FRACCIONES    fraccion de la amplitud que define inicio y fin (Paso 8)
%   COMBINACIONES como se combinan las 7 derivaciones en cada latido
%                 'mediana' | 'segundo' (segunda mas extrema) | 'extremo'
%                 (inicio mas temprano y fin mas tardio, como el equipo)
%   REGULARIZ     'ninguna' | 'mediana' | 'recorte' (solo latidos a > 20 ms)
% La correccion de sesgo de cada alternativa es la mediana de su error en el
% ajuste (se estima, no se elige).
%
% Para que sea rapido, delinear_P se corre UNA vez por fraccion y registro;
% la combinacion y la regularizacion se rehacen aca a partir de las marcas
% de cada derivacion (d.ON_deriv, d.OFF_deriv), con el mismo codigo que
% delinear_P.m.
%
% Salidas (en Evaluacion_SenalesFiltradas):
%   reajuste_delineacion_ajuste.csv      todas las alternativas en el ajuste
%   reajuste_delineacion_validacion.csv  elegida vs actual en validacion
%   mejora_P_configuracion_v2.mat        CFG elegida (NO reemplaza a la actual)
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_EVAL   = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas']);
RUTA_CONJ  = fullfile(DIR_TESIS, 'Conjunto_final', 'conjunto_particiones.csv');
RUTA_MM    = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
ARCH_CFG   = fullfile(DIR_EVAL, 'mejora_P_configuracion.mat');
ARCH_CFG2  = fullfile(DIR_EVAL, 'mejora_P_configuracion_v2.mat');

N_AJUSTE      = 600;    % registros de ajuste (repartidos por grupo)
N_VALIDACION  = 400;    % registros de validacion
FRACCIONES    = [0.10 0.15 0.20 0.25];
COMBINACIONES = {'mediana', 'segundo', 'extremo'};
REGULARIZ     = {'ninguna', 'mediana', 'recorte'};
TOL_PCT       = 25;     % acierto: inicio y fin dentro de +-25 % de la duracion del equipo
MIN_PCT_LATIDOS = 30;
SEMILLA       = 7;
%% =============================================================

p = parametros_detector();
if ~isfield(p, 'multi_tol_ms'), p.multi_tol_ms = 40; end
load(ARCH_CFG, 'CFG'); CFG_actual = CFG;
fprintf('Umbral del detector: excluir_qrs_umbral_ms = %g\n', p.excluir_qrs_umbral_ms);

%% ---------------- registros con P medida por el equipo ----------------
T = readtable(RUTA_CONJ, 'TextType', 'string');
o = detectImportOptions(RUTA_MM);
o.SelectedVariableNames = {'study_id','p_onset','p_end','qrs_onset'};
mm = readtable(RUTA_MM, o);
for v = {'p_onset','p_end','qrs_onset'}
    c = mm.(v{1}); c(c >= 29999 | c < 0) = NaN; mm.(v{1}) = c;
end
[esta, pos] = ismember(T.study_id, mm.study_id);
T.PR_eq  = nan(height(T), 1); T.DF_eq = T.PR_eq;          % ms antes del inicio del QRS
T.PR_eq(esta) = mm.qrs_onset(pos(esta)) - mm.p_onset(pos(esta));
T.DF_eq(esta) = mm.qrs_onset(pos(esta)) - mm.p_end(pos(esta));
T.dur_eq = T.PR_eq - T.DF_eq;
T = T(T.dur_eq > 0 & T.dur_eq < 250 & T.DF_eq >= 0, :);

rng(SEMILLA);
A = muestra(T(T.particion == "ajuste", :), N_AJUSTE);
V = muestra(T(T.particion == "validacion", :), N_VALIDACION);
fprintf('Ajuste: %d registros | Validacion: %d registros (con P del equipo)\n', height(A), height(V));

%% ---------------- delineacion (una vez por fraccion) ----------------
fprintf('\nDelineando el ajuste...\n');
MA = delinear_todos(A, FRACCIONES, p, CFG_actual, MIN_PCT_LATIDOS);
fprintf('Delineando la validacion...\n');
MV = delinear_todos(V, unique([FRACCIONES, CFG_actual.fr_ini]), p, CFG_actual, MIN_PCT_LATIDOS);

%% ---------------- alternativas en el AJUSTE ----------------
filas = {};
for fr = FRACCIONES
    for c = COMBINACIONES
        for r = REGULARIZ
            [eI, eF] = errores(MA, A, fr, c{1}, r{1}, p);
            cOn = median(eI, 'omitnan'); cOff = median(eF, 'omitnan');   % sesgo estimado
            m = metricas(eI - cOn, eF - cOff, A.dur_eq, TOL_PCT);
            filas(end+1, :) = {fr, c{1}, r{1}, cOn, cOff, m.det, m.acierto, m.dur_media, ...
                               m.dur_sd, m.r, m.pendiente, m.mayor20}; %#ok<SAGROW>
        end
    end
end
R = cell2table(filas, 'VariableNames', {'fraccion','combinacion','regularizacion', ...
    'sesgo_inicio_ms','sesgo_fin_ms','P_delineada_pct','acierto_pct','dif_dur_media_ms', ...
    'dif_dur_sd_ms','r_duracion','pendiente_duracion','dif_dur_mayor20_pct'});
R = sortrows(R, {'acierto_pct','dif_dur_sd_ms'}, {'descend','ascend'});
writetable(R, fullfile(DIR_EVAL, 'reajuste_delineacion_ajuste.csv'));

fprintf('\n=== AJUSTE: mejores 10 alternativas (de %d) ===\n', height(R));
fprintf('acierto = inicio y fin dentro de +-%d %%; dif_dur = script - equipo; pendiente 1 = sin "aplastamiento"\n', TOL_PCT);
disp(R(1:min(10, height(R)), :));
fila_act = R(R.fraccion == CFG_actual.fr_ini & strcmp(R.combinacion, CFG_actual.comb) & ...
             strcmp(R.regularizacion, CFG_actual.reg), :);
fprintf('Configuracion actual en este ajuste:\n'); disp(fila_act);

%% ---------------- elegida vs actual en VALIDACION ----------------
el = R(1, :);
conf = {sprintf('Elegida (%s/%s/%.2f)', el.combinacion{1}, el.regularizacion{1}, el.fraccion), ...
         el.fraccion, el.combinacion{1}, el.regularizacion{1}, el.sesgo_inicio_ms, el.sesgo_fin_ms; ...
        'Actual (mediana/mediana/0.25)', CFG_actual.fr_ini, CFG_actual.comb, CFG_actual.reg, ...
         CFG_actual.c_on, CFG_actual.c_off};
fv = {};
for k = 1:size(conf, 1)
    [eI, eF] = errores(MV, V, conf{k,2}, conf{k,3}, conf{k,4}, p);
    m = metricas(eI - conf{k,5}, eF - conf{k,6}, V.dur_eq, TOL_PCT);
    fv(end+1, :) = {conf{k,1}, m.det, m.acierto, m.dur_media, m.dur_sd, m.r, m.pendiente, m.mayor20}; %#ok<SAGROW>
end
RV = cell2table(fv, 'VariableNames', {'configuracion','P_delineada_pct','acierto_pct', ...
    'dif_dur_media_ms','dif_dur_sd_ms','r_duracion','pendiente_duracion','dif_dur_mayor20_pct'});
writetable(RV, fullfile(DIR_EVAL, 'reajuste_delineacion_validacion.csv'));
fprintf('\n=== VALIDACION (registros que no participaron de la eleccion) ===\n');
disp(RV);

CFG = struct('comb', el.combinacion{1}, 'reg', el.regularizacion{1}, 'fr_ini', el.fraccion, ...
             'fr_fin', el.fraccion, 'sesgo', true, 'c_on', el.sesgo_inicio_ms, 'c_off', el.sesgo_fin_ms);
save(ARCH_CFG2, 'CFG');
fprintf('\nConfiguracion elegida guardada en %s (la actual no se modifico).\n', ARCH_CFG2);


%% ======================= FUNCIONES =======================
function S = muestra(T, n)
% n registros repartidos en partes iguales entre los grupos (o todos si hay menos)
    g = unique(T.grupo); idx = [];
    for k = 1:numel(g)
        ii = find(T.grupo == g(k));
        idx = [idx; ii(randperm(numel(ii), min(numel(ii), ceil(n/numel(g)))))]; %#ok<AGROW>
    end
    S = T(idx, :);
end

function M = delinear_todos(T, fracciones, p, CFG0, min_pct)
% Para cada registro y fraccion: marcas por derivacion, inicio del QRS combinado
% y frecuencia de muestreo. Sin regularizacion ni sesgo (se aplican despues).
    M = cell(height(T), numel(fracciones)); t0 = tic;
    for i = 1:height(T)
        try
            S = load(char(T.ruta(i)));
            X = double(S.ecg_fir501); fs = double(S.fs); nom = strtrim(string(S.sig_name));
            for f = 1:numel(fracciones)
                C = CFG0; C.comb = 'mediana'; C.reg = 'ninguna'; C.sesgo = false;
                C.fr_ini = fracciones(f); C.fr_fin = fracciones(f);
                d = delinear_P(X, nom, fs, p, C, min_pct);
                M{i, f} = struct('fr', fracciones(f), 'ON', d.ON_deriv, 'OFF', d.OFF_deriv, ...
                                 'Qon', d.qrs_on(:), 'fs', fs);
            end
        catch ME
            fprintf('  error %d: %s\n', T.study_id(i), ME.message);
        end
        if mod(i, 50) == 0
            fprintf('  %d / %d (%.1f min)\n', i, height(T), toc(t0)/60);
        end
    end
end

function [eI, eF] = errores(M, T, fr, comb, reg, p)
% Error por registro (ms) del inicio y del fin respecto del equipo, medidos
% como distancia al inicio del QRS. Positivo = el detector marca mas tarde.
    n = height(T); eI = nan(n,1); eF = nan(n,1);
    for i = 1:n
        k = find(cellfun(@(s) ~isempty(s) && abs(s.fr - fr) < 1e-9, M(i,:)), 1);
        if isempty(k), continue, end
        s = M{i,k}; fs = s.fs;
        [Pon, Poff] = combinar(s.ON, s.OFF, s.Qon, comb, fs, p);
        [Pon, Poff] = regularizar(Pon, Poff, s.Qon, reg, fs, 20);
        ok = ~isnan(Pon) & ~isnan(Poff) & ~isnan(s.Qon);
        if ~any(ok), continue, end
        PR = median(s.Qon(ok) - Pon(ok)) / fs * 1000;
        DF = median(s.Qon(ok) - Poff(ok)) / fs * 1000;
        eI(i) = T.PR_eq(i) - PR;
        eF(i) = T.DF_eq(i) - DF;
    end
end

function m = metricas(eI, eF, dur_eq, tol_pct)
    ok = ~isnan(eI) & ~isnan(eF);
    tol = tol_pct/100 * dur_eq;
    m.det = 100 * mean(ok);
    m.acierto = 100 * mean(ok & abs(eI) <= tol & abs(eF) <= tol);
    dd = eF(ok) - eI(ok);                       % duracion script - equipo
    m.dur_media = mean(dd); m.dur_sd = std(dd);
    m.mayor20 = 100 * mean(abs(dd) > 20);
    de = dur_eq(ok); ds = de + dd;
    cc = corrcoef(de, ds); m.r = cc(1,2);
    b = polyfit(de, ds, 1); m.pendiente = b(1);
end

function [Pon, Poff] = combinar(ON, OFF, Qon, modo, fs, p)
% Igual que combinar() de delinear_P.m, con el inicio del QRS ya combinado.
    nb = size(ON, 1); Pon = nan(nb,1); Poff = nan(nb,1);
    tolP = round(p.multi_tol_ms/1000*fs);
    dmin = p.dur_min*fs; dmax = p.dur_max*fs;
    for k = 1:nb
        if isnan(Qon(k)), continue, end
        on = ON(k,:); off = OFF(k,:);
        ok = ~isnan(on) & ~isnan(off) & (off - on) >= dmin & (off - on) <= dmax;
        if ~any(ok), continue, end
        if nnz(ok) >= 3
            ok = ok & abs(on - median(on(ok))) <= tolP & abs(off - median(off(ok))) <= tolP;
            if ~any(ok), continue, end
        end
        o = sort(on(ok), 'ascend'); f = sort(off(ok), 'descend');
        switch modo
            case 'extremo', a = o(1); b = f(1);
            case 'segundo'
                if numel(o) >= 3, a = o(2); b = f(2); else, a = o(1); b = f(1); end
            case 'mediana', a = median(on(ok)); b = median(off(ok));
        end
        if Qon(k) <= a || b <= a, continue, end
        Pon(k) = a; Poff(k) = b;
    end
end

function [Pon, Poff] = regularizar(Pon, Poff, Qon, modo, fs, recorte_ms)
% Igual que regularizar() de delinear_P.m.
    d = ~isnan(Pon) & ~isnan(Poff) & ~isnan(Qon);
    if strcmp(modo, 'ninguna') || nnz(d) < 3, return, end
    don = Qon - Pon; doff = Qon - Poff;
    mon = median(don(d)); moff = median(doff(d));
    switch modo
        case 'mediana', s_on = d; s_off = d;
        case 'recorte'
            lim = recorte_ms/1000*fs;
            s_on = d & abs(don - mon) > lim; s_off = d & abs(doff - moff) > lim;
    end
    Pon(s_on) = Qon(s_on) - mon;
    Poff(s_off) = Qon(s_off) - moff;
end