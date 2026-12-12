%% extraer_forma_P.m
% Extrae la FORMA COMPLETA de la onda P de cada ECG (12 derivaciones) para el
% clasificador, ademas de las 15 mediciones que ya se usan.
%
% Para cada ECG filtrado (ecg_fir501):
%   1) detecta los picos R (energia de la pendiente, todas las derivaciones);
%   2) se queda con los latidos sinusales regulares (RR previo dentro del 15 %
%      de la mediana: descarta extrasistoles y el latido que las sigue);
%   3) arma el LATIDO MEDIANO de cada derivacion, alineado en R;
%   4) toma la ventana de la onda P: de R-360 ms a R-60 ms, con la linea de base
%      en R-80 a R-60 ms (segmento PQ, igual criterio que v8), y la remuestrea a
%      30 puntos (cada 10 ms) -> 12 x 30 = 360 valores por ECG (forma de la P);
%   4b) guarda tambien el LATIDO COMPLETO (R-400 a R+500 ms, cada 10 ms):
%       12 x 90 valores (forma de P, QRS y T), en la variable Wl;
%   5) mediciones resumen por derivacion: maximo positivo, maximo negativo y area
%      absoluta de la P (36 valores), mas la variabilidad latido a latido de la P
%      en II y en V1 y la variabilidad del intervalo RR.
%
% Guarda Caracteristicas_onda_P\forma_P_<ETIQUETA>[_pKdeN].mat con:
%   study_id, W (n x 12 x 30, mV), R (tabla de resumen), derivs, t_ms
% Se puede cortar y volver a correr (guarda cada GUARDAR_CADA ECG) y dividir en
% varias ventanas con PARTE = [k K].
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
%RUTA_SEL  = fullfile(DIR_TESIS, 'Conjunto_final', 'conjunto_particiones.csv');   % trae la ruta de cada .mat
%ETIQUETA  = 'hr_original';         % OJO: borrar el forma_P_original.mat anterior antes de correr (le falta el latido completo)         % 'original' | 'prueba_nueva' (cambiar RUTA_SEL tambien)
% Para la prueba nueva:
RUTA_SEL  = fullfile(DIR_TESIS, 'Prueba_nueva', 'conjunto_prueba_nueva.csv'); ETIQUETA = 'hr_prueba_nueva';
GRUPOS    = ["FA", "FA,ACV", "Sin evento"];   % solo lo que usa el clasificador de FA
DIR_SAL   = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
PARTE     = [1 1];
GUARDAR_CADA = 500;
N_PRUEBA  = 0;                  % 0 = todos; un numero chico para probar

VENT_MS   = [-360 -60];         % ventana de la P respecto de R
LATIDO_MS = [-400 500];         % ademas: latido completo (P + QRS + T) para su forma
BASE_MS   = [-80 -60];          % linea de base (segmento PQ)
PASO_MS   = 4;                 % remuestreo de la forma
DERIVS    = {'I','II','III','aVR','aVL','aVF','V1','V2','V3','V4','V5','V6'};
%% =============================================================

S0 = readtable(RUTA_SEL, 'TextType', 'string');
S0 = S0(ismember(S0.grupo, GRUPOS), :);
idx = PARTE(1):PARTE(2):height(S0);
if N_PRUEBA > 0, idx = idx(1:min(N_PRUEBA, numel(idx))); end
S0 = S0(idx, :);
if PARTE(2) > 1, suf = sprintf('_p%dde%d', PARTE); else, suf = ''; end
ARCH = fullfile(DIR_SAL, sprintf('forma_P_%s%s.mat', ETIQUETA, suf));
n = height(S0); nt = round(diff(VENT_MS) / PASO_MS);
t_ms = VENT_MS(1) + PASO_MS/2 + (0:nt-1) * PASO_MS;
nomR = [strcat('Pmax_', DERIVS), strcat('Pmin_', DERIVS), strcat('Parea_', DERIVS), ...
        {'var_P_II', 'var_P_V1', 'var_RR', 'n_latidos'}];

if isfile(ARCH) && ~ismember('Wl', who('-file', ARCH))
    fprintf('El archivo %s es de la version vieja (sin latido completo): se rehace desde cero.\n', ARCH);
    delete(ARCH);
end
if isfile(ARCH)
    load(ARCH, 'study_id', 'W', 'Rm', 'hecho', 'Wl');
    fprintf('Retomando: %d de %d ya procesados\n', sum(hecho), n);
else
    study_id = S0.study_id; W = nan(n, 12, nt, 'single'); Rm = nan(n, numel(nomR)); hecho = false(n, 1);
    Wl = nan(n, 12, round(diff(LATIDO_MS) / PASO_MS), 'single');
end

t0 = tic; err = 0;
for i = find(~hecho)'
    try
        S = load(char(S0.ruta(i)));
        X = double(S.ecg_fir501); fs = double(S.fs);
        nom = strtrim(string(S.sig_name));
        [w, r, wl] = forma_un_ecg(X, fs, nom, DERIVS, VENT_MS, BASE_MS, PASO_MS, LATIDO_MS);
        W(i, :, :) = single(w); Rm(i, :) = r; Wl(i, :, :) = single(wl);
    catch ME
        err = err + 1;
        if err <= 5, fprintf('  error en %d: %s\n', S0.study_id(i), ME.message); end
    end
    hecho(i) = true;
    if mod(sum(hecho), GUARDAR_CADA) == 0 || i == n
        save(ARCH, 'study_id', 'W', 'Wl', 'Rm', 'hecho', 't_ms', 'nomR', 'DERIVS', '-v7.3');
        fprintf('  %d/%d | errores %d | faltan ~%.0f min\n', sum(hecho), n, err, ...
                toc(t0) / max(sum(hecho),1) * (n - sum(hecho)) / 60);
    end
end
R = array2table(Rm, 'VariableNames', nomR); R.study_id = study_id; %#ok<NASGU>
save(ARCH, 'study_id', 'W', 'Wl', 'Rm', 'R', 'hecho', 't_ms', 'nomR', 'DERIVS', '-v7.3');
fprintf('Listo: %s (%d ECG, %d con error)\n', ARCH, n, err);


%% ======================= funciones =======================
function [w, r, wl] = forma_un_ecg(X, fs, nom, DERIVS, VENT_MS, BASE_MS, PASO_MS, LATIDO_MS)
    nt = round(diff(VENT_MS) / PASO_MS);
    % ordenar derivaciones por nombre (MIMIC trae aVF antes que aVL)
    Y = nan(size(X,1), 12);
    for k = 1:12
        j = find(strcmpi(nom, DERIVS{k}), 1);
        if ~isempty(j), Y(:,k) = X(:,j); end
    end
    % 1) picos R: energia de la pendiente sumada en todas las derivaciones
    d = diff(fillmissing_simple(Y)); e = sum(d.^2, 2, 'omitnan');
    m = round(0.1*fs); e = conv(e, ones(m,1)/m, 'same');
    umb = 0.3 * prctile_simple(e, 99);
    sobre = e > umb; ini = find(diff([0; sobre]) == 1); fin = find(diff([sobre; 0]) == -1);
    Rk = zeros(0,1); ref = Y(:,2); if all(isnan(ref)), ref = Y(:,1); end
    for b = 1:numel(ini)
        a = max(1, ini(b) - round(0.05*fs)); z = min(size(Y,1), fin(b) + round(0.05*fs));
        [~, p] = max(abs(ref(a:z) - median(ref(a:z), 'omitnan'))); Rk(end+1,1) = a + p - 1; %#ok<AGROW>
    end
    Rk = Rk([true; diff(Rk) > round(0.25*fs)]);
    if numel(Rk) < 4, error('pocos latidos (%d)', numel(Rk)); end
    % 2) latidos regulares: RR previo dentro del 15 % de la mediana
    RR = diff(Rk) / fs * 1000; mRR = median(RR);
    ok = [false; abs(RR - mRR) <= 0.15 * mRR];
    ok(2:end) = ok(2:end) & [true; ok(2:end-1)];        % descarta tambien el latido que sigue a uno irregular
    v0 = round(VENT_MS(1)/1000*fs); v1 = round(VENT_MS(2)/1000*fs);
    l0 = round(LATIDO_MS(1)/1000*fs); l1 = round(LATIDO_MS(2)/1000*fs);
    ok = ok & Rk + min(v0, l0) > 1 & Rk + max(v1, l1) <= size(Y,1);
    Rk = Rk(ok);
    if numel(Rk) < 3, error('pocos latidos regulares (%d)', numel(Rk)); end
    % 3) latidos alineados: L(latido, muestra, derivacion)
    L = nan(numel(Rk), v1 - v0 + 1, 12);
    for b = 1:numel(Rk), L(b, :, :) = Y(Rk(b) + (v0:v1), :); end
    tt = (v0:v1) / fs * 1000;
    enBase = tt >= BASE_MS(1) & tt <= BASE_MS(2);
    L = L - mean(L(:, enBase, :), 2, 'omitnan');        % linea de base de cada latido en el PQ
    M = squeeze(median(L, 1, 'omitnan'));              % latido mediano: muestras x 12
    % 4) remuestreo a PASO_MS
    w = nan(12, nt);
    for k = 1:nt
        en = tt >= VENT_MS(1) + (k-1)*PASO_MS & tt < VENT_MS(1) + k*PASO_MS;
        w(:, k) = mean(M(en, :), 1, 'omitnan')';
    end
    % 5) resumen por derivacion y variabilidad
    dt = 1 / fs * 1000;
    pmax = max(M, [], 1); pmin = min(M, [], 1); area = sum(abs(M), 1, 'omitnan') * dt;
    vP = @(k) mean(std(L(:, :, k), 0, 1, 'omitnan'), 'omitnan') / max(max(M(:,k)) - min(M(:,k)), 1e-3);
    r = [pmax, pmin, area, vP(2), vP(7), std(RR) / mRR, numel(Rk)];
    % 4b) latido completo, con la misma linea de base (PQ)
    Ll = nan(numel(Rk), l1 - l0 + 1, 12);
    for b = 1:numel(Rk), Ll(b, :, :) = Y(Rk(b) + (l0:l1), :); end
    tl = (l0:l1) / fs * 1000;
    Ll = Ll - mean(Ll(:, tl >= BASE_MS(1) & tl <= BASE_MS(2), :), 2, 'omitnan');
    Ml = squeeze(median(Ll, 1, 'omitnan'));
    nl = round(diff(LATIDO_MS) / PASO_MS); wl = nan(12, nl);
    for k = 1:nl
        en = tl >= LATIDO_MS(1) + (k-1)*PASO_MS & tl < LATIDO_MS(1) + k*PASO_MS;
        wl(:, k) = mean(Ml(en, :), 1, 'omitnan')';
    end
end

function Y = fillmissing_simple(Y)
    Y(isnan(Y)) = 0;
end
function q = prctile_simple(x, p)
    x = sort(x(~isnan(x))); q = x(max(1, round(p/100 * numel(x))));
end