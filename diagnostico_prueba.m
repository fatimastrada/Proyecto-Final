%% diagnostico_prueba.m
% Diagnostico sobre los registros de la corrida de prueba:
%   1) escala de amplitud: QRS pico a pico en II (mediana por registro)
%   2) motivos por los que el detector de delineacion descarta la P en II
%   3) inicio de la ventana de busqueda de II respecto del inicio de la P
%      combinado, en los latidos descartados por motivo 3
% No modifica nada: solo lee el CSV de la prueba y vuelve a delinear.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_SEL     = fullfile(DIR_SENALES, 'Seleccion_final_365dias');
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
ARCH_CSV    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P', 'caracteristicas_onda_P_v2_21.csv');
MIN_PCT_LATIDOS = 30;
%% =============================================================

p = parametros_detector();
load(ARCH_CONFIG, 'CFG');
T = readtable(ARCH_CSV);
grp = string(T.grupo);
nR  = height(T);

qrs_pp  = nan(nR, 1);
motivos = zeros(nR, 10);          % columnas: motivo 0 a 9
off_med = nan(nR, 1);             % mediana del inicio de la ventana (ms) en latidos con motivo 3
off_pos = nan(nR, 1);             % fraccion de esos latidos con la ventana despues del inicio de la P

for i = 1:nR
    sid = T.study_id(i);
    S = load(fullfile(DIR_SEL, char(grp(i)), sprintf('%d.mat', sid)));
    X = double(S.ecg_fir501); fs = double(S.fs);
    nombres = strtrim(string(S.sig_name));
    d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);

    % 1) QRS pico a pico en II
    c = find(strcmpi(nombres, 'II'), 1);
    x = quitar_linea_base(X(:, c), fs);
    R = round(d.R(~isnan(d.R)));
    pp = nan(numel(R), 1);
    for k = 1:numel(R)
        a = max(1, R(k) - round(0.12*fs)); b = min(numel(x), R(k) + round(0.12*fs));
        pp(k) = max(x(a:b)) - min(x(a:b));
    end
    qrs_pp(i) = median(pp, 'omitnan');

    % 2) motivos de descarte en II
    r = d.r_II;
    m = r.motivo(:);
    motivos(i, :) = histcounts(m, -0.5:1:9.5);

    % 3) ventana de busqueda en los latidos con motivo 3
    o = [];
    for k = 2:numel(r.Q)
        if m(k) ~= 3 || isnan(r.Q(k)) || isnan(r.R(k-1)) || isnan(d.inicio_P(k)), continue, end
        iv = max(r.Q(k) - round(p.ventana_max*fs), r.R(k-1) + round(0.55*(r.Q(k) - r.R(k-1))));
        o(end+1) = (iv - d.inicio_P(k)) / fs * 1000; %#ok<AGROW>
    end
    if ~isempty(o), off_med(i) = median(o); off_pos(i) = mean(o > 0); end
    fprintf('.');
end
fprintf('\n');

%% ---------------- por registro ----------------
fprintf('\n%10s %-7s %7s %6s %6s | %4s %4s %4s %4s %4s %4s %4s | %8s %6s\n', ...
        'study_id', 'grupo', 'QRSpp', 'QRSneg', 'fracII', ...
        'm0', 'm2', 'm3', 'm4', 'm5', 'm6', 'm8', 'vent_m3', 'frac+');
for i = 1:nR
    fprintf('%10d %-7s %6.2f  %6.2f %6.2f | %4d %4d %4d %4d %4d %4d %4d | %+7.0f  %6.2f\n', ...
            T.study_id(i), grp(i), qrs_pp(i), T.QRS_II_negativo(i), T.frac_II_delineable(i), ...
            motivos(i, [1 3 4 5 6 7 9]), off_med(i), off_pos(i));
end
fprintf('(QRSpp en mV; m0..m8 = latidos por motivo; vent_m3 = mediana del inicio de la ventana\n');
fprintf(' respecto del inicio de la P en los latidos con motivo 3; frac+ = fraccion con la ventana tarde)\n');

%% ---------------- global ----------------
tot = sum(motivos, 1);
fprintf('\nMotivos en II, todos los latidos (%d):\n', sum(tot));
nombresM = {'aceptada','sin Q','ventana corta','< 2 extremos','sin par valido', ...
            'duracion/pico','amplitud baja','polaridad','incoherente','sin base'};
for c = 1:10
    if tot(c) > 0, fprintf('  %d %-16s %4d (%.0f %%)\n', c-1, nombresM{c}, tot(c), 100*tot(c)/sum(tot)); end
end
fprintf('\nQRS pico a pico en II: mediana %.2f mV (IQR %.2f-%.2f)\n', ...
        median(qrs_pp, 'omitnan'), prctile(qrs_pp, 25), prctile(qrs_pp, 75));
fprintf('Registros con latidos de motivo 3: %d; en ellos la ventana empieza tarde en el %.0f %% (mediana)\n', ...
        sum(~isnan(off_pos)), 100*median(off_pos, 'omitnan'));