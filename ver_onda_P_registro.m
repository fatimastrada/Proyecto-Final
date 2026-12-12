%% ver_onda_P_registro.m
% Grafica un registro del conjunto final con la onda P delineada en II, I,
% III, aVF y V1, la linea isoelectrica de cada derivacion, el pico usado
% para el PWPT en II y la porcion negativa terminal de V1 (PTFV1).
% Imprime las caracteristicas del registro tal como quedan en el CSV
% (usa las mismas funciones que calcular_caracteristicas_P.m) y las compara
% con machine_measurements. Sirve para validar a ojo y para figuras.
clear; clc; close all;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_SEL     = DIR_SENALES;   % las senales estan en Senales_filtradas_FIR501\<grupo>
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
RUTA_MM     = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
GRUPOS      = {'ACV', 'FA', 'FA,ACV', 'Control'};   % carpetas donde se busca el registro
MIN_PCT_LATIDOS = 30;
MOSTRAR_EQUIPO  = true;    % lee machine_measurements (tarda unos segundos)
GUARDAR_PNG     = true;
%% =============================================================

p = parametros_detector();
U = umbrales_P();
load(ARCH_CONFIG, 'CFG');

sid = strtrim(input('Study ID: ', 's'));
sid = erase(sid, 's');
ruta = ''; grupo = '';
for g = 1:numel(GRUPOS)
    r = fullfile(DIR_SEL, GRUPOS{g}, [sid '.mat']);
    if isfile(r), ruta = r; grupo = GRUPOS{g}; break, end
end
if isempty(ruta), error('No se encontro %s en %s', sid, DIR_SEL); end

S = load(ruta);
X = double(S.ecg_fir501); fs = double(S.fs);
nombres = strtrim(string(S.sig_name));
N = size(X, 1);
d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);
conP = ~isnan(d.inicio_P(:)) & ~isnan(d.fin_P(:)) & ~isnan(d.qrs_on(:));
fprintf('\nRegistro %s (%s): %d latidos, %d con P, P detectada = %d\n', ...
        sid, grupo, numel(d.R), sum(conP), d.P_det);
if ~any(conP), error('El registro no tiene latidos con onda P.'); end

derivs = {'II','I','III','aVF','V1'};
xb = struct();
for k = 1:numel(derivs)
    c = find(strcmpi(nombres, derivs{k}), 1);
    if isempty(c) || any(isnan(X(:, c)))
        xb.(derivs{k}) = [];
    else
        xb.(derivs{k}) = quitar_linea_base(X(:, c), fs);
    end
end
t  = (0:N-1)' / fs;
Rv = round(d.R(~isnan(d.R))); Rv = Rv(:);

%% ---------- figura 1: tira completa de II y V1 ----------
f1 = figure('Name', ['Registro ' sid], 'Color', 'w', 'Position', [50 80 1400 600]);
tira = {'II', 'V1'};
for s = 1:2
    nm = tira{s}; x = xb.(nm);
    subplot(2, 1, s); hold on; box on; grid on;
    if isempty(x), title([nm ': no disponible']); continue, end
    plot(t, x, 'k');
    yl = [min(x) max(x)] + [-0.05 0.05];
    for k = find(conP)'
        patch(([d.inicio_P(k) d.fin_P(k) d.fin_P(k) d.inicio_P(k)] - 1) / fs, ...
              [yl(1) yl(1) yl(2) yl(2)], [0.2 0.6 1], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    plot((Rv - 1) / fs, x(Rv), 'rv', 'MarkerFaceColor', 'r');
    ylim(yl); ylabel([nm ' (mV)']);
    if s == 1, title(sprintf('Registro %s (%s): onda P delineada (celeste)', sid, grupo)); end
end
xlabel('Tiempo (s)');

%% ---------- figura 2: latido representativo ampliado ----------
% Latido de duracion mediana, lejos de los bordes del registro.
kk = find(conP);
centro = kk(d.inicio_P(kk) > 0.5*fs & d.qrs_on(kk) < N - 0.5*fs);
if isempty(centro), centro = kk; end
durs = d.fin_P(centro) - d.inicio_P(centro);
[~, j] = min(abs(durs - median(durs)));
k  = centro(j);
on = round(d.inicio_P(k)); of = round(d.fin_P(k)); q = round(d.qrs_on(k));
a  = max(1, on - round(0.15*fs)); b = min(N, q + round(0.12*fs));
tms = ((a:b) - on) / fs * 1000;

f2 = figure('Name', ['Latido ' sid], 'Color', 'w', 'Position', [80 60 1100 900]);
for s = 1:numel(derivs)
    nm = derivs{s}; x = xb.(nm);
    subplot(numel(derivs), 1, s); hold on; box on; grid on;
    if isempty(x), title([nm ': no disponible']); continue, end
    [seg, iso] = segmento(x, on, of, q, fs);
    plot(tms, x(a:b), 'k', 'LineWidth', 1);
    if ~isnan(iso), yline(iso, '--', 'Color', [0.4 0.4 0.4]); end
    xline(0, 'b', 'LineWidth', 1.2); xline((of - on)/fs*1000, 'b', 'LineWidth', 1.2);
    xline((q - on)/fs*1000, 'm:', 'LineWidth', 1.2);
    if ~isempty(seg)
        if strcmp(nm, 'II')
            [~, ip] = max(seg);                          % pico usado para el PWPT
            plot((ip - 1)/fs*1000, x(on + ip - 1), 'o', 'Color', [0 0.6 0], ...
                 'MarkerFaceColor', [0 0.8 0]);
        elseif strcmp(nm, 'V1')
            [~, ~, ~, ~, ia, ib] = ptf_v1(seg, fs, U.ptf_umbral_mV);
            if ~isempty(ia)
                tt = (on + ia - 1):(on + ib - 1);
                area((tt - on)/fs*1000, x(tt), iso, 'FaceColor', [1 0.5 0.5], ...
                     'EdgeColor', 'none', 'FaceAlpha', 0.5, 'ShowBaseLine', 'off');
            end
        end
    end
    ylabel([nm ' (mV)']);
    if s == 1
        title(sprintf(['Latido %d: inicio y fin de P (azul), inicio del QRS (magenta), ' ...
                       'isoelectrica (gris), pico para PWPT (verde)'], k));
    end
end
xlabel('Tiempo desde el inicio de la P (ms)');

%% ---------- V1 latido por latido ----------
fprintf('\nV1: porcion negativa terminal por latido (existencia: < -%.2f mV; bordes en cruces por cero)\n', ...
        U.ptf_umbral_mV);
fprintf('%7s %9s %10s %10s %12s %8s\n', 'latido', 'dur P', 'prof (mV)', 'dur (ms)', 'PTF (uV*ms)', 'sin +');
for j = 1:numel(kk)
    kb = kk(j);
    o1 = round(d.inicio_P(kb)); o2 = round(d.fin_P(kb)); o3 = round(d.qrs_on(kb));
    seg = segmento(xb.V1, o1, o2, o3, fs);
    if isempty(seg), continue, end
    [~, ptf, pr, du, ~, ~, sp] = ptf_v1(seg, fs, U.ptf_umbral_mV);
    fprintf('%7d %6.0f ms %10.3f %10.0f %12.0f %8d\n', kb, (o2 - o1)/fs*1000, pr, du, ptf, sp);
end

%% ---------- delineacion por derivacion (dispersion) ----------
if isfield(d, 'ON_deriv')
    durL = (d.OFF_deriv(conP, :) - d.ON_deriv(conP, :)) / fs * 1000;
    fprintf('\nDuracion de la P por derivacion (mediana de los latidos validos):\n');
    for c = 1:numel(d.deriv_marcas)
        fprintf('  %-4s %6.0f ms  (%d de %d latidos)\n', d.deriv_marcas{c}, ...
                median(durL(:, c), 'omitnan'), sum(~isnan(durL(:, c))), sum(conP));
    end
end

%% ---------- diagnostico del detector en II ----------
r = d.r_II;
fprintf('\nII sin filtrar (detector de delineacion), ms por latido:\n');
fprintf('  %s\n', sprintf('%.0f ', (r.fin_P - r.inicio_P) / fs * 1000));
fprintf('  motivo: %s\n', sprintf('%d ', r.motivo));
fprintf(['  (0 aceptada, 1 sin Q, 2 ventana corta, 3 < 2 extremos, 4 sin par valido,\n' ...
         '   5 duracion/pico fuera de rango, 6 amplitud baja, 7 polaridad, 8 incoherente, 9 sin base)\n']);
fprintf('  Inicio de la ventana de busqueda de II respecto del inicio de la P combinado:\n');
for k = 2:min(4, numel(r.Q))
    if isnan(r.Q(k)) || isnan(r.R(k-1)) || isnan(d.inicio_P(k)), continue, end
    RRk = r.Q(k) - r.R(k-1);
    iv  = max(r.Q(k) - round(p.ventana_max*fs), r.R(k-1) + round(0.55*RRk));
    fprintf('    latido %d: %+.0f ms (positivo = la ventana empieza despues del inicio de la P)\n', ...
            k, (iv - d.inicio_P(k)) / fs * 1000);
end

%% ---------- caracteristicas del registro (igual que en el CSV) ----------
fr = medir_registro(X, nombres, fs, d, U);
fprintf('\nCaracteristicas del registro %s:\n', sid);
fn = fieldnames(fr);
for i = 1:numel(fn)
    v = fr.(fn{i});
    if isstring(v) || ischar(v)
        fprintf('  %-24s %s\n', fn{i}, v);
    else
        fprintf('  %-24s %.4g\n', fn{i}, v);
    end
end

%% ---------- comparacion con el equipo ----------
if MOSTRAR_EQUIPO && isfile(RUTA_MM)
    o = detectImportOptions(RUTA_MM);
    cols = intersect({'study_id','p_onset','p_end','qrs_onset','p_axis'}, o.VariableNames, 'stable');
    o.SelectedVariableNames = cols;
    mm = readtable(RUTA_MM, o);
    mm = mm(mm.study_id == str2double(sid), :);
    if isempty(mm)
        fprintf('\nSin datos del equipo para %s\n', sid);
    else
        mm = mm(1, :);
        fprintf('\nComparacion con el equipo (machine_measurements):\n');
        if all(ismember({'p_onset','p_end'}, cols)) && mm.p_onset < 5000 && mm.p_end < 5000
            fprintf('  Duracion P: script %5.0f ms | equipo %5.0f ms\n', fr.dur_P_ms, mm.p_end - mm.p_onset);
            if ismember('qrs_onset', cols)
                fprintf('  PR:         script %5.0f ms | equipo %5.0f ms\n', fr.PR_ms, mm.qrs_onset - mm.p_onset);
            end
        else
            fprintf('  El equipo no informa inicio y fin de la P.\n');
        end
        if ismember('p_axis', cols)
            fprintf('  Eje P:      script %5.0f    | equipo %5.0f\n', fr.eje_P_calc, mm.p_axis);
        end
    end
end

if GUARDAR_PNG
    dirF = fullfile(DIR_TESIS, 'Caracteristicas_onda_P', 'figuras');
    if ~exist(dirF, 'dir'), mkdir(dirF); end
    print(f1, fullfile(dirF, ['registro_' sid '.png']), '-dpng', '-r200');
    print(f2, fullfile(dirF, ['latido_' sid '.png']), '-dpng', '-r200');
    fprintf('Figuras guardadas en %s\n', dirF);
end