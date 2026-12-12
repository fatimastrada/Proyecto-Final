%% DETECCION DE R Y ONDA P EN UN REGISTRO YA FILTRADO (FIR 501)
% ==========================================================
% Version de la vista "MODO_SIMPLE" para las señales guardadas por
% filtrar_fir501.m. Se ingresa un Study ID, se busca su .mat en:
%   Tesis\Señales_filtradas_FIR501\FA
%   Tesis\Señales_filtradas_FIR501\ACV
%   Tesis\validacion_sin_p            (.mat filtrado o .hea/.dat original)
% y se detectan R y onda P (inicio, pico, fin) sobre ecg_fir501, SIN volver
% a filtrar. La decision "P presente" usa la misma regla que la evaluacion.
%
% Las marcas de inicio y fin de la P son las de la DELINEACION FINAL
% (delinear_P.m con mejora_P_configuracion.mat): combinan las 7
% derivaciones, son las mismas en cualquier derivacion que se elija y son
% las que se usan en la evaluacion y en la extraccion de caracteristicas.
%
% TOLERANCIA: una onda P detectada se toma como VALIDA solo si su inicio y su
% fin caen dentro de +-TOL_P_PCT % de la duracion de la P del equipo
% (machine_measurements); si la supera, no se toma como onda P. Se marca
% latido a latido y para el registro (mediana de los latidos, igual que en
% la evaluacion). Si el registro no tiene referencia del equipo, no se
% puede aplicar.
% Requiere delinear_P.m en la misma carpeta.
%
% Figura:
%   1) Señal filtrada completa con pico R e inicio / pico / fin de cada P
%   2) Wavelets (gruesa y fina) de la señal completa, con los limites de P
%   3) Ampliacion de un latido con P: limites detectados y los del equipo
%   4) Wavelets de ese latido
% Los ejes de tiempo de 1-2 y de 3-4 estan vinculados (zoom conjunto).
% ==========================================================

clear; clc; close all;

DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');
CARPETAS     = {fullfile(DIR_SENALES, 'FA'), fullfile(DIR_SENALES, 'ACV'), ...
                fullfile(DIR_TESIS, 'validacion_sin_p')};
NOMBRES_CARP = {'FA', 'ACV', 'SIN_P'};
MACHINE_FILE = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
MIN_PCT_LATIDOS = 30;        % igual que EV_MIN_PCT_LATIDOS
TOL_P_PCT    = 25;           % P valida: inicio y fin dentro de +-25 % de la duracion de la P del equipo
ARCH_CONFIG  = fullfile(DIR_SENALES, 'evaluacion', 'mejora_P_configuracion.mat');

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
p.excluir_qrs_umbral_ms = 0;   % 0 = detector evaluado; 40 = sin el arrastre del QRS (2*sigma)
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
p.medicion_P     = 'mediana';
p.ubic_min_lat       = 1;
p.ubic_max_iqr_PR_ms = Inf;
p.corr_PR_ms  = 0;
p.corr_Dur_ms = 0;
p.relajar_extremos = false;
p.deriv_medicion = {'II','I','III','aVF','aVL','V1','V2'};
p.multi_tol_ms   = 40;

if ~isfile(ARCH_CONFIG), error('No se encontro %s. Correr antes mejorar_ubicacion_P.m.', ARCH_CONFIG); end
if exist('delinear_P', 'file') ~= 2, error('No se encontro delinear_P.m (debe estar en la misma carpeta).'); end
load(ARCH_CONFIG, 'CFG');

%% ================= BUSCAR EL REGISTRO =================
study_id = strtrim(input('Ingrese el Study ID: ', 's'));
study_id = erase(study_id, "s");

rutas = strings(0,1); grupos = strings(0,1);
for c = 1:numel(CARPETAS)
    if ~isfolder(CARPETAS{c}), continue, end
    d = [dir(fullfile(CARPETAS{c}, '**', [study_id '.mat'])); ...
         dir(fullfile(CARPETAS{c}, '**', [study_id '.hea']))];
    for k = 1:numel(d)
        rutas(end+1,1)  = string(fullfile(d(k).folder, d(k).name)); %#ok<SAGROW>
        grupos(end+1,1) = string(NOMBRES_CARP{c});                   %#ok<SAGROW>
    end
end
if isempty(rutas)
    error('No se encontro el registro %s en las carpetas de señales filtradas.', study_id);
end
if numel(unique(grupos)) > 1
    fprintf('El registro esta en: %s (se usa %s)\n', strjoin(unique(grupos, 'stable'), ', '), grupos(1));
end
ruta = rutas(1); grupo = grupos(1);

[X, fs, nombres, ya_filtrada] = leer_registro(ruta);
if any(isnan(X(:)))
    fprintf('ATENCION: el registro tiene datos faltantes (NaN); se reemplazan por 0 para detectar.\n');
    X(isnan(X)) = 0;
end
if ~ya_filtrada
    [~, ~, X] = filtrar_ecg(X, fs, '');      % .hea/.dat original: mismo FIR 501
    X = double(X);
end

fprintf('\nRegistro %s (%s) | Fs: %g Hz | Muestras: %d | Derivaciones: %d\n', ...
    study_id, grupo, fs, size(X,1), size(X,2));
fprintf('\nDerivaciones disponibles:\n');
for i = 1:numel(nombres)
    fprintf('%d - %s\n', i, nombres(i));
end

txt = strtrim(input('\nIngrese la derivacion (Enter = II): ', 's'));
if isempty(txt)
    canal = find(strcmpi(nombres, 'II'), 1);
else
    canal = str2double(txt);
end
if isempty(canal) || isnan(canal) || canal < 1 || canal > size(X,2)
    error('Numero de derivacion invalido.');
end

senal  = X(:, canal);
nombre_canal = char(nombres(canal));
tiempo = (0:numel(senal)-1)' / fs;

%% ================= DETECCION =================
r  = detectar_onda_P(senal, fs, p);                     % R y wavelets de la derivacion elegida
dl = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);  % delineacion final de la P
pct_P = dl.pct_P; iqr_rp = dl.iqr_rp; P_si = dl.P_det;

% Marcas finales (indices enteros) y pico de la P en la derivacion elegida
N_ = numel(senal);
xsm_ = movmean(quitar_linea_base(senal, fs), max(1, round(0.010*fs)));
ini_k = round(dl.inicio_P); fin_k = round(dl.fin_P); qon_k = round(dl.qrs_on);
okP = find(~isnan(ini_k) & ~isnan(fin_k) & ~isnan(qon_k));
okP = okP(ini_k(okP) >= 1 & fin_k(okP) <= N_ & fin_k(okP) > ini_k(okP));
pico_k = nan(size(ini_k));
for k = okP(:)'
    a_ = fin_k(k) + 1; b_ = qon_k(k) - 1;
    if b_ - a_ >= 2, iso_ = median(xsm_(a_:b_)); else, iso_ = median(xsm_(max(1, ini_k(k) - round(0.015*fs)):ini_k(k))); end
    [~, im_] = max(abs(xsm_(ini_k(k):fin_k(k)) - iso_));
    pico_k(k) = ini_k(k) + im_ - 1;
end
okP = okP(:);
DurP_det = median((fin_k(okP) - ini_k(okP)) / fs * 1000);
PR_det   = median((qon_k(okP) - ini_k(okP)) / fs * 1000);

%% ================= REFERENCIA DEL EQUIPO =================
P_equipo_txt = 'sin dato'; PR_eq = NaN; Dur_eq = NaN; FinQ_eq = NaN;
try
    vars = {'study_id','p_onset','p_end','qrs_onset'};
    o_ = detectImportOptions(MACHINE_FILE);
    o_.SelectedVariableNames = vars;
    o_ = setvartype(o_, vars(2:end), 'double');
    m_ = readtable(MACHINE_FILE, o_);
    k_ = find(erase(strtrim(string(m_.study_id)), "s") == string(study_id), 1);
    if ~isempty(k_)
        v_ = [m_.p_onset(k_) m_.p_end(k_) m_.qrs_onset(k_)];
        v_(v_ >= 29999 | v_ < 0) = NaN;
        if all(~isnan(v_(1:2)))
            P_equipo_txt = 'SI';
            Dur_eq  = v_(2) - v_(1);
            PR_eq   = v_(3) - v_(1);          % inicio QRS - inicio P
            FinQ_eq = v_(3) - v_(2);          % inicio QRS - fin P
        else
            P_equipo_txt = 'NO';
        end
    end
catch ME
    fprintf('No se pudo leer machine_measurements: %s\n', ME.message);
end

%% ================= TOLERANCIA =================
% Error de inicio y de fin respecto de la P del equipo, ubicada en cada
% latido desde el inicio del QRS (misma comparacion que la evaluacion)
hay_ref  = ~isnan(PR_eq) && ~isnan(FinQ_eq) && ~isnan(Dur_eq);
tol_ms_  = TOL_P_PCT/100 * Dur_eq;
err_on_k = nan(size(ini_k)); err_off_k = nan(size(ini_k));
valida   = false(size(ini_k));
if hay_ref
    for k = okP(:)'
        err_on_k(k)  = (dl.inicio_P(k) - (dl.qrs_on(k) - PR_eq/1000*fs))   / fs * 1000;
        err_off_k(k) = (dl.fin_P(k)    - (dl.qrs_on(k) - FinQ_eq/1000*fs)) / fs * 1000;
        valida(k) = abs(err_on_k(k)) <= tol_ms_ && abs(err_off_k(k)) <= tol_ms_;
    end
end
okV  = okP(valida(okP));           % P validas (dentro de la tolerancia)
okNV = okP(~valida(okP));          % P detectadas fuera de la tolerancia
if hay_ref && P_si && ~isempty(okP)
    reg_valida = abs(median(err_on_k(okP))) <= tol_ms_ && abs(median(err_off_k(okP))) <= tol_ms_;
else
    reg_valida = false;
end

%% ================= RESULTADOS EN CONSOLA =================
Rv  = r.R(~isnan(r.R));

fprintf('\n==================================================\n');
fprintf('ECG %s (%s) - derivacion %s - FIR 501\n', study_id, grupo, nombre_canal);
fprintf('==================================================\n');
fprintf('Picos R detectados          : %d\n', numel(Rv));
fprintf('Latidos con P (%s)  : %.0f %%\n', ...
    ternario(p.presencia_multi, 'multideriv.', 'solo deriv.'), pct_P);
fprintf('IQR intervalo R - inicio P  : %.1f ms\n', iqr_rp);
fprintf('P presente (detector)       : %s\n', ternario(P_si, 'SI', 'NO'));
fprintf('P presente (equipo)         : %s\n', P_equipo_txt);
fprintf('\n%-10s | %-12s | %-12s\n', '', 'Detector', 'Equipo');
fprintf('%-10s | %8.1f ms  | %8.1f ms\n', 'PR', PR_det, PR_eq);
fprintf('%-10s | %8.1f ms  | %8.1f ms\n', 'Duracion P', DurP_det, Dur_eq);
fprintf('(detector: delineacion final, %d derivaciones; equipo: 12 derivaciones)\n', numel(dl.derivaciones));

fprintf('\nTOLERANCIA: inicio y fin dentro de +-%g %% de la duracion de la P del equipo', TOL_P_PCT);
if hay_ref
    fprintf(' (+-%.1f ms)\n', tol_ms_);
    fprintf('P validas (dentro de la tolerancia): %d de %d latidos con P detectada\n', numel(okV), numel(okP));
    fprintf('P del registro (mediana de los latidos): %s\n', ...
        ternario(reg_valida, 'VALIDA (dentro de la tolerancia)', ternario(P_si, 'NO VALIDA (fuera de la tolerancia)', 'no detectada')));
else
    fprintf('\nSin referencia de la P del equipo: no se puede aplicar la tolerancia.\n');
end

fprintf('\nLatidos con P detectada: %d de %d (pico de la P en %s)\n', numel(okP), numel(dl.R), nombre_canal);
for k = okP(:)'
    if hay_ref
        est_ = sprintf(' | error inicio %+5.1f / fin %+5.1f ms | %s', err_on_k(k), err_off_k(k), ...
            ternario(valida(k), 'VALIDA', 'fuera de la tolerancia'));
    else
        est_ = '';
    end
    fprintf(['  QRS %2d: inicio P = %.3f s | pico = %.3f s | fin = %.3f s | ' ...
             'duracion = %5.1f ms | PR = %5.1f ms%s\n'], k, tiempo(ini_k(k)), ...
        tiempo(pico_k(k)), tiempo(fin_k(k)), ...
        (fin_k(k) - ini_k(k))/fs*1000, (qon_k(k) - ini_k(k))/fs*1000, est_);
end

%% ================= FIGURA =================
figure('Name', ['Deteccion de R y onda P - ECG ' study_id], ...
    'Color', 'w', 'Position', [60 40 1300 950]);

% 1) Señal completa
ax1 = subplot(4, 1, 1);
yl = [min(senal) max(senal)]; yl = yl + [-0.1 0.1]*max(diff(yl), eps);
hold on; grid on;
if hay_ref, okMarca = okV; else, okMarca = okP; end    % sin referencia: se muestran todas
for k = okMarca(:)'
    patch(tiempo([ini_k(k) fin_k(k) fin_k(k) ini_k(k)]), ...
        [yl(1) yl(1) yl(2) yl(2)], [1 0.85 0.4], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.35, 'HandleVisibility', 'off');
end
if hay_ref
    for k = okNV(:)'
        patch(tiempo([ini_k(k) fin_k(k) fin_k(k) ini_k(k)]), ...
            [yl(1) yl(1) yl(2) yl(2)], [0.85 0.85 0.85], ...
            'EdgeColor', 'none', 'FaceAlpha', 0.50, 'HandleVisibility', 'off');
    end
end
plot(tiempo, senal, 'Color', [0.47 0.67 0.19], 'HandleVisibility', 'off');
pk = pico_k(okMarca);
h = gobjects(5,1);
% (si una lista esta vacia se dibuja un punto NaN, para que la leyenda funcione)
px = @(idx) ternario(isempty(idx), NaN, tiempo(idx));
py = @(idx) ternario(isempty(idx), NaN, senal(idx));
h(1) = plot(px(Rv), py(Rv), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
h(2) = plot(px(ini_k(okMarca)), py(ini_k(okMarca)), 'g>', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
h(3) = plot(px(pk), py(pk), 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 5);
h(4) = plot(px(fin_k(okMarca)), py(fin_k(okMarca)), 'b<', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
h(5) = plot(px(pico_k(okNV)), py(pico_k(okNV)), 'kx', 'MarkerSize', 8, 'LineWidth', 1.5);
ylim(yl); xlim([0 tiempo(end)]); ylabel('mV'); xlabel('Tiempo (s)');
legend(h, {'Pico R', 'Inicio P valida', 'Pico P valida', 'Fin P valida', ...
    sprintf('P fuera de +-%g %% (no valida)', TOL_P_PCT)}, 'Location', 'northeastoutside');
if hay_ref
    txt_tol = sprintf('P validas (+-%g %%): %d de %d  |  registro: %s', TOL_P_PCT, numel(okV), ...
        numel(okP), ternario(reg_valida, 'VALIDA', 'NO VALIDA'));
else
    txt_tol = 'sin referencia: tolerancia no aplicable';
end
title(sprintf(['ECG %s (%s) - %s - FIR 501  |  P presente: %s  |  P segun el equipo: %s  |  %s'], ...
    study_id, grupo, nombre_canal, ternario(P_si, 'SI', 'NO'), P_equipo_txt, txt_tol), 'Interpreter', 'none');

% 2) Wavelets de la señal completa (las que usa el detector)
ax2 = subplot(4, 1, 2);
plot(tiempo, r.W, 'r', 'LineWidth', 1); hold on; grid on;
plot(tiempo, r.Wf, 'Color', [0.6 0.6 0.6]);
yline(0, 'k:', 'HandleVisibility', 'off');
for k = okMarca(:)'
    xline(tiempo(ini_k(k)), 'g--', 'HandleVisibility', 'off');
    xline(tiempo(fin_k(k)),    'b--', 'HandleVisibility', 'off');
end
xlim([0 tiempo(end)]); ylabel('Wavelet'); xlabel('Tiempo (s)');
legend(sprintf('Wavelet gruesa (\\sigma = %g ms)', p.sigma_ms), ...
       sprintf('Wavelet fina (\\sigma = %g ms)', p.sigma_fino_ms), ...
       'Location', 'northeastoutside');
title('Wavelets (derivada de gaussiana) - lineas punteadas: inicio (verde) y fin (azul) de P');
linkaxes([ax1 ax2], 'x');

% 3) y 4) Ampliacion de un latido con P (el central entre los detectados)
ax3 = subplot(4, 1, 3);
if isempty(okP)
    text(0.5, 0.5, sprintf('No se detecto onda P en %s', nombre_canal), ...
        'HorizontalAlignment', 'center', 'Units', 'normalized');
    axis(ax3, 'off');
else
    if ~isempty(okV), lista_ = okV; else, lista_ = okP; end   % preferir un latido valido
    k  = lista_(ceil(numel(lista_)/2));
    i0 = max(1, qon_k(k) - round(0.40*fs));
    i1 = min(numel(senal), qon_k(k) + round(0.20*fs));
    yl3 = [min(senal(i0:i1)) max(senal(i0:i1))]; yl3 = yl3 + [-0.1 0.1]*max(diff(yl3), eps);
    hold on; grid on;
    if hay_ref
        % Ventanas de tolerancia alrededor del inicio y fin del equipo
        ini_eq_t = dl.qrs_on(k) - PR_eq/1000*fs;  fin_eq_t = dl.qrs_on(k) - FinQ_eq/1000*fs;
        tl = tol_ms_/1000*fs;
        for c_ = [ini_eq_t fin_eq_t]
            a_ = max(1, round(c_ - tl)); b_ = min(numel(senal), round(c_ + tl));
            patch(tiempo([a_ b_ b_ a_]), [yl3(1) yl3(1) yl3(2) yl3(2)], [0.80 0.90 1.00], ...
                'EdgeColor', 'none', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
        end
    end
    plot(tiempo(i0:i1), senal(i0:i1), 'k', 'LineWidth', 1.2);
    xline(tiempo(ini_k(k)), 'g-', 'LineWidth', 1.5);
    plot(tiempo(pico_k(k)), senal(pico_k(k)), 'mo', 'MarkerFaceColor', 'm');
    xline(tiempo(fin_k(k)),    'b-', 'LineWidth', 1.5);
    xline(tiempo(qon_k(k)),   'k:', 'LineWidth', 1.2);
    leyenda = {'ECG filtrado', 'Inicio P (final)', 'Pico P', 'Fin P (final)', 'Inicio QRS'};
    if ~isnan(PR_eq) && ~isnan(Dur_eq)
        % Limites del equipo ubicados desde el inicio del QRS detectado
        ini_eq = qon_k(k) - round(PR_eq/1000*fs);
        fin_eq = ini_eq + round(Dur_eq/1000*fs);
        if ini_eq >= 1
            xline(tiempo(ini_eq), 'g--', 'LineWidth', 1.5);
            xline(tiempo(fin_eq), 'b--', 'LineWidth', 1.5);
            leyenda = [leyenda, {'Inicio P equipo', 'Fin P equipo'}];
        end
    end
    xlim([tiempo(i0) tiempo(i1)]); ylim(yl3);
    ylabel('mV'); xlabel('Tiempo (s)');
    legend(leyenda, 'Location', 'northeastoutside');
    if hay_ref
        est_ = sprintf('  |  error inicio %+.1f / fin %+.1f ms (tolerancia +-%g %% de la duracion de la P, celeste): %s', ...
            err_on_k(k), err_off_k(k), TOL_P_PCT, ternario(valida(k), 'P VALIDA', 'P NO VALIDA'));
    else
        est_ = '';
    end
    title(sprintf('Latido %d  |  duracion P = %.1f ms  |  PR = %.1f ms  (equipo: %.1f / %.1f ms)%s', ...
        k, (fin_k(k) - ini_k(k))/fs*1000, (qon_k(k) - ini_k(k))/fs*1000, ...
        Dur_eq, PR_eq, est_));

    % 4) Wavelets del latido
    ax4 = subplot(4, 1, 4);
    plot(tiempo(i0:i1), r.W(i0:i1), 'r', 'LineWidth', 1.2); hold on; grid on;
    plot(tiempo(i0:i1), r.Wf(i0:i1), 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
    yline(0, 'k:', 'HandleVisibility', 'off');
    xline(tiempo(ini_k(k)), 'g-',  'HandleVisibility', 'off');
    xline(tiempo(pico_k(k)),   'm--', 'HandleVisibility', 'off');
    xline(tiempo(fin_k(k)),    'b-',  'HandleVisibility', 'off');
    xline(tiempo(qon_k(k)),   'k:',  'HandleVisibility', 'off');
    xlim([tiempo(i0) tiempo(i1)]);
    ylabel('Wavelet'); xlabel('Tiempo (s)');
    legend('Wavelet gruesa', 'Wavelet fina', 'Location', 'northeastoutside');
    title('Wavelets del latido: los flancos de la P son el maximo y el minimo de la wavelet gruesa');
    linkaxes([ax3 ax4], 'x');
end


%% ==========================================================
% FUNCIONES LOCALES (las mismas de evaluar_detectores_FIR501.m)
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

    % Presencia + ubicacion
    c2  = string(t.Clase_ubicacion);
    mal = nnz(c2 == "FP+FN");
    VP2 = nnz(c2 == "VP");
    FN2 = nnz(c2 == "FN") + mal;
    FP2 = nnz(c2 == "FP") + mal;
    [r.SeU,  r.SeUl,  r.SeUh]  = wilson(VP2, VP2 + FN2, z);
    [r.PrU,  r.PrUl,  r.PrUh]  = wilson(VP2, VP2 + FP2, z);
    [r.PrUc, r.PrUcl, r.PrUch] = wilson(VP2, VP2 + mal, z);   % solo registros con P

    amb = conP & logical(t.P_detectada) & logical(t.Ubicacion_confiable);
    r.MAE_PR  = mean(abs(t.Error_PR_ms(amb)),   'omitnan');
    r.MAE_Dur = mean(abs(t.Error_DurP_ms(amb)), 'omitnan');
    r.Sesgo_PR  = mean(t.Error_PR_ms(amb),   'omitnan');
    r.Sesgo_Dur = mean(t.Error_DurP_ms(amb), 'omitnan');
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
            % Termino relativo sin los ultimos excluir_qrs_umbral_ms de la ventana:
            % la wavelet gruesa arrastra la pendiente del QRS hacia atras y, si se
            % incluye, el umbral queda por encima de los extremos de la P.
            % 0 = comportamiento original (version evaluada).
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