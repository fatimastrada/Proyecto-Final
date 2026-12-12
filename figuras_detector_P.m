%% figuras_detector_P.m
% Genera las figuras de la tesis que muestran, paso a paso, como trabaja el
% detector de onda P sobre un registro REAL. Usa exactamente las mismas
% funciones y parametros que el resto del trabajo (delinear_P.m,
% parametros_detector.m, mejora_P_configuracion.mat), de modo que lo que se
% ve en las figuras es lo que hizo el detector.
%
% Figuras (PNG a 300 dpi en Tesis\Figuras_tesis\detector_P):
%   fig1_QRS.png            Deteccion del QRS (Pan-Tompkins simplificado)
%   fig2_ventana.png        Ventana de busqueda de la P en un latido
%   fig3_wavelet.png        Transformada wavelet a dos escalas, umbral
%                           (original y corregido) y extremos elegidos
%   fig4_limites_II.png     Delineacion en II: linea isoelectrica, pico y limites
%   fig5_combinacion.png    Marcas de las 7 derivaciones y delineacion combinada
%   fig6_registro.png       Resultado en todo el registro
% Ademas escribe epigrafes_figuras.txt con un epigrafe sugerido para cada una.
%
% Uso: elegir STUDY_ID (un registro con P bien visible) y correr. Si el
% latido elegido automaticamente no es representativo, fijar LATIDO a mano.
% Requiere en el path: delinear_P.m, parametros_detector.m, quitar_linea_base.m.
clear; clc; close all;

%% ======================= CONFIGURACION =======================
STUDY_ID   = 43390862;   % registro a mostrar (alternativas: 42912412, 48077661, 47275660)
LATIDO     = 0;          % 0 = automatico (latido con P cercano al centro)
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENAL  = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
ARCH_CFG   = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
DIR_FIG    = fullfile(DIR_TESIS, 'Figuras_tesis', 'detector_P');
RES_DPI    = 300;
TAM_LETRA  = 10;
%% =============================================================

if ~exist(DIR_FIG, 'dir'), mkdir(DIR_FIG); end
p = parametros_detector();
load(ARCH_CFG, 'CFG');
fprintf('Umbral del detector: excluir_qrs_umbral_ms = %g\n', p.excluir_qrs_umbral_ms);

% ---------- buscar y leer el registro ----------
a = dir(fullfile(DIR_SENAL, '**', sprintf('%d.mat', STUDY_ID)));
if isempty(a), error('No encontre %d.mat dentro de %s', STUDY_ID, DIR_SENAL); end
S = load(fullfile(a(1).folder, a(1).name));
X = double(S.ecg_fir501); fs = double(S.fs);
nombres = strtrim(string(S.sig_name));
fprintf('Registro: %s\n', fullfile(a(1).folder, a(1).name));

% ---------- correr el detector (igual que en calcular_caracteristicas_P) ----------
d = delinear_P(X, nombres, fs, p, CFG, 30);
r = d.r_II;                                  % salida del detector en II
iII = find(strcmpi(nombres, 'II'), 1);
N = size(X, 1); t = (0:N-1)/fs;
R = r.R(:); nb = numel(R);

% ---------- elegir el latido ----------
okk = find(~isnan(r.inicio_P(:)) & ~isnan(d.inicio_P(:)) & (1:nb)' > 1);
if isempty(okk), error('El detector no encontro P en II en este registro: elegir otro STUDY_ID.'); end
if LATIDO == 0
    [~, j] = min(abs(R(okk) - N/2)); k = okk(j);
else
    k = LATIDO;
end
fprintf('Latido mostrado: %d de %d\n', k, nb);

% ---------- reconstruccion de los pasos internos para el latido k ----------
% (mismas formulas que detectar_onda_P en delinear_P.m)
x   = r.x;                                   % II sin linea de base
xsm = movmean(x, max(1, round(0.010*fs)));
W = r.W; Wf = r.Wf;
sgf = max(1.5, p.sigma_fino_ms/1000*fs);
aW = sort(abs(W)); ruido_W = median(aW(1:max(1, floor(numel(aW)/2))));
Q = r.Q(k); qon = r.qrs_on(k);
ini_v = max(1, Q - round(p.ventana_max*fs));
RRk = Q - R(k-1);
ini_v = max(ini_v, R(k-1) + round(0.55*RRk));
fin_v = qon - round(p.margen_qrs*fs);        % (el detector usa un inicio de QRS
                                             %  apenas mas temprano para la ventana)
idx = ini_v:fin_v; w = W(idx);
th_orig = max(p.frac_max*max(abs(w)), p.frac_pico*ruido_W);
excl = round(40/1000*fs);
th_corr = max(p.frac_max*max(abs(w(1:max(1, numel(w)-excl)))), p.frac_pico*ruido_W);
th_uso = th_orig; if p.excluir_qrs_umbral_ms > 0, th_uso = th_corr; end
c = w(2:end-1);
ext = sort([find(c > w(1:end-2) & c >= w(3:end) & c > th_uso) + 1; ...
            find(c < w(1:end-2) & c <= w(3:end) & c < -th_uso) + 1]);
% par elegido (misma regla que el detector)
cand = zeros(0, 3);
for jj = 1:numel(ext)-1
    e1 = ext(jj); e2 = ext(jj+1);
    if sign(w(e1)) == sign(w(e2)), continue, end
    sep = (e2 - e1)/fs; if sep < p.sep_min || sep > p.sep_max, continue, end
    centro = ini_v + round((e1+e2)/2) - 1; dist = (qon - centro)/fs*1000;
    if dist < p.dist_min_ms || dist > p.dist_max_ms, continue, end
    cand(end+1, :) = [e1, e2, min(abs(w(e1)), abs(w(e2)))]; %#ok<SAGROW>
end
par = [];
if ~isempty(cand)
    eleg = find(cand(:,3) >= p.frac_score*max(cand(:,3)));
    [~, ie] = max(cand(eleg, 2)); par = cand(eleg(ie), 1:2) + ini_v - 1;
end

% colores (legibles tambien en blanco y negro)
cNeg = [0 0 0]; cAz = [0.12 0.37 0.66]; cRo = [0.75 0.22 0.17];
cVe = [0.12 0.52 0.29]; cGr = [0.55 0.55 0.55]; cVent = [0.85 0.91 0.97];
ms = @(i) (i - 1)/fs;                        % muestra -> segundos
z = [R(k-1) - round(0.05*fs), min(N, R(k) + round(0.15*fs))];   % zoom del latido
zt = ms(z);

%% ================= FIGURA 1: QRS =================
[bq, aq] = butter(3, [5 20]/(fs/2), 'bandpass');
sq = filtfilt(bq, aq, X(:, iII)); der2 = diff(sq).^2;
integ = movmean(der2, round(0.150*fs)); umb = 0.30*max(integ);
f1 = nueva_figura(16, 14, TAM_LETRA);
ax = subplot(4,1,1); plot(t, X(:, iII), 'Color', cNeg); hold on
plot(ms(R), X(R, iII), 'v', 'Color', cRo, 'MarkerFaceColor', cRo, 'MarkerSize', 4)
Qv = r.Q(~isnan(r.Q)); plot(ms(Qv), X(Qv, iII), 'o', 'Color', cAz, 'MarkerSize', 4)
ylabel('mV'); title('a) Derivación II filtrada (FIR 501) con R (triángulos) y Q (círculos)', 'FontWeight', 'normal'); estilo(ax)
ax = subplot(4,1,2); plot(t, sq, 'Color', cNeg); ylabel('mV');
title('b) Filtro pasa-banda 5–20 Hz', 'FontWeight', 'normal'); estilo(ax)
ax = subplot(4,1,3); plot(t(1:end-1), der2, 'Color', cNeg); ylabel('mV^2');
title('c) Derivada al cuadrado', 'FontWeight', 'normal'); estilo(ax)
ax = subplot(4,1,4); plot(t(1:end-1), integ, 'Color', cNeg); hold on
yline(umb, '--', 'Color', cRo, 'LineWidth', 1);
ylabel('u.a.'); xlabel('Tiempo (s)');
title('d) Integración en ventana de 150 ms y umbral (30 % del máximo)', 'FontWeight', 'normal'); estilo(ax)
guardar(f1, fullfile(DIR_FIG, 'fig1_QRS.png'), RES_DPI);

%% ================= FIGURA 2: ventana de busqueda =================
f2 = nueva_figura(16, 7, TAM_LETRA); ax = axes(f2); hold on
yl = [min(x(z(1):z(2))) max(x(z(1):z(2)))]; yl = yl + [-0.1 0.1]*diff(yl);
patch([ms(ini_v) ms(fin_v) ms(fin_v) ms(ini_v)], yl([1 1 2 2]), cVent, 'EdgeColor', 'none');
plot(t, x, 'Color', cNeg, 'LineWidth', 1);
xline(ms(R(k-1)), ':', 'R anterior', 'Color', cGr, 'LabelVerticalAlignment', 'bottom');
xline(ms(Q), ':', 'Q', 'Color', cAz, 'LabelVerticalAlignment', 'bottom');
xline(ms(qon), '-', 'inicio QRS', 'Color', cRo, 'LabelVerticalAlignment', 'bottom');
text(ms(ini_v), yl(2), '  ventana de búsqueda', 'VerticalAlignment', 'top', 'Color', cAz);
xlim(zt); ylim(yl); xlabel('Tiempo (s)'); ylabel('mV'); estilo(ax)
guardar(f2, fullfile(DIR_FIG, 'fig2_ventana.png'), RES_DPI);

%% ================= FIGURA 3: wavelet y umbral =================
f3 = nueva_figura(16, 14, TAM_LETRA);
ax1 = subplot(3,1,1); hold on
patch([ms(ini_v) ms(fin_v) ms(fin_v) ms(ini_v)], [-1 -1 1 1]*1e3, cVent, 'EdgeColor', 'none');
plot(t, xsm, 'Color', cNeg, 'LineWidth', 1);
yl = [min(xsm(z(1):z(2))) max(xsm(z(1):z(2)))]; ylim(yl + [-0.1 0.1]*diff(yl));
ylabel('mV'); title('a) Derivación II', 'FontWeight', 'normal'); estilo(ax1)
ax2 = subplot(3,1,2); hold on
patch([ms(ini_v) ms(fin_v) ms(fin_v) ms(ini_v)], [-1 -1 1 1]*1e3, cVent, 'EdgeColor', 'none');
patch([ms(fin_v-excl) ms(fin_v) ms(fin_v) ms(fin_v-excl)], [-1 -1 1 1]*1e3, [0.8 0.8 0.8], ...
      'EdgeColor', 'none', 'FaceAlpha', 0.6);
plot(t, W, 'Color', cAz, 'LineWidth', 1.1);
plot(ms(idx([1 end])), [1 1]*th_orig, '--', 'Color', cRo, 'LineWidth', 1);
plot(ms(idx([1 end])), -[1 1]*th_orig, '--', 'Color', cRo, 'LineWidth', 1);
plot(ms(idx([1 end])), [1 1]*th_corr, '-', 'Color', cVe, 'LineWidth', 1.2);
plot(ms(idx([1 end])), -[1 1]*th_corr, '-', 'Color', cVe, 'LineWidth', 1.2);
if ~isempty(ext), plot(ms(idx(ext)), w(ext), 'o', 'Color', cNeg, 'MarkerSize', 4); end
if ~isempty(par), plot(ms(par), W(par), 'o', 'Color', cVe, 'MarkerFaceColor', cVe, 'MarkerSize', 6); end
yw = max(abs(w)); ylim([-1.3 1.3]*max(yw, 2*th_orig));
ylabel('W (\sigma = 20 ms)');
title('b) Escala gruesa: umbral original (discontinuo) y sin los últimos 40 ms (continuo); par elegido (relleno)', 'FontWeight', 'normal');
estilo(ax2)
ax3 = subplot(3,1,3); hold on
plot(t, Wf, 'Color', cAz, 'LineWidth', 1.1);
ywf = max(abs(Wf(idx))); ylim([-1.3 1.3]*ywf);
ylabel('W (\sigma = 8 ms)'); xlabel('Tiempo (s)');
title('c) Escala fina: pendientes máximas usadas para los límites', 'FontWeight', 'normal'); estilo(ax3)
if ~isempty(par)
    r20 = round(0.020*fs); s0 = sign(W(par(1)));
    sa = max(1, par(1)-r20):min(N, par(1)+r20); sb = max(1, par(2)-r20):min(N, par(2)+r20);
    if s0 > 0, [~, ma] = max(Wf(sa)); [~, mb] = min(Wf(sb)); else, [~, ma] = min(Wf(sa)); [~, mb] = max(Wf(sb)); end
    plot(ms([sa(ma) sb(mb)]), Wf([sa(ma) sb(mb)]), 's', 'Color', cRo, 'MarkerFaceColor', cRo, 'MarkerSize', 5);
end
linkaxes([ax1 ax2 ax3], 'x'); xlim(zt);
guardar(f3, fullfile(DIR_FIG, 'fig3_wavelet.png'), RES_DPI);

%% ================= FIGURA 4: limites en II =================
f4 = nueva_figura(16, 8, TAM_LETRA); ax = axes(f4); hold on
zp = [max(1, round(r.inicio_P(k)) - round(0.08*fs)), min(N, round(qon) + round(0.06*fs))];
plot(t, xsm, 'Color', cNeg, 'LineWidth', 1.2);
iso = r.iso(k);
plot(ms(zp), [iso iso], '--', 'Color', cGr);
pk = round(r.pico_P(k));
amp = xsm(pk) - iso;
plot(ms(zp), iso + CFG.fr_ini*amp*[1 1], ':', 'Color', cAz, 'LineWidth', 1);
plot(ms(pk), xsm(pk), '^', 'Color', cRo, 'MarkerFaceColor', cRo);
xline(ms(r.inicio_P(k)), '-', 'inicio P', 'Color', cVe, 'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');
xline(ms(r.fin_P(k)), '-', 'fin P', 'Color', cVe, 'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');
xline(ms(qon), ':', 'inicio QRS', 'Color', cRo, 'LabelVerticalAlignment', 'bottom');
text(ms(zp(1)), iso, ' línea isoeléctrica', 'VerticalAlignment', 'top', 'Color', cGr);
text(ms(zp(1)), iso + CFG.fr_ini*amp, sprintf(' %g %% de la amplitud', 100*CFG.fr_ini), ...
     'VerticalAlignment', 'bottom', 'Color', cAz);
yl = [min(xsm(zp(1):zp(2))) max(xsm(zp(1):round(qon)))]; ylim(yl + [-0.25 0.25]*diff(yl));
xlim(ms(zp)); xlabel('Tiempo (s)'); ylabel('mV'); estilo(ax)
guardar(f4, fullfile(DIR_FIG, 'fig4_limites_II.png'), RES_DPI);

%% ================= FIGURA 5: combinacion de derivaciones =================
derivs = d.deriv_marcas; nL = numel(derivs);
f5 = nueva_figura(16, 3 + 2*nL, TAM_LETRA); ax = axes(f5); hold on
zc = [max(1, round(d.inicio_P(k)) - round(0.10*fs)), min(N, round(d.qrs_on(k)) + round(0.04*fs))];
paso = 0;
for L = 1:nL
    cL = find(strcmpi(nombres, derivs{L}), 1);
    xl = quitar_linea_base(X(:, cL), fs); xl = movmean(xl, max(1, round(0.010*fs)));
    seg = xl(zc(1):zc(2)); escala = max(abs(seg)); if escala == 0, escala = 1; end
    off = -paso;
    plot(t(zc(1):zc(2)), seg/escala*0.45 + off, 'Color', cNeg, 'LineWidth', 1);
    text(ms(zc(1)), off + 0.3, ['  ' derivs{L}], 'FontWeight', 'bold');
    on = d.ON_deriv(k, L); of = d.OFF_deriv(k, L);
    if ~isnan(on), plot(ms([on on]), off + [-0.45 0.45], '-', 'Color', cAz, 'LineWidth', 1.5); end
    if ~isnan(of), plot(ms([of of]), off + [-0.45 0.45], '-', 'Color', cAz, 'LineWidth', 1.5); end
    paso = paso + 1;
end
yr = [-paso + 0.4, 0.6];
plot(ms(d.inicio_P(k))*[1 1], yr, '--', 'Color', cRo, 'LineWidth', 1.5);
plot(ms(d.fin_P(k))*[1 1], yr, '--', 'Color', cRo, 'LineWidth', 1.5);
xlim(ms(zc)); ylim(yr); set(ax, 'YTick', []); xlabel('Tiempo (s)');
title('Marcas de cada derivación (continuas) y delineación combinada final (discontinuas)', 'FontWeight', 'normal'); estilo(ax)
guardar(f5, fullfile(DIR_FIG, 'fig5_combinacion.png'), RES_DPI);

%% ================= FIGURA 6: registro completo =================
f6 = nueva_figura(16, 6, TAM_LETRA); ax = axes(f6); hold on
yl = [min(x) max(x)]; yl = yl + [-0.05 0.05]*diff(yl);
for j = 1:nb
    if isnan(d.inicio_P(j)), continue, end
    patch(ms([d.inicio_P(j) d.fin_P(j) d.fin_P(j) d.inicio_P(j)]), yl([1 1 2 2]), [1 0.85 0.6], ...
          'EdgeColor', 'none');
end
plot(t, x, 'Color', cNeg, 'LineWidth', 0.9);
xlim([0 t(end)]); ylim(yl); xlabel('Tiempo (s)'); ylabel('mV');
title(sprintf('Derivación II: onda P delineada en %d de %d latidos', sum(~isnan(d.inicio_P)), nb), ...
      'FontWeight', 'normal'); estilo(ax)
guardar(f6, fullfile(DIR_FIG, 'fig6_registro.png'), RES_DPI);

%% ================= epigrafes sugeridos =================
dur = (d.fin_P(k) - d.inicio_P(k))/fs*1000;
txt = {
 sprintf('Registro %d, latido %d. fs = %g Hz.', STUDY_ID, k, fs)
 ''
 'Figura 1. Detección del complejo QRS en la derivación II. a) Señal filtrada con el FIR de 501 coeficientes, con los picos R y las ondas Q detectados. b) Señal filtrada entre 5 y 20 Hz. c) Derivada elevada al cuadrado. d) Integración en una ventana móvil de 150 ms; los complejos se ubican en los máximos que superan el 30 % del máximo de la señal integrada.'
 ''
 'Figura 2. Ventana de búsqueda de la onda P en un latido (sombreado). Comienza después del 55 % del intervalo RR anterior (y como máximo 350 ms antes de la Q) y termina 5 ms antes del inicio del QRS.'
 ''
 'Figura 3. Transformada wavelet (derivada de gaussiana) dentro de la ventana de búsqueda. a) Derivación II. b) Escala gruesa (σ = 20 ms): la onda P genera un par de extremos de signo opuesto. Línea discontinua: umbral calculado en toda la ventana, dominado por la pendiente del QRS; línea continua: umbral calculado sin los últimos 40 ms (sombreado gris). Círculos: extremos que superan el umbral; círculos rellenos: par elegido como onda P. c) Escala fina (σ = 8 ms): los cuadrados marcan las pendientes máximas usadas para ubicar los límites.'
 ''
 sprintf('Figura 4. Delineación de la onda P en la derivación II. La línea discontinua es la línea isoeléctrica; el triángulo, el pico de la P. El inicio y el fin se ubican donde la onda, recorrida desde el pico, cae por debajo del %g %% de su amplitud.', 100*CFG.fr_ini)
 ''
 sprintf('Figura 5. Combinación de derivaciones en un latido. Líneas continuas: inicio y fin de la P detectados en cada derivación; líneas discontinuas: delineación final, obtenida combinando las derivaciones (%s), regularizando entre latidos y corrigiendo el sesgo estimado en el ajuste. Duración final: %.0f ms.', CFG.comb, dur)
 ''
 'Figura 6. Resultado de la delineación en todo el registro (derivación II). En sombreado, la onda P delineada en cada latido.'
};
fid = fopen(fullfile(DIR_FIG, 'epigrafes_figuras.txt'), 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', txt{:}); fclose(fid);
fprintf('\nFiguras y epigrafes guardados en: %s\n', DIR_FIG);


%% ================= funciones =================
function f = nueva_figura(ancho_cm, alto_cm, tam)
    f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 ancho_cm alto_cm]);
    set(f, 'DefaultAxesFontSize', tam, 'DefaultTextFontSize', tam - 1);
end

function estilo(ax)
    set(ax, 'Box', 'off', 'TickDir', 'out', 'Layer', 'top');
    grid(ax, 'on'); ax.GridAlpha = 0.15;
end

function guardar(f, archivo, dpi)
    set(f, 'PaperPositionMode', 'auto');
    print(f, archivo, '-dpng', sprintf('-r%d', dpi));
    fprintf('  %s\n', archivo);
end