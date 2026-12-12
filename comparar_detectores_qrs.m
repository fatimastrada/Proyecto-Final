%% COMPARACION DE DOS DETECTORES DE QRS - SEÑALES YA FILTRADAS (FIR 501)
% ==========================================================
% Evalua, sobre los MISMOS registros con onda P de la validacion actual
% (evaluacion_FIR501_registros.csv, generado por evaluar_detectores_FIR501.m)
% y con la señal YA filtrada con el FIR de 501 coeficientes (ecg_fir501,
% derivacion II), dos detectores de QRS:
%
%   Detector 1 (actual): energia de la pendiente (tipo Pan-Tompkins
%       simplificado). Pasa-banda 5-20 Hz, derivada, cuadrado,
%       integracion en 150 ms y umbral fijo del 30 % del maximo.
%
%   Detector 2 (alternativo): wavelet (derivada de una gaussiana,
%       sigma = 8 ms), en la linea de Li et al. (1995) y Martinez et al.
%       (2004). El QRS se ubica en el cruce por cero de la wavelet entre
%       sus maximos positivo y negativo (sirve para QRS positivos y
%       negativos), con umbral adaptativo y busqueda hacia atras de
%       latidos perdidos.
%
% Ambos se evaluan latido a latido con la MISMA regla que la evaluacion
% principal (RR del equipo: intervalo < 0.6 RR = latido de mas;
% intervalo de ~k RR = k-1 latidos perdidos).
%
% Las señales se leen de:
%   Tesis\Señales_filtradas_FIR501\FA\<study_id>.mat
%   Tesis\Señales_filtradas_FIR501\ACV\<study_id>.mat
% NO se vuelve a filtrar. No necesita el servidor ni filtrar_ecg.m.
%
% Resultado por registro: evaluacion\comparacion_detectores_QRS.csv
% ==========================================================

clear; clc;

DIR_TESIS    = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES  = fullfile(DIR_TESIS, 'Señales_filtradas_FIR501');
DIR_EVAL     = fullfile(DIR_SENALES, 'evaluacion');
ARCHIVO_EVAL = fullfile(DIR_EVAL, 'evaluacion_FIR501_registros.csv');
ARCHIVO_SAL  = fullfile(DIR_EVAL, 'comparacion_detectores_QRS.csv');
DERIVACION   = 'II';
GRUPOS       = {'FA', 'ACV'};
z            = 1.96;

% ---------------- Registros: los mismos con P de la validacion ----------------
if ~isfile(ARCHIVO_EVAL)
    error(['No se encontro %s. Correr antes evaluar_detectores_FIR501.m ' ...
           '(genera la lista de registros de validacion).'], ARCHIVO_EVAL);
end
T = readtable(ARCHIVO_EVAL, 'VariableNamingRule', 'preserve');
T = T(logical(T.P_equipo) & ismember(string(T.Grupo), GRUPOS), :);
ids    = string(T.Study_ID);
grupos = string(T.Grupo);
RRref  = T.RR_equipo_ms;
n = numel(ids);
fprintf('Registros con P de la validacion: %d (FA %d | ACV %d)\n', n, ...
    nnz(grupos == "FA"), nnz(grupos == "ACV"));

nombres_det = {'Detector actual (energia de la pendiente)', 'Detector wavelet'};
VP = nan(n,2); FP = nan(n,2); FN = nan(n,2); tiempo = nan(n,2);
ok = false(n,1);

for k = 1:n
    try
        archivo = fullfile(DIR_SENALES, char(grupos(k)), [char(ids(k)) '.mat']);
        if ~isfile(archivo), error('no se encontro %s', archivo); end
        S  = load(archivo, 'ecg_fir501', 'fs', 'sig_name');
        fs = double(S.fs);
        c  = find(strcmpi(strtrim(string(S.sig_name)), DERIVACION), 1);
        if isempty(c), error('sin derivacion %s', DERIVACION); end
        x = double(S.ecg_fir501(:, c));                 % YA filtrada (FIR 501)
        if any(isnan(x)), error('datos faltantes (NaN) en %s', DERIVACION); end

        t0 = tic; R1 = detectar_QRS_local(x, fs);   tiempo(k,1) = toc(t0);
        t0 = tic; R2 = detectar_QRS_wavelet(x, fs); tiempo(k,2) = toc(t0);

        RRs = RRref(k)/1000*fs;
        [VP(k,1), FP(k,1), FN(k,1)] = contar_QRS(R1, RRs, numel(x));
        [VP(k,2), FP(k,2), FN(k,2)] = contar_QRS(R2, RRs, numel(x));
        ok(k) = all(~isnan([VP(k,:) FP(k,:) FN(k,:)]));
    catch ME
        fprintf('  %s (%s): %s\n', ids(k), grupos(k), ME.message);
    end
    if mod(k, 100) == 0 || k == n, fprintf('  %d/%d\n', k, n); end
end

% ---------------- Resultados por grupo ----------------
lin = repmat('=', 1, 110);
fprintf('\n%s\nCOMPARACION DE DETECTORES DE QRS - %d registros con P - FIR 501 (ya filtrada) - derivacion %s\n%s\n', ...
    lin, nnz(ok), DERIVACION, lin);

grupos_inf = [GRUPOS, {'Total'}];
S_ = nan(numel(grupos_inf), 2, 3); P_ = S_; LAT = zeros(numel(grupos_inf), 2, 3);
for g = 1:numel(grupos_inf)
    if strcmp(grupos_inf{g}, 'Total'), m = ok; else, m = ok & grupos == grupos_inf{g}; end
    fprintf('\n%s (%d registros)\n', grupos_inf{g}, nnz(m));
    fprintf('  %-42s | %-24s | %-24s | %s\n', 'Detector', 'Sensibilidad (IC 95%)', ...
        'Precision (IC 95%)', 'Latidos (perdidos / de mas) | ms por registro');
    for d = 1:2
        vp = sum(VP(m,d)); fp = sum(FP(m,d)); fn = sum(FN(m,d));
        [S_(g,d,1), S_(g,d,2), S_(g,d,3)] = wilson(vp, vp + fn, z);
        [P_(g,d,1), P_(g,d,2), P_(g,d,3)] = wilson(vp, vp + fp, z);
        LAT(g,d,:) = [vp + fn, fn, fp];
        fprintf('  %-42s | %6.2f %% (%6.2f-%6.2f) | %6.2f %% (%6.2f-%6.2f) | %d (%d / %d) | %.1f\n', ...
            nombres_det{d}, squeeze(S_(g,d,:)), squeeze(P_(g,d,:)), vp + fn, fn, fp, ...
            1000*mean(tiempo(m,d), 'omitnan'));
    end
end
fprintf(['\nControl: el detector actual deberia dar los mismos valores de QRS que\n' ...
         'evaluar_detectores_FIR501.m (es el mismo detector sobre los mismos registros).\n']);

% Registros en los que los detectores difieren
dif = ok & (FN(:,1) ~= FN(:,2) | FP(:,1) ~= FP(:,2));
fprintf('\nRegistros con resultado distinto entre detectores: %d\n', nnz(dif));
if any(dif)
    disp(table(ids(dif), grupos(dif), FN(dif,1), FP(dif,1), FN(dif,2), FP(dif,2), ...
        'VariableNames', {'Study_ID','Grupo','FN_actual','FP_actual','FN_wavelet','FP_wavelet'}));
end

writetable(table(ids, grupos, ok, RRref, VP(:,1), FP(:,1), FN(:,1), VP(:,2), FP(:,2), FN(:,2), ...
    'VariableNames', {'Study_ID','Grupo','Procesado','RR_equipo_ms','VP_actual','FP_actual','FN_actual', ...
    'VP_wavelet','FP_wavelet','FN_wavelet'}), ARCHIVO_SAL);
fprintf('Detalle por registro: %s\n', ARCHIVO_SAL);

% ---------------- Texto para la tesis (total) ----------------
gT = numel(grupos_inf);
fprintf('\n%s\nTEXTO PARA LA TESIS\n%s\n', lin, lin);
fprintf(['Sobre los mismos %d registros de validacion con onda P (%d de FA y %d de ACV; señal ' ...
         'filtrada con el FIR de 501 coeficientes, derivacion %s), el detector actual obtuvo una ' ...
         'sensibilidad de %.2f %% (IC 95 %%: %.2f-%.2f %%) y una precision de %.2f %% (IC 95 %%: ' ...
         '%.2f-%.2f %%), y el detector basado en wavelet una sensibilidad de %.2f %% (IC 95 %%: ' ...
         '%.2f-%.2f %%) y una precision de %.2f %% (IC 95 %%: %.2f-%.2f %%), sobre %d latidos.\n'], ...
    nnz(ok), nnz(ok & grupos == "FA"), nnz(ok & grupos == "ACV"), DERIVACION, ...
    squeeze(S_(gT,1,:)), squeeze(P_(gT,1,:)), squeeze(S_(gT,2,:)), squeeze(P_(gT,2,:)), LAT(gT,1,1));


%% ================= FIGURAS PARA EL INFORME =================
% (agregado) Figura 1: ejemplo de los dos detectores sobre un registro.
%            Figura 2: sensibilidad y precision con IC 95 % por grupo.
%            Figura 3: latidos perdidos y de mas por grupo.
% Se guardan en PNG (600 ppi) y PDF vectorial en evaluacion\figuras_QRS.
% Se pregunta que registro graficar (Enter = el de mayor diferencia entre detectores).
% Puede ser cualquier registro de FA o ACV, este o no entre los evaluados.
REG_EJEMPLO = string(strtrim(input('\nStudy_ID para la figura de ejemplo (Enter = automatico): ', 's')));
REG_EJEMPLO = erase(REG_EJEMPLO, "s");
ids_n = erase(strtrim(string(ids)), "s");                % ids sin la "s" inicial, para comparar

DIR_FIG = fullfile(DIR_EVAL, 'figuras_QRS');
if ~isfolder(DIR_FIG), mkdir(DIR_FIG); end
col = [0.00 0.45 0.74; 0.85 0.33 0.10];                 % actual (azul), wavelet (naranja)
nom_corto = {'Energía de la pendiente (actual)', 'Wavelet'};

% ---------------- Figura 1: ejemplo de un registro ----------------
reg_id = ""; reg_gr = ""; rr_ej = NaN; evaluado = false;
if strlength(REG_EJEMPLO) > 0
    ke = find(ids_n == REG_EJEMPLO, 1);
    if ~isempty(ke)                                      % esta en la lista de validacion
        reg_id = ids_n(ke); reg_gr = grupos(ke); rr_ej = RRref(ke); evaluado = ok(ke);
    else                                                 % se busca en las carpetas de señales
        for g = 1:numel(GRUPOS)
            if isfile(fullfile(DIR_SENALES, GRUPOS{g}, [char(REG_EJEMPLO) '.mat']))
                reg_id = REG_EJEMPLO; reg_gr = string(GRUPOS{g}); break
            end
        end
        if strlength(reg_id) == 0
            fprintf('No se encontro %s.mat en %s (FA ni ACV); se usa el automatico.\n', REG_EJEMPLO, DIR_SENALES);
        else
            fprintf('El registro %s no esta entre los evaluados: se grafica igual.\n', reg_id);
            try                                          % RR del equipo, para contar perdidos / de mas
                MM = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
                o_ = detectImportOptions(MM);
                o_.SelectedVariableNames = {'study_id', 'rr_interval'};
                o_ = setvartype(o_, 'rr_interval', 'double');
                mm_ = readtable(MM, o_);
                km = find(erase(strtrim(string(mm_.study_id)), "s") == reg_id, 1);
                if ~isempty(km) && mm_.rr_interval(km) > 0 && mm_.rr_interval(km) < 29999
                    rr_ej = mm_.rr_interval(km);
                end
            catch
            end
        end
    end
end
if strlength(reg_id) == 0                                % automatico
    cand_ej = find(dif); if isempty(cand_ej), cand_ej = find(ok); end
    dife = abs(FP(cand_ej,2) - FP(cand_ej,1)) + abs(FN(cand_ej,2) - FN(cand_ej,1));
    [~, j] = max(dife); ke = cand_ej(j);
    reg_id = ids_n(ke); reg_gr = grupos(ke); rr_ej = RRref(ke); evaluado = true;
end

try
    Se  = load(fullfile(DIR_SENALES, char(reg_gr), [char(reg_id) '.mat']), 'ecg_fir501', 'fs', 'sig_name');
    fse = double(Se.fs);
    ce  = find(strcmpi(strtrim(string(Se.sig_name)), DERIVACION), 1);
    if isempty(ce), error('el registro no tiene derivacion %s', DERIVACION); end
    xe  = double(Se.ecg_fir501(:, ce));
    xe(isnan(xe)) = 0;                                   % solo para poder graficar
    te  = (0:numel(xe)-1)' / fse;
    Re  = {detectar_QRS_local(xe, fse), detectar_QRS_wavelet(xe, fse)};
    tolm = round(0.100*fse);                              % misma deteccion si estan a <= 100 ms

    fig1 = figure('Name', 'Ejemplo detectores de QRS', 'Color', 'w', ...
        'Units', 'centimeters', 'Position', [2 2 18 11]);
    ax = gobjects(2,1);
    for d = 1:2
        ax(d) = subplot(2,1,d);
        Rd = round(Re{d}(:)); Ro = round(Re{3-d}(:));
        solo = arrayfun(@(r) isempty(Ro) || min(abs(Ro - r)) > tolm, Rd);
        plot(te, xe, 'Color', [0.35 0.35 0.35], 'LineWidth', 0.8, 'DisplayName', 'ECG (II, FIR 501)'); hold on;
        plot(te(Rd(~solo)), xe(Rd(~solo)), 'v', 'Color', col(d,:), 'MarkerFaceColor', col(d,:), ...
            'MarkerSize', 6, 'DisplayName', 'QRS detectado por ambos');
        if any(solo)
            plot(te(Rd(solo)), xe(Rd(solo)), 'o', 'Color', [0.80 0 0], 'MarkerSize', 10, ...
                'LineWidth', 1.5, 'DisplayName', 'Detectado solo por este detector');
        end
        hold off; grid on; box on;
        xlim([te(1) te(end)]); ylabel('Amplitud (mV)');
        if ~isnan(rr_ej)                                 % misma regla de conteo que la evaluacion
            [~, fp_d, fn_d] = contar_QRS(Rd, rr_ej/1000*fse, numel(xe));
            title(sprintf('%s: %d detecciones (%d latidos perdidos, %d de más)', ...
                nom_corto{d}, numel(Rd), fn_d, fp_d));
        else
            title(sprintf('%s: %d detecciones', nom_corto{d}, numel(Rd)));
        end
        legend('Location', 'southoutside', 'Orientation', 'horizontal');
        set(gca, 'FontSize', 10);
    end
    xlabel(ax(2), 'Tiempo (s)');
    linkaxes(ax, 'x');
    if ~isnan(rr_ej)
        sgtitle(sprintf('Registro %s (%s) - derivación %s - RR del equipo: %.0f ms', ...
            reg_id, reg_gr, DERIVACION, rr_ej));
    else
        sgtitle(sprintf('Registro %s (%s) - derivación %s', reg_id, reg_gr, DERIVACION));
    end
    drawnow;
    guardar_figura(fig1, fullfile(DIR_FIG, ['ejemplo_QRS_' char(reg_id)]));
    fprintf('Figura 1: registro %s (%s)%s\n', reg_id, reg_gr, ...
        ternario_txt(evaluado, '', ' - no evaluado'));
catch ME
    fprintf('No se pudo hacer la figura 1: %s\n', ME.message);
end

% ---------------- Figura 2: sensibilidad y precision con IC 95 % ----------------
ng  = numel(grupos_inf); off = [-0.12 0.12];
try
fig2 = figure('Name', 'Metricas detectores de QRS', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 2 18 8]);
metr = {S_, P_}; tit = {'Sensibilidad', 'Precisión'};
for m_ = 1:2
    subplot(1,2,m_); hold on;
    M = metr{m_}; h = gobjects(2,1);
    for d = 1:2
        v = M(:,d,1); lo = M(:,d,2); hi = M(:,d,3);
        h(d) = errorbar((1:ng)' + off(d), v, v - lo, hi - v, 'o', 'Color', col(d,:), ...
            'MarkerFaceColor', col(d,:), 'LineWidth', 1.4, 'MarkerSize', 6, 'CapSize', 8);
        for g = 1:ng
            if d == 1, ha = 'right'; dx = -0.06; else, ha = 'left'; dx = 0.06; end
            text(g + off(d) + dx, v(g), sprintf('%.2f', v(g)), 'HorizontalAlignment', ha, ...
                'FontSize', 8, 'Color', col(d,:));
        end
    end
    hold off; grid on; box on;
    set(gca, 'XTick', 1:ng, 'XTickLabel', grupos_inf, 'FontSize', 10);
    xlim([0.5 ng + 0.5]);
    lo_all = M(:,:,2); ylim([floor(min(lo_all(:))) - 1, 100.8]);
    ylabel([tit{m_} ' (%)']); title(tit{m_});
    if m_ == 1, legend(h, nom_corto, 'Location', 'southwest'); end
end
sgtitle('Detectores de QRS: sensibilidad y precisión latido a latido (IC 95 %)');
drawnow;
guardar_figura(fig2, fullfile(DIR_FIG, 'metricas_QRS'));
catch ME
    fprintf('No se pudo hacer la figura 2: %s\n', ME.message);
end

% ---------------- Figura 3: latidos perdidos y de mas ----------------
try
fig3 = figure('Name', 'Errores detectores de QRS', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 2 18 8]);
tit3 = {'Latidos perdidos (FN)', 'Latidos de más (FP)'};
for m_ = 1:2
    subplot(1,2,m_);
    Y = squeeze(LAT(:,:,m_ + 1));                       % grupos x detectores
    b = bar(Y, 'grouped');
    for d = 1:2
        b(d).FaceColor = col(d,:); b(d).EdgeColor = 'none';
        xb = (1:size(Y,1)) + b(d).XOffset;              % centro de cada barra
        text(xb, Y(:,d)', string(Y(:,d))', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
    end
    grid on; box on;
    set(gca, 'XTick', 1:ng, 'XTickLabel', grupos_inf, 'FontSize', 10);
    ylim([0, max(Y(:))*1.15 + 1]);
    ylabel('Cantidad de latidos'); title(tit3{m_});
    if m_ == 1, legend(nom_corto, 'Location', 'northwest'); end
end
sgtitle('Detectores de QRS: errores de detección por grupo');
drawnow;
guardar_figura(fig3, fullfile(DIR_FIG, 'errores_QRS'));
catch ME
    fprintf('No se pudo hacer la figura 3: %s\n', ME.message);
end

fprintf('\nFiguras guardadas en: %s\n', DIR_FIG);


%% ================= funciones =================
function s = ternario_txt(c, a, b)
    if c, s = a; else, s = b; end
end


function guardar_figura(fig, base)
% Guarda la figura recortada en PNG (600 ppi) y PDF vectorial.
% Si la version de MATLAB no tiene exportgraphics (anterior a R2020a), usa print.
    try
        exportgraphics(fig, [base '.png'], 'Resolution', 600);
        exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    catch
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, [base '.png'], '-dpng', '-r600');
        print(fig, [base '.pdf'], '-dpdf', '-bestfit');
    end
end


function [TP, FPq, FNq] = contar_QRS(R, RRs, N)
% Misma regla que la evaluacion principal.
    R = sort(R(:));
    if numel(R) < 2 || ~isfinite(RRs), TP = NaN; FPq = NaN; FNq = NaN; return, end
    dRR = diff(R);
    FPq = nnz(dRR < 0.6*RRs);
    FNq = sum(max(0, round(dRR/RRs) - 1)) ...
        + max(0, floor((R(1) - 1)/RRs - 0.5)) + max(0, floor((N - R(end))/RRs - 0.5));
    TP  = numel(R) - FPq;
end


function R = detectar_QRS_wavelet(senal, fs)
% Detector de QRS basado en la wavelet derivada de gaussiana.
%  1) Quita la linea de base y calcula W (sigma = 8 ms): W ~ pendiente
%     de la señal suavizada, que es grande en el QRS y chica en P y T.
%  2) Candidatos = maximos de |W| separados >= 250 ms por encima de un
%     umbral adaptativo (30 % del nivel tipico de los picos de QRS).
%  3) Busqueda hacia atras: si un intervalo RR supera 1,66 veces la
%     mediana, se busca un QRS en el hueco con la mitad del umbral.
%  4) Posicion del QRS = cruce por cero de W entre el maximo positivo y
%     el negativo mas grandes de una ventana de +-100 ms.
    x  = quitar_linea_base(double(senal(:)), fs);
    W  = wavelet_gauss1(x, fs, 0.008);
    e  = abs(W);
    N  = numel(x);
    dmin = round(0.250*fs);

    [pa, ~] = findpeaks(e, 'MinPeakDistance', dmin);
    if isempty(pa), R = []; return, end
    pa = sort(pa, 'descend');
    nivel = median(pa(1:max(1, ceil(numel(pa)/2))));   % picos de QRS tipicos
    th = 0.30*nivel;

    [~, cand] = findpeaks(e, 'MinPeakHeight', th, 'MinPeakDistance', dmin);
    cand = cand(:);

    % Busqueda hacia atras de latidos perdidos
    if numel(cand) >= 3
        RRm = median(diff(cand));
        nuevos = [];
        for i = 1:numel(cand)-1
            if cand(i+1) - cand(i) > 1.66*RRm
                a = cand(i) + dmin; b = cand(i+1) - dmin;
                if b > a
                    [pk, lc] = max(e(a:b));
                    if pk >= th/2, nuevos(end+1,1) = a + lc - 1; end %#ok<AGROW>
                end
            end
        end
        cand = sort([cand; nuevos]);
    end

    % Ubicacion fina: cruce por cero de W
    v = round(0.100*fs);
    R = zeros(size(cand));
    for i = 1:numel(cand)
        a = max(1, cand(i) - v); b = min(N, cand(i) + v);
        seg = W(a:b);
        [~, ip] = max(seg); [~, in] = min(seg);
        lo = min(ip, in); hi = max(ip, in);
        zc = find(sign(seg(lo:hi-1)) ~= sign(seg(lo+1:hi)), 1);
        if isempty(zc)
            [~, im] = max(abs(x(a:b))); R(i) = a + im - 1;
        else
            R(i) = a + lo + zc - 2;
        end
    end
    R = unique(R);
end


function [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs)
% Detector actual (copia de detectar_QRS_local del script principal):
% pasa-banda 5-20 Hz, derivada, cuadrado, integracion de 150 ms,
% R = maximo positivo cercano. (Q no se usa en esta comparacion.)
    senal = double(senal(:));
    [b, a] = butter(3, [5 20]/(fs/2), 'bandpass');
    senal_qrs = filtfilt(b, a, senal);
    senal_integrada = movmean(diff(senal_qrs).^2, round(0.150 * fs));
    umbral = 0.30 * max(senal_integrada);
    [~, ubicaciones_qrs] = findpeaks(senal_integrada, ...
        'MinPeakHeight', umbral, 'MinPeakDistance', round(0.250 * fs));
    ubicaciones_R = zeros(size(ubicaciones_qrs));
    ventana_R = round(0.100 * fs);
    for k = 1:length(ubicaciones_qrs)
        inicio = max(1, ubicaciones_qrs(k) - ventana_R);
        fin    = min(length(senal), ubicaciones_qrs(k) + ventana_R);
        [~, posicion] = max(senal(inicio:fin));
        ubicaciones_R(k) = inicio + posicion - 1;
    end
    ubicaciones_R = unique(ubicaciones_R);
    ubicaciones_Q = nan(size(ubicaciones_R));
end


function y = quitar_linea_base(x, fs)
% Filtro de mediana en dos etapas (~200 ms y ~600 ms).
    lb = movmedian(x, 2*floor(0.100*fs)+1);
    lb = movmedian(lb, 2*floor(0.300*fs)+1);
    y  = x - lb;
end


function [W, sg] = wavelet_gauss1(x, fs, sigma_s)
% Wavelet = derivada de una gaussiana (misma funcion del script principal).
    sg  = max(1.5, sigma_s*fs);
    M   = ceil(4*sg);
    t   = (-M:M)';
    g   = exp(-t.^2/(2*sg^2));
    g   = g/sum(g);
    psi = -(t/sg^2).*g;
    W   = conv(x(:), psi, 'same')*sg;
end


function [s, lo, hi] = wilson(x, n, z)
% Proporcion en % con intervalo de confianza de Wilson.
    if n == 0, s = NaN; lo = NaN; hi = NaN; return, end
    ph = x/n;
    c  = (ph + z^2/(2*n)) / (1 + z^2/n);
    h  = z*sqrt(ph*(1-ph)/n + z^2/(4*n^2)) / (1 + z^2/n);
    s = 100*ph; lo = 100*(c-h); hi = 100*(c+h);
end