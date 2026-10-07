%% DETECCION DE ONDA P - VERSION 4
% Sin Wavelet Toolbox ni Signal Processing Toolbox.
%
% Estrategia en dos escalas:
%   - Escala gruesa (sigma ~20 ms): localiza la P (flancos de subida y
%     bajada, cruce por cero = pico) y da limites EXTERNOS de la onda.
%   - Escala fina (sigma ~8 ms): refina los flancos y define inicio y
%     fin de P por el metodo de la TANGENTE (tangente en el punto de
%     maxima pendiente intersectada con la linea isoelectrica).
%
% Segmento PQ:
%   - Se detecta el INICIO DEL QRS con la escala fina.
%   - PQ = desde el fin de P hasta el inicio del QRS.
%   - Linea isoelectrica = mediana de la señal en ese segmento
%     (si es muy corto, se usa el tramo previo a la P).
%% ==========================================================

clear; clc; close all;

%% PARAMETROS (ajustables)
p.sigma_ms       = 20;     % escala gruesa (probar 15-30 ms)
p.sigma_fino_ms  = 8;      % escala fina (probar 6-12 ms)
p.ventana_max    = 0.35;   % s maximos antes de Q donde se busca P
p.margen_qrs     = 0.005;  % s antes del inicio del QRS donde termina la busqueda
p.dur_min        = 0.040;  % s duracion minima de P
p.dur_max        = 0.180;  % s duracion maxima de P
p.sep_min        = 0.025;  % s separacion minima entre los 2 flancos
p.sep_max        = 0.140;  % s separacion maxima entre los 2 flancos
p.frac_pico      = 3;      % flanco >= 3 * mediana(|W|) de la ventana
p.frac_borde     = 0.20;   % limite externo = 20 % del flanco (escala gruesa)
p.persist_ms     = 10;     % ms que debe mantenerse la condicion
p.amp_min_rel    = 0.02;   % amplitud minima de P = 2 % de la amplitud mediana de R
p.frac_qrs       = 0.12;   % inicio QRS: pendiente cae al 12 % del maximo
p.mezcla_borde   = 0;      % 0 = tangente pura ... 1 = limite externo (P mas ancha)

%% ==========================================================
% CARGAR ECG
% ==========================================================

URL = 'http://localhost:8000';

study_id = input('Ingrese el Study ID: ','s');

[ecg,fs,nombres,~] = leer_ecg_cluster(study_id);

fprintf('\nDerivaciones disponibles:\n');
for i = 1:length(nombres)
    fprintf('%d - %s\n',i,nombres{i});
end

canal = input('\nIngrese la derivacion: ');

senal  = double(ecg(:,canal));
senal  = senal(:);
tiempo = (0:length(senal)-1)'/fs;

%% ==========================================================
% DETECCION DE QRS, R Y Q
% ==========================================================

[ubicaciones_R,ubicaciones_Q] = detectar_QRS(senal,fs,false);

ubicaciones_R = round(ubicaciones_R(:));
ubicaciones_Q = round(ubicaciones_Q(:));

%% ==========================================================
% PREPROCESO Y WAVELETS
% ==========================================================

x   = quitar_linea_base(senal,fs);
N   = length(x);
xsm = movmean(x, max(1,round(0.010*fs)));

W         = wavelet_gauss1(x,fs,p.sigma_ms/1000);
[Wf,sgf]  = wavelet_gauss1(x,fs,p.sigma_fino_ms/1000);

Rval  = ubicaciones_R(~isnan(ubicaciones_R));
amp_R = median(abs(x(Rval)));
p.amp_min = p.amp_min_rel*amp_R;

fprintf('\n--- DIAGNOSTICO ---\n');
fprintf('fs = %g Hz | muestras = %d | rango señal = [%.4g, %.4g]\n', ...
    fs, N, min(senal), max(senal));
fprintf('Amplitud mediana de R = %.4g | amp_min de P = %.4g\n', amp_R, p.amp_min);

%% ==========================================================
% DETECCION DE P EN CADA LATIDO
% ==========================================================

n       = length(ubicaciones_Q);
persist = max(2,round(p.persist_ms/1000*fs));

inicio_P  = nan(n,1);
pico_P    = nan(n,1);
fin_P     = nan(n,1);
iso_k     = nan(n,1);
qrs_on_k  = nan(n,1);
polaridad = nan(n,1);

motivo  = zeros(n,1);
dbg_ini = nan(n,1); dbg_fin = nan(n,1);
dbg_ia  = nan(n,1); dbg_ib  = nan(n,1);

for k = 1:n

    Q = ubicaciones_Q(k);
    if isnan(Q), motivo(k)=1; continue, end

    % ---------------- Inicio del QRS (escala fina) ----------------
    a0 = max(1, Q - round(0.060*fs));
    a1 = min(N, Q + round(0.030*fs));

    [mq,iq] = max(abs(Wf(a0:a1)));
    iq = a0 + iq - 1;

    j = iq;
    while j > a0 && abs(Wf(j)) > p.frac_qrs*mq
        j = j - 1;
    end

    qrs_on = min(j,Q);
    qrs_on_k(k) = qrs_on;

    % ---------------- Ventana de busqueda ----------------
    ini_v = max(1, Q - round(p.ventana_max*fs));

    if k > 1 && ~isnan(ubicaciones_R(k-1))
        RR    = Q - ubicaciones_R(k-1);
        ini_v = max(ini_v, ubicaciones_R(k-1) + round(0.55*RR));
    end

    fin_v = qrs_on - round(p.margen_qrs*fs);

    if fin_v - ini_v < round(0.12*fs), motivo(k)=2; continue, end

    dbg_ini(k) = ini_v; dbg_fin(k) = fin_v;

    idx = ini_v:fin_v;
    xs  = xsm(idx);
    w   = W(idx);
    L   = numel(idx);

    % ---------------- Extremos de la wavelet gruesa ----------------
    base    = median(abs(w));
    th_pico = p.frac_pico*base;

    c   = w(2:end-1);
    pos = find(c > w(1:end-2) & c >= w(3:end) & c >  th_pico) + 1;
    neg = find(c < w(1:end-2) & c <= w(3:end) & c < -th_pico) + 1;

    ext = sort([pos(:); neg(:)]);
    if numel(ext) < 2, motivo(k)=3; continue, end

    mejor = 0; ia = NaN; ib = NaN;

    for jj = 1:numel(ext)-1

        e1 = ext(jj);
        e2 = ext(jj+1);

        if sign(w(e1)) == sign(w(e2)), continue, end

        sep = (e2-e1)/fs;
        if sep < p.sep_min || sep > p.sep_max, continue, end

        score = min(abs(w(e1)),abs(w(e2)));

        if score > mejor
            mejor = score; ia = e1; ib = e2;
        end
    end

    if isnan(ia), motivo(k)=4; continue, end

    ia_g = ini_v + ia - 1;
    ib_g = ini_v + ib - 1;
    dbg_ia(k) = ia_g; dbg_ib(k) = ib_g;

    s = sign(w(ia));      % +1: P positiva, -1: P negativa

    % ---------------- Limites EXTERNOS (escala gruesa) ----------------
    jj = salida_umbral(s*w(ia:-1:1), p.frac_borde*abs(w(ia)), persist);
    ini_cg = ini_v + (ia - jj + 1) - 1;

    jj = salida_umbral(-s*w(ib:end), p.frac_borde*abs(w(ib)), persist);
    fin_cg = ini_v + (ib + jj - 1) - 1;

    % ---------------- Linea isoelectrica preliminar ----------------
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

    % ---------------- Refinar flancos en escala fina ----------------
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

    pend_a = Wf(fa)/sgf;      % pendiente por muestra
    pend_b = Wf(fb)/sgf;

    % ---------------- Metodo de la tangente ----------------
    ini_t = fa + (iso - xsm(fa))/pend_a;
    fin_t = fb + (iso - xsm(fb))/pend_b;

    if ~isfinite(ini_t), ini_t = ini_cg; end
    if ~isfinite(fin_t), fin_t = fin_cg; end

    % La tangente debe quedar entre el limite externo y el flanco
    ini_t = min(max(ini_t, ini_cg), fa);
    fin_t = max(min(fin_t, fin_cg), fb);

    ini_g = round(ini_t + p.mezcla_borde*(ini_cg - ini_t));
    fin_g = round(fin_t + p.mezcla_borde*(fin_cg - fin_t));

    fin_g = min(fin_g, qrs_on - 1);

    % ---------------- Duracion plausible ----------------
    dur = (fin_g - ini_g)/fs;
    if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end

    % ---------------- Linea isoelectrica final (segmento PQ real) ----------------
    pq_a = fin_g + g3;
    pq_b = qrs_on - g3;

    if pq_b - pq_a >= round(0.008*fs)
        iso_final = median(xsm(pq_a:pq_b));
    else
        iso_final = iso;
    end

    % ---------------- Pico de P ----------------
    seg = w(ia:ib);
    zc  = find(seg(1:end-1).*seg(2:end) <= 0, 1, 'first');
    if isempty(zc), motivo(k)=4; continue, end
    c0 = ia + zc - 1;

    r  = round(0.015*fs);
    aa = max(1, c0-r);
    bb = min(L, c0+r);

    if s > 0
        [~,m] = max(xs(aa:bb));
    else
        [~,m] = min(xs(aa:bb));
    end
    pico_g = ini_v + (aa + m - 1) - 1;

    if pico_g <= ini_g || pico_g >= fin_g, motivo(k)=5; continue, end

    amp = xsm(pico_g) - iso_final;

    if abs(amp) < p.amp_min, motivo(k)=6; continue, end
    if sign(amp) ~= s,       motivo(k)=7; continue, end

    % ---------------- Guardar ----------------
    inicio_P(k)  = ini_g;
    pico_P(k)    = pico_g;
    fin_P(k)     = fin_g;
    iso_k(k)     = iso_final;
    polaridad(k) = s;

end

%% ==========================================================
% VALIDACION ENTRE LATIDOS
% ==========================================================

PR     = (ubicaciones_Q - pico_P)/fs;
valido = ~isnan(PR);

if nnz(valido) >= 4

    m   = median(PR(valido));
    d   = 1.4826*median(abs(PR(valido)-m));
    tol = max(0.040, 3*d);

    pol_med = sign(median(polaridad(valido)));

    malos = valido & (abs(PR-m) > tol | polaridad ~= pol_med);

    fprintf('\nLatidos descartados por incoherencia: %d de %d\n', ...
        nnz(malos), nnz(valido));

    motivo(malos)   = 8;
    inicio_P(malos) = NaN;
    pico_P(malos)   = NaN;
    fin_P(malos)    = NaN;
end

%% ==========================================================
% RESUMEN DE MOTIVOS DE RECHAZO
% ==========================================================

nombres_motivo = {'Q invalido','ventana corta','sin extremos suficientes', ...
    'sin par de flancos valido','duracion u orden invalido', ...
    'amplitud insuficiente','polaridad incoherente (P vs flancos)', ...
    'descartado por PR/polaridad entre latidos', ...
    'sin linea isoelectrica'};

fprintf('\nMotivos de rechazo:\n');
for mm = 1:numel(nombres_motivo)
    fprintf('  %d - %-45s : %d latidos\n', mm, nombres_motivo{mm}, nnz(motivo==mm));
end
fprintf('  Aceptados : %d\n', nnz(motivo==0));

%% ==========================================================
% RESULTADOS
% ==========================================================

fprintf('\n============================================\n');
fprintf('RESULTADOS DETECCION DE ONDA P\n');
fprintf('============================================\n');

for k = 1:n

    if isnan(inicio_P(k)), continue, end

    duracion_P = (fin_P(k)-inicio_P(k))/fs*1000;
    PR_ms      = (qrs_on_k(k)-inicio_P(k))/fs*1000;
    PQ_ms      = (qrs_on_k(k)-fin_P(k))/fs*1000;

    fprintf(['QRS %d: P inicio = %.3f s | P pico = %.3f s | ' ...
             'P fin = %.3f s | Duracion P = %.1f ms | ' ...
             'PR = %.1f ms | PQ = %.1f ms\n'], ...
        k, tiempo(inicio_P(k)), tiempo(pico_P(k)), tiempo(fin_P(k)), ...
        duracion_P, PR_ms, PQ_ms);
end

fprintf('\nP detectada en %d de %d latidos.\n', ...
    nnz(~isnan(inicio_P)), n);

%% ==========================================================
% FIGURA DE DIAGNOSTICO (primeros latidos, aceptados o no)
% ==========================================================

for k = 1:min(4,n)

    Q = ubicaciones_Q(k);
    if isnan(Q), continue, end

    ini_g = max(1, Q - round(0.500*fs));
    fin_g = min(N, Q + round(0.100*fs));

    figure('Name',['DIAGNOSTICO latido ' num2str(k)], ...
           'NumberTitle','off','Color','white');

    subplot(2,1,1);
    plot(tiempo(ini_g:fin_g), x(ini_g:fin_g), 'k'); hold on;
    plot(tiempo(Q), x(Q), 'go', 'MarkerFaceColor','g');
    if ~isnan(qrs_on_k(k))
        plot(tiempo(qrs_on_k(k)), x(qrs_on_k(k)), 'ks', 'MarkerFaceColor','y');
    end
    if ~isnan(dbg_ini(k))
        xline(tiempo(dbg_ini(k)),'b-');
        xline(tiempo(dbg_fin(k)),'b-');
    end
    if ~isnan(dbg_ia(k))
        plot(tiempo(dbg_ia(k)), x(dbg_ia(k)), 'r^', 'MarkerFaceColor','r');
        plot(tiempo(dbg_ib(k)), x(dbg_ib(k)), 'rv', 'MarkerFaceColor','r');
    end
    title(sprintf('Latido %d | motivo = %d (0 = aceptado) | azul = ventana | cuadro amarillo = inicio QRS', ...
        k, motivo(k)));
    ylabel('ECG sin linea de base'); grid on; hold off;

    subplot(2,1,2);
    plot(tiempo(ini_g:fin_g), W(ini_g:fin_g), 'r'); hold on;
    plot(tiempo(ini_g:fin_g), Wf(ini_g:fin_g), 'Color',[0.6 0.6 0.6]);
    yline(0,'k:');
    if ~isnan(dbg_ini(k))
        xline(tiempo(dbg_ini(k)),'b-');
        xline(tiempo(dbg_fin(k)),'b-');
    end
    legend('Wavelet gruesa','Wavelet fina');
    xlabel('Tiempo (s)'); ylabel('Wavelet'); grid on; hold off;

end

%% ==========================================================
% GRAFICAS POR LATIDO
% ==========================================================

for k = 1:n

    if isnan(inicio_P(k)), continue, end

    Q = ubicaciones_Q(k);

    ini_g = max(1, Q - round(0.400*fs));
    fin_g = min(N, Q + round(0.150*fs));

    figure('Name',['QRS ' num2str(k) ' - Onda P'], ...
           'NumberTitle','off','Color','white');

    % ----- ECG -----
    subplot(2,1,1);

    plot(tiempo(ini_g:fin_g), x(ini_g:fin_g), 'k', 'LineWidth',1.2);
    hold on;

    % Segmento PQ: fin de P -> inicio del QRS
    plot([tiempo(fin_P(k)) tiempo(qrs_on_k(k))], [iso_k(k) iso_k(k)], ...
        'b', 'LineWidth',2.5);

    plot(tiempo(inicio_P(k)), x(inicio_P(k)), 'mo', ...
        'MarkerFaceColor','m','MarkerSize',7);
    plot(tiempo(pico_P(k)),   x(pico_P(k)),   'bo', ...
        'MarkerFaceColor','b','MarkerSize',7);
    plot(tiempo(fin_P(k)),    x(fin_P(k)),    'co', ...
        'MarkerFaceColor','c','MarkerSize',7);
    plot(tiempo(qrs_on_k(k)), x(qrs_on_k(k)), 'ks', ...
        'MarkerFaceColor','y','MarkerSize',7);
    plot(tiempo(Q),           x(Q),           'go', ...
        'MarkerFaceColor','g','MarkerSize',7);

    xline(tiempo(inicio_P(k)),'m--');
    xline(tiempo(fin_P(k)),'c--');

    ylabel('Amplitud (mV)');
    title(['QRS ' num2str(k) ' - Inicio, pico y final de onda P']);
    legend('ECG (sin linea de base)','Segmento PQ / linea iso','Inicio P', ...
           'Pico P','Fin P','Inicio QRS','Q');
    grid on; hold off;

    % ----- Wavelet -----
    subplot(2,1,2);

    plot(tiempo(ini_g:fin_g), W(ini_g:fin_g), 'r', 'LineWidth',1.2);
    hold on;
    xline(tiempo(inicio_P(k)),'m--');
    xline(tiempo(pico_P(k)),'b--');
    xline(tiempo(fin_P(k)),'c--');
    yline(0,'k:');

    xlabel('Tiempo (s)');
    ylabel('Wavelet');
    grid on; hold off;

end

%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function y = quitar_linea_base(x,fs)
% Filtro de mediana en dos etapas (~200 ms y ~600 ms).
    lb = movmedian(x, 2*floor(0.100*fs)+1);
    lb = movmedian(lb, 2*floor(0.300*fs)+1);
    y  = x - lb;
end

function [W,sg] = wavelet_gauss1(x,fs,sigma_s)
% Wavelet = derivada de una gaussiana (sin desfase, longitud impar).
% W/sg = pendiente de la señal suavizada, por muestra.
    sg  = max(1.5, sigma_s*fs);
    M   = ceil(4*sg);
    t   = (-M:M)';
    g   = exp(-t.^2/(2*sg^2));
    g   = g/sum(g);
    psi = -(t/sg^2).*g;
    W   = conv(x(:), psi, 'same')*sg;
end

function idx = salida_umbral(v,th,persist)
% v esta ordenado desde el pico hacia afuera. Devuelve siempre un indice.
% 1) primera racha de 'persist' muestras con v < th
% 2) primer cruce bajo th sin persistencia
% 3) primer valle de |v|, o su minimo.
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
