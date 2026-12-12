%% DETECCION DE ONDA P SOBRE LAS TRES SEÑALES FILTRADAS
% ==========================================================
% Compara que filtrado se adapta mejor a la deteccion de la onda P.
%
%   1) Descarga el ECG del servidor (puerto 8001).
%   2) Filtra la derivacion elegida con filtrar_ecg:
%        - Butterworth
%        - FIR equiripple 301 coeficientes
%        - FIR equiripple 501 coeficientes
%   3) Sobre CADA señal filtrada:
%        - detecta QRS, R y Q   (algoritmo de detectar_QRS)
%        - detecta la onda P    (algoritmo de deteccion_onda_P2, v4)
%   4) Muestra una figura por filtro y una tabla comparativa.
%
% Requiere filtrar_ecg.m en la misma carpeta.
% Las funciones de deteccion estan incluidas al final del script.
% ==========================================================

clear; clc; close all;

%% ==========================================================
% PARAMETROS DE LA DETECCION DE P (ajustables)
% ==========================================================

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
% CARGAR ECG DESDE EL SERVIDOR
% ==========================================================

URL = 'http://localhost:8001';

study_id = input('Ingrese el Study ID: ','s');

respuesta = webread([URL '/ecg?id=' study_id]);

ecg     = double(respuesta.data);
fs      = double(respuesta.fs);
nombres = respuesta.sig_name;

fprintf('\nFs: %g Hz | Muestras: %d | Derivaciones: %d\n', ...
    fs, size(ecg,1), size(ecg,2));

fprintf('\nDerivaciones disponibles:\n');
for i = 1:length(nombres)
    fprintf('%d - %s\n', i, nombres{i});
end

canal = input('\nIngrese la derivacion: ');

if canal < 1 || canal > size(ecg,2)
    error('Numero de derivacion invalido.');
end

senal = ecg(:,canal);
senal = senal(:);

nombre_canal = nombres{canal};

tiempo = (0:length(senal)-1)'/fs;

%% ==========================================================
% FILTRADO
% ==========================================================

fprintf('\nAplicando filtros...\n');

[ecg_butterworth, ecg_fir301, ecg_fir501] = ...
    filtrar_ecg(senal, fs, '');

senales_filtradas = {
    ecg_butterworth(:)
    ecg_fir301(:)
    ecg_fir501(:)
    };

nombres_filtro = {
    'Butterworth'
    'FIR 301'
    'FIR 501'
    };

n_filtros = numel(senales_filtradas);

%% ==========================================================
% DETECCION DE QRS Y ONDA P EN CADA SEÑAL FILTRADA
% ==========================================================

nombres_motivo = {'Q invalido','ventana corta','sin extremos suficientes', ...
    'sin par de flancos valido','duracion u orden invalido', ...
    'amplitud insuficiente','polaridad incoherente (P vs flancos)', ...
    'descartado por PR/polaridad entre latidos', ...
    'sin linea isoelectrica'};

res = cell(n_filtros,1);

for f = 1:n_filtros

    fprintf('\n============================================\n');
    fprintf('FILTRO: %s\n', nombres_filtro{f});
    fprintf('============================================\n');

    res{f} = detectar_onda_P(senales_filtradas{f}, fs, p);

    r = res{f};

    fprintf('QRS detectados: %d\n', numel(r.R));
    fprintf('Amplitud mediana de R = %.4g | amp_min de P = %.4g\n', ...
        r.amp_R, r.amp_min);

    if r.n_incoherentes > 0
        fprintf('Latidos descartados por incoherencia: %d\n', ...
            r.n_incoherentes);
    end

    fprintf('\nMotivos de rechazo:\n');
    for mm = 1:numel(nombres_motivo)
        fprintf('  %d - %-45s : %d latidos\n', ...
            mm, nombres_motivo{mm}, nnz(r.motivo==mm));
    end
    fprintf('  Aceptados : %d\n', nnz(r.motivo==0));

    fprintf('\n');

    for k = 1:numel(r.Q)

        if isnan(r.inicio_P(k)), continue, end

        duracion_P = (r.fin_P(k)-r.inicio_P(k))/fs*1000;
        PR_ms      = (r.qrs_on(k)-r.inicio_P(k))/fs*1000;
        PQ_ms      = (r.qrs_on(k)-r.fin_P(k))/fs*1000;

        fprintf(['QRS %d: P inicio = %.3f s | P pico = %.3f s | ' ...
                 'P fin = %.3f s | Duracion P = %.1f ms | ' ...
                 'PR = %.1f ms | PQ = %.1f ms\n'], ...
            k, tiempo(r.inicio_P(k)), tiempo(r.pico_P(k)), ...
            tiempo(r.fin_P(k)), duracion_P, PR_ms, PQ_ms);
    end

    fprintf('\nP detectada en %d de %d latidos.\n', ...
        nnz(~isnan(r.inicio_P)), numel(r.Q));

end

%% ==========================================================
% UNA FIGURA POR FILTRO
% ==========================================================

for f = 1:n_filtros

    r = res{f};
    x = r.x;

    acept = find(~isnan(r.inicio_P));

    figure('Name', ['Onda P - ' nombres_filtro{f} ' - ECG ' study_id], ...
           'NumberTitle','off', 'Color','white');

    % ------------------------------------------------------
    % Señal completa con las P detectadas
    % ------------------------------------------------------

    subplot(2,1,1);

    h_ecg = plot(tiempo, x, 'k', 'LineWidth', 0.8);
    hold on;

    h_R = plot(tiempo(r.R), x(r.R), 'rv', ...
        'MarkerFaceColor','r', 'MarkerSize',5);

    h_P = gobjects(0);
    h_ini = gobjects(0);
    h_pico = gobjects(0);
    h_fin = gobjects(0);

    for k = acept(:)'

        seg = r.inicio_P(k):r.fin_P(k);

        h_P = plot(tiempo(seg), x(seg), 'm', 'LineWidth', 2);

        h_ini = plot(tiempo(r.inicio_P(k)), x(r.inicio_P(k)), 'mo', ...
            'MarkerFaceColor','m', 'MarkerSize',5);
        h_pico = plot(tiempo(r.pico_P(k)), x(r.pico_P(k)), 'bo', ...
            'MarkerFaceColor','b', 'MarkerSize',5);
        h_fin = plot(tiempo(r.fin_P(k)), x(r.fin_P(k)), 'co', ...
            'MarkerFaceColor','c', 'MarkerSize',5);
    end

    if isempty(acept)
        legend([h_ecg h_R], {'ECG (sin linea de base)','R'}, ...
            'Location','best');
    else
        legend([h_ecg h_R h_P h_ini h_pico h_fin], ...
            {'ECG (sin linea de base)','R','Onda P', ...
             'Inicio P','Pico P','Fin P'}, 'Location','best');
    end

    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');
    title(sprintf('%s - ECG %s - %s | P detectada en %d de %d latidos', ...
        nombres_filtro{f}, study_id, nombre_canal, ...
        numel(acept), numel(r.Q)));
    grid on; hold off;

    % ------------------------------------------------------
    % Ampliacion del primer latido con P detectada
    % ------------------------------------------------------

    subplot(2,1,2);

    if isempty(acept)

        text(0.5, 0.5, 'No se detecto onda P en ningun latido', ...
            'HorizontalAlignment','center', 'Units','normalized');
        axis off;

    else

        k = acept(1);
        Q = r.Q(k);

        ini_g = max(1, Q - round(0.400*fs));
        fin_g = min(numel(x), Q + round(0.150*fs));

        plot(tiempo(ini_g:fin_g), x(ini_g:fin_g), 'k', 'LineWidth',1.2);
        hold on;

        plot([tiempo(r.fin_P(k)) tiempo(r.qrs_on(k))], ...
             [r.iso(k) r.iso(k)], 'b', 'LineWidth',2.5);

        plot(tiempo(r.inicio_P(k)), x(r.inicio_P(k)), 'mo', ...
            'MarkerFaceColor','m','MarkerSize',7);
        plot(tiempo(r.pico_P(k)),   x(r.pico_P(k)),   'bo', ...
            'MarkerFaceColor','b','MarkerSize',7);
        plot(tiempo(r.fin_P(k)),    x(r.fin_P(k)),    'co', ...
            'MarkerFaceColor','c','MarkerSize',7);
        plot(tiempo(r.qrs_on(k)),   x(r.qrs_on(k)),   'ks', ...
            'MarkerFaceColor','y','MarkerSize',7);
        plot(tiempo(Q),             x(Q),             'go', ...
            'MarkerFaceColor','g','MarkerSize',7);

        xline(tiempo(r.inicio_P(k)),'m--');
        xline(tiempo(r.fin_P(k)),'c--');

        legend('ECG (sin linea de base)','Segmento PQ / linea iso', ...
            'Inicio P','Pico P','Fin P','Inicio QRS','Q', ...
            'Location','best');

        xlabel('Tiempo (s)');
        ylabel('Amplitud (mV)');
        title(sprintf('Latido %d - Duracion P = %.1f ms', ...
            k, (r.fin_P(k)-r.inicio_P(k))/fs*1000));
        grid on; hold off;

    end

end

%% ==========================================================
% TABLA COMPARATIVA
% ==========================================================
% Un filtro se adapta mejor a la deteccion si:
%   - detecta P en mas latidos
%   - la duracion y el PR varian poco entre latidos
%     (la P real de un mismo registro es muy estable)

Latidos        = zeros(n_filtros,1);
P_detectadas   = zeros(n_filtros,1);
Porcentaje     = zeros(n_filtros,1);
DurP_media_ms  = nan(n_filtros,1);
DurP_DE_ms     = nan(n_filtros,1);
PR_medio_ms    = nan(n_filtros,1);
PR_DE_ms       = nan(n_filtros,1);
AmpP_media_mV  = nan(n_filtros,1);

for f = 1:n_filtros

    r = res{f};
    ok = ~isnan(r.inicio_P);

    Latidos(f)      = numel(r.Q);
    P_detectadas(f) = nnz(ok);

    if Latidos(f) > 0
        Porcentaje(f) = 100 * P_detectadas(f) / Latidos(f);
    end

    if any(ok)

        dur = (r.fin_P(ok) - r.inicio_P(ok)) / fs * 1000;
        pr  = (r.qrs_on(ok) - r.inicio_P(ok)) / fs * 1000;
        amp = r.x(r.pico_P(ok)) - r.iso(ok);

        DurP_media_ms(f) = mean(dur);
        DurP_DE_ms(f)    = std(dur);
        PR_medio_ms(f)   = mean(pr);
        PR_DE_ms(f)      = std(pr);
        AmpP_media_mV(f) = mean(amp);

    end

end

comparacion = table(nombres_filtro, Latidos, P_detectadas, Porcentaje, ...
    DurP_media_ms, DurP_DE_ms, PR_medio_ms, PR_DE_ms, AmpP_media_mV, ...
    'VariableNames', {'Filtro','Latidos','P_detectadas','Porcentaje', ...
    'DurP_media_ms','DurP_DE_ms','PR_medio_ms','PR_DE_ms','AmpP_media_mV'});

fprintf('\n============================================\n');
fprintf('COMPARACION DE FILTROS - ECG %s - %s\n', study_id, nombre_canal);
fprintf('============================================\n\n');

disp(comparacion);

fprintf(['Criterio: mas P detectadas y menor desvio (DE) de duracion ' ...
         'y PR indican una deteccion mas estable.\n']);


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function r = detectar_onda_P(senal, fs, p)
% Deteccion de onda P (version 4, dos escalas + metodo de la tangente)
% sobre una señal ya filtrada. Devuelve una estructura con todos los
% puntos detectados, en indices de muestra.

    senal = double(senal(:));

    % ---------------- QRS, R y Q ----------------
    [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs);

    ubicaciones_R = round(ubicaciones_R(:));
    ubicaciones_Q = round(ubicaciones_Q(:));

    % ---------------- Preproceso y wavelets ----------------
    x   = quitar_linea_base(senal,fs);
    N   = length(x);
    xsm = movmean(x, max(1,round(0.010*fs)));

    W         = wavelet_gauss1(x,fs,p.sigma_ms/1000);
    [Wf,sgf]  = wavelet_gauss1(x,fs,p.sigma_fino_ms/1000);

    Rval    = ubicaciones_R(~isnan(ubicaciones_R));
    amp_R   = median(abs(x(Rval)));
    amp_min = p.amp_min_rel*amp_R;

    % ---------------- Deteccion de P en cada latido ----------------
    n       = length(ubicaciones_Q);
    persist = max(2,round(p.persist_ms/1000*fs));

    inicio_P  = nan(n,1);
    pico_P    = nan(n,1);
    fin_P     = nan(n,1);
    iso_k     = nan(n,1);
    qrs_on_k  = nan(n,1);
    polaridad = nan(n,1);
    motivo    = zeros(n,1);

    for k = 1:n

        Q = ubicaciones_Q(k);
        if isnan(Q), motivo(k)=1; continue, end

        % Inicio del QRS (escala fina)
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

        % Ventana de busqueda
        ini_v = max(1, Q - round(p.ventana_max*fs));

        if k > 1 && ~isnan(ubicaciones_R(k-1))
            RR    = Q - ubicaciones_R(k-1);
            ini_v = max(ini_v, ubicaciones_R(k-1) + round(0.55*RR));
        end

        fin_v = qrs_on - round(p.margen_qrs*fs);

        if fin_v - ini_v < round(0.12*fs), motivo(k)=2; continue, end

        idx = ini_v:fin_v;
        xs  = xsm(idx);
        w   = W(idx);
        L   = numel(idx);

        % Extremos de la wavelet gruesa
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

        s = sign(w(ia));      % +1: P positiva, -1: P negativa

        % Limites EXTERNOS (escala gruesa)
        jj = salida_umbral(s*w(ia:-1:1), p.frac_borde*abs(w(ia)), persist);
        ini_cg = ini_v + (ia - jj + 1) - 1;

        jj = salida_umbral(-s*w(ib:end), p.frac_borde*abs(w(ib)), persist);
        fin_cg = ini_v + (ib + jj - 1) - 1;

        % Linea isoelectrica preliminar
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

        % Refinar flancos en escala fina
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

        % Metodo de la tangente
        ini_t = fa + (iso - xsm(fa))/pend_a;
        fin_t = fb + (iso - xsm(fb))/pend_b;

        if ~isfinite(ini_t), ini_t = ini_cg; end
        if ~isfinite(fin_t), fin_t = fin_cg; end

        ini_t = min(max(ini_t, ini_cg), fa);
        fin_t = max(min(fin_t, fin_cg), fb);

        ini_g = round(ini_t + p.mezcla_borde*(ini_cg - ini_t));
        fin_g = round(fin_t + p.mezcla_borde*(fin_cg - fin_t));

        fin_g = min(fin_g, qrs_on - 1);

        % Duracion plausible
        dur = (fin_g - ini_g)/fs;
        if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end

        % Linea isoelectrica final (segmento PQ real)
        pq_a = fin_g + g3;
        pq_b = qrs_on - g3;

        if pq_b - pq_a >= round(0.008*fs)
            iso_final = median(xsm(pq_a:pq_b));
        else
            iso_final = iso;
        end

        % Pico de P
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

        % Guardar
        inicio_P(k)  = ini_g;
        pico_P(k)    = pico_g;
        fin_P(k)     = fin_g;
        iso_k(k)     = iso_final;
        polaridad(k) = s;

    end

    % ---------------- Validacion entre latidos ----------------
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

    % ---------------- Salida ----------------
    r.x              = x;
    r.W              = W;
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

end


function [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs)
% Mismo algoritmo que detectar_QRS (modo sin graficas):
% pasa-banda 5-20 Hz, derivada, cuadrado, integracion de 150 ms,
% R = maximo positivo cercano, Q = minimo previo mas cercano a R.

    senal = double(senal(:));

    % Preprocesamiento para resaltar el QRS
    [b, a] = butter(3, [5 20]/(fs/2), 'bandpass');
    senal_qrs = filtfilt(b, a, senal);

    derivada        = diff(senal_qrs);
    senal_cuadrada  = derivada .^ 2;
    senal_integrada = movmean(senal_cuadrada, round(0.150 * fs));

    % Candidatos QRS
    distancia_minima = round(0.250 * fs);
    umbral = 0.30 * max(senal_integrada);

    [~, ubicaciones_qrs] = findpeaks( ...
        senal_integrada, ...
        'MinPeakHeight', umbral, ...
        'MinPeakDistance', distancia_minima);

    % Ubicacion del R
    ubicaciones_R = zeros(size(ubicaciones_qrs));
    ventana_R = round(0.100 * fs);

    for k = 1:length(ubicaciones_qrs)

        inicio = max(1, ubicaciones_qrs(k) - ventana_R);
        fin    = min(length(senal), ubicaciones_qrs(k) + ventana_R);

        [~, posicion] = max(senal(inicio:fin));

        ubicaciones_R(k) = inicio + posicion - 1;
    end

    ubicaciones_R = unique(ubicaciones_R);

    % Onda Q a partir de cada R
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

        linea_base = median(segmento_Q);

        [~, loc_minimos] = findpeaks( ...
            -segmento_suave, ...
            'MinPeakDistance', round(0.012 * fs));

        if isempty(loc_minimos), continue, end

        loc_minimos = loc_minimos + inicio_Q - 1;

        distancia_R = R - loc_minimos;

        candidatos = loc_minimos( ...
            distancia_R >= distancia_minima_Q & ...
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