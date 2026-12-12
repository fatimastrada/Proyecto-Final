%% DETECCION DE ONDA P SOBRE LAS TRES SEÑALES FILTRADAS - VARIOS REGISTROS
% ==========================================================
% Version por lotes de deteccion_P_filtros.
%
% Para cada Study ID:
%   1) Descarga el ECG (puerto 8001) y toma la derivacion II.
%   2) Filtra con filtrar_ecg (Butterworth, FIR 301, FIR 501).
%   3) Detecta QRS y onda P latido a latido en cada señal filtrada.
%   4) Mide la fluctuacion previa a la P (RMS del segmento TP).
%   5) Detecta la P sobre el latido promedio.
%   6) Compara con la referencia del equipo (machine_measurements).
%
% Al final:
%   - tabla con una fila por registro y filtro (se guarda en CSV)
%   - tabla resumen por filtro (promedios sobre todos los registros)
%   - figura resumen
%
% Requiere filtrar_ecg.m en la misma carpeta.
% ==========================================================

clear; clc; close all;

%% ==========================================================
% CONFIGURACION
% ==========================================================

URL = 'http://localhost:8001';

MACHINE_FILE = ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';

DERIVACION = 'II';                 % misma derivacion en todos los registros

ARCHIVO_SALIDA = 'comparacion_filtros_ondaP.csv';

% Lista por defecto (se usa si no se ingresa ninguna)
ids_defecto = {'40000680','40001657','40226728','40038055', ...
               '40002465','40002558','40006775'};

%% ==========================================================
% PARAMETROS DE LA DETECCION DE P (iguales a deteccion_P_filtros)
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
% STUDY IDs
% ==========================================================

entrada = input(['Ingrese los Study ID separados por coma o espacio\n' ...
                 '(Enter = lista por defecto): '], 's');

study_ids = regexp(entrada, '\d+', 'match');

if isempty(study_ids)
    study_ids = ids_defecto;
end

study_ids = unique(study_ids, 'stable');

fprintf('\nSe procesaran %d registros.\n', numel(study_ids));

%% ==========================================================
% LEER MACHINE MEASUREMENTS (una sola vez)
% ==========================================================

fprintf('Leyendo machine_measurements...\n');

mm = table();

try
    opts = detectImportOptions(MACHINE_FILE);
    opts.SelectedVariableNames = intersect( ...
        {'study_id','p_onset','p_end','qrs_onset'}, ...
        opts.VariableNames, 'stable');
    mm = readtable(MACHINE_FILE, opts);
    mm_ids = string(mm.study_id);
catch ME
    fprintf('No se pudo leer machine_measurements: %s\n', ME.message);
    mm_ids = strings(0,1);
end

%% ==========================================================
% PROCESAR CADA REGISTRO
% ==========================================================

nombres_filtro = {'Butterworth'; 'FIR 301'; 'FIR 501'};
n_filtros = numel(nombres_filtro);

filas = {};       % cada fila: celda con los valores de una fila de la tabla
fallidos = {};

for i_id = 1:numel(study_ids)

    study_id = study_ids{i_id};

    fprintf('\n============================================\n');
    fprintf('REGISTRO %d de %d - Study ID %s\n', i_id, numel(study_ids), study_id);
    fprintf('============================================\n');

    try

        % ---------------- Descargar ECG ----------------
        respuesta = webread([URL '/ecg?id=' study_id]);

        ecg     = double(respuesta.data);
        fs      = double(respuesta.fs);
        nombres = respuesta.sig_name;

        canal = find(strcmpi(strtrim(string(nombres)), DERIVACION), 1);

        if isempty(canal)
            error('No se encontro la derivacion %s.', DERIVACION);
        end

        senal = ecg(:,canal);
        senal = senal(:);

        % ---------------- Filtrar ----------------
        [ecg_butterworth, ecg_fir301, ecg_fir501] = ...
            filtrar_ecg(senal, fs, '');

        senales_filtradas = {ecg_butterworth(:); ecg_fir301(:); ecg_fir501(:)};

        % ---------------- Deteccion latido a latido ----------------
        res = cell(n_filtros,1);
        for f = 1:n_filtros
            res{f} = detectar_onda_P(senales_filtradas{f}, fs, p);
        end

        % ---------------- Fluctuacion previa a P ----------------
        % Mismos tramos TP para todos (inicios de P del Butterworth)
        ref = res{1};
        tramos = tramos_previos_P(ref.R, ref.Q, ref.inicio_P, fs, numel(senal));

        ruido_orig = NaN;
        ruido_filt = nan(n_filtros,1);

        if ~isempty(tramos)
            [~, ~, rv] = espectro_tramos(quitar_linea_base(senal, fs), tramos, fs);
            ruido_orig = 1000*rv;
            for f = 1:n_filtros
                [~, ~, rv] = espectro_tramos(res{f}.x, tramos, fs);
                ruido_filt(f) = 1000*rv;
            end
        end

        % ---------------- Referencia del equipo ----------------
        DurP_ref = NaN; PR_ref = NaN;

        fila_mm = find(mm_ids == string(study_id), 1);

        if ~isempty(fila_mm) && all(ismember({'p_onset','p_end','qrs_onset'}, ...
                mm.Properties.VariableNames))

            v = double([mm.p_onset(fila_mm) mm.p_end(fila_mm) mm.qrs_onset(fila_mm)]);
            v(v >= 29999) = NaN;           % 29999 = no medido

            DurP_ref = v(2) - v(1);
            PR_ref   = v(3) - v(1);
        end

        fprintf('Equipo: Duracion P = %.1f ms | PR = %.1f ms\n', DurP_ref, PR_ref);

        % ---------------- Metricas por filtro ----------------
        for f = 1:n_filtros

            r  = res{f};
            ok = ~isnan(r.inicio_P);

            n_lat = numel(r.Q);
            n_P   = nnz(ok);

            DurP_m = NaN; DurP_de = NaN; PR_m = NaN; PR_de = NaN;

            if n_P > 0
                dur = (r.fin_P(ok) - r.inicio_P(ok))/fs*1000;
                pr  = (r.qrs_on(ok) - r.inicio_P(ok))/fs*1000;
                DurP_m = mean(dur); DurP_de = std(dur);
                PR_m   = mean(pr);  PR_de   = std(pr);
            end

            % Latido promedio
            [DurP_prom, PR_prom, n_prom] = ...
                medir_latido_promedio(senales_filtradas{f}, r.R, fs, p);

            filas(end+1,:) = {study_id, nombres_filtro{f}, n_lat, n_P, ...
                100*n_P/max(n_lat,1), DurP_m, DurP_de, PR_m, PR_de, ...
                ruido_orig, ruido_filt(f), ...
                100*(1 - ruido_filt(f)/ruido_orig), ...
                n_prom, DurP_prom, PR_prom, ...
                DurP_ref, DurP_prom - DurP_ref, ...
                PR_ref,   PR_prom - PR_ref}; %#ok<SAGROW>

            fprintf(['  %-11s P en %2d/%2d | Dur prom = %5.1f ms (err %+5.1f) | ' ...
                     'PR prom = %5.1f ms (err %+5.1f) | ruido = %4.1f uV\n'], ...
                nombres_filtro{f}, n_P, n_lat, DurP_prom, DurP_prom - DurP_ref, ...
                PR_prom, PR_prom - PR_ref, ruido_filt(f));
        end

    catch ME

        fprintf('ERROR en %s: %s\nSe pasa al siguiente registro.\n', ...
            study_id, ME.message);
        fallidos{end+1} = study_id; %#ok<SAGROW>

    end

end

%% ==========================================================
% TABLA POR REGISTRO
% ==========================================================

if isempty(filas)
    error('No se pudo procesar ningun registro.');
end

resultados = cell2table(filas, 'VariableNames', { ...
    'Study_ID','Filtro','Latidos','P_detectadas','Porcentaje', ...
    'DurP_media_ms','DurP_DE_ms','PR_medio_ms','PR_DE_ms', ...
    'Ruido_original_uV','Ruido_preP_uV','Reduccion_ruido_pct', ...
    'Latidos_promediados','DurP_prom_ms','PR_prom_ms', ...
    'DurP_equipo_ms','Error_DurP_ms','PR_equipo_ms','Error_PR_ms'});

fprintf('\n============================================\n');
fprintf('RESULTADOS POR REGISTRO\n');
fprintf('============================================\n\n');
disp(resultados);

writetable(resultados, ARCHIVO_SALIDA);
fprintf('Resultados guardados en: %s\n', ARCHIVO_SALIDA);

if ~isempty(fallidos)
    fprintf('Registros no procesados: %s\n', strjoin(fallidos, ', '));
end

%% ==========================================================
% RESUMEN POR FILTRO
% ==========================================================
% Sesgo = error medio (signo: + sobrestima, - subestima)
% MAE   = error absoluto medio

Registros       = zeros(n_filtros,1);
Deteccion_pct   = nan(n_filtros,1);
DurP_DE_ms      = nan(n_filtros,1);
PR_DE_ms        = nan(n_filtros,1);
Ruido_preP_uV   = nan(n_filtros,1);
Reduccion_pct   = nan(n_filtros,1);
Sesgo_DurP_ms   = nan(n_filtros,1);
MAE_DurP_ms     = nan(n_filtros,1);
Sesgo_PR_ms     = nan(n_filtros,1);
MAE_PR_ms       = nan(n_filtros,1);

for f = 1:n_filtros

    idx = strcmp(resultados.Filtro, nombres_filtro{f});
    t   = resultados(idx,:);

    Registros(f)     = height(t);
    Deteccion_pct(f) = mean(t.Porcentaje, 'omitnan');
    DurP_DE_ms(f)    = mean(t.DurP_DE_ms, 'omitnan');
    PR_DE_ms(f)      = mean(t.PR_DE_ms, 'omitnan');
    Ruido_preP_uV(f) = mean(t.Ruido_preP_uV, 'omitnan');
    Reduccion_pct(f) = mean(t.Reduccion_ruido_pct, 'omitnan');
    Sesgo_DurP_ms(f) = mean(t.Error_DurP_ms, 'omitnan');
    MAE_DurP_ms(f)   = mean(abs(t.Error_DurP_ms), 'omitnan');
    Sesgo_PR_ms(f)   = mean(t.Error_PR_ms, 'omitnan');
    MAE_PR_ms(f)     = mean(abs(t.Error_PR_ms), 'omitnan');
end

resumen = table(nombres_filtro, Registros, Deteccion_pct, DurP_DE_ms, ...
    PR_DE_ms, Ruido_preP_uV, Reduccion_pct, Sesgo_DurP_ms, MAE_DurP_ms, ...
    Sesgo_PR_ms, MAE_PR_ms, 'VariableNames', {'Filtro','Registros', ...
    'Deteccion_pct','DurP_DE_ms','PR_DE_ms','Ruido_preP_uV', ...
    'Reduccion_ruido_pct','Sesgo_DurP_ms','MAE_DurP_ms', ...
    'Sesgo_PR_ms','MAE_PR_ms'});

fprintf('\n============================================\n');
fprintf('RESUMEN POR FILTRO (%d registros, derivacion %s)\n', ...
    numel(unique(resultados.Study_ID)), DERIVACION);
fprintf('============================================\n\n');
disp(resumen);

fprintf(['Mejor filtro: mayor Deteccion_pct, menor DE, menor Ruido_preP ' ...
         'y menor MAE frente al equipo.\n']);
fprintf(['Recordatorio: el equipo mide la P sobre las 12 derivaciones, ' ...
         'por lo que su duracion suele ser algo mayor que la de una sola.\n']);

writetable(resumen, strrep(ARCHIVO_SALIDA, '.csv', '_resumen.csv'));

%% ==========================================================
% FIGURA RESUMEN
% ==========================================================

figure('Name','Resumen comparacion de filtros', ...
       'NumberTitle','off', 'Color','white');

metricas = {Deteccion_pct, 'Deteccion de P (%)';
            Ruido_preP_uV, 'Fluctuacion previa a P (uV)';
            DurP_DE_ms,    'DE duracion P entre latidos (ms)';
            PR_DE_ms,      'DE PR entre latidos (ms)';
            MAE_DurP_ms,   'Error absoluto duracion P (ms)';
            MAE_PR_ms,     'Error absoluto PR (ms)'};

cat_filtros = categorical(nombres_filtro);
cat_filtros = reordercats(cat_filtros, nombres_filtro);

for m = 1:size(metricas,1)
    subplot(2,3,m);
    bar(cat_filtros, metricas{m,1});
    title(metricas{m,2});
    grid on;
end

sgtitle(sprintf('Comparacion de filtros - %d registros - derivacion %s', ...
    numel(unique(resultados.Study_ID)), DERIVACION));


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function [DurP, PR, n_lat] = medir_latido_promedio(x, R, fs, p)
% Promedia los latidos, repite el latido promedio 8 veces y aplica
% el mismo detector de P. Devuelve duracion de P y PR (ms).

    DurP = NaN; PR = NaN; n_lat = 0;

    try
        [lat, a_R, n_lat] = latido_promedio(x, R, fs);
    catch
        return
    end

    RRm = numel(lat);
    rp  = detectar_onda_P(repmat(lat, 8, 1), fs, p);

    R_esperado = a_R + 1 + 4*RRm;
    k_ok = find(~isnan(rp.inicio_P));

    if isempty(k_ok), return, end

    [~, ii] = min(abs(rp.Q(k_ok) - R_esperado));
    k = k_ok(ii);

    DurP = (rp.fin_P(k) - rp.inicio_P(k))/fs*1000;
    PR   = (rp.qrs_on(k) - rp.inicio_P(k))/fs*1000;
end


function tramos = tramos_previos_P(R, Q, inicio_P, fs, N)
% Tramos [ini fin] entre el final de la T del latido anterior y
% 10 ms antes del inicio de P. Solo latidos con P detectada.

    tramos = zeros(0,2);

    for k = 2:numel(Q)

        if isnan(inicio_P(k)), continue, end

        R_prev = R(find(R < Q(k), 1, 'last'));
        if isempty(R_prev), continue, end

        RR = Q(k) - R_prev;

        ini = R_prev + max(round(0.60*RR), round(0.40*fs));
        fin = inicio_P(k) - round(0.010*fs);

        if fin - ini >= round(0.060*fs) && ini >= 1 && fin <= N
            tramos(end+1,:) = [ini fin]; %#ok<AGROW>
        end
    end
end


function [f, P, rms_v] = espectro_tramos(x, tramos, fs)
% Espectro medio (ventana de Hann) y RMS de los tramos indicados.

    nfft = 1024;
    P = zeros(nfft/2+1,1);
    suma2 = 0; n_tot = 0;

    for k = 1:size(tramos,1)

        s = x(tramos(k,1):tramos(k,2));
        s = s(:) - mean(s);

        suma2 = suma2 + sum(s.^2);
        n_tot = n_tot + numel(s);

        w = 0.5 - 0.5*cos(2*pi*(0:numel(s)-1)'/(numel(s)-1));
        X = fft(s.*w, nfft);
        Pk = abs(X(1:nfft/2+1)).^2 / (fs*sum(w.^2));
        Pk(2:end-1) = 2*Pk(2:end-1);

        P = P + Pk;
    end

    P = P / size(tramos,1);
    f = (0:nfft/2)'*fs/nfft;
    rms_v = sqrt(suma2 / n_tot);
end


function [lat, a, n_lat] = latido_promedio(x, R, fs)
% Latido promedio de longitud igual al RR mediano, alineado por R.
% a = muestras antes del R dentro del latido.
% Se descartan latidos atipicos (correlacion < 0.9 con la mediana).
% Se quita la rampa entre los extremos para que la repeticion del
% latido sea continua (solo afecta a la señal sintetica repetida).

    x = double(x(:));
    R = R(:);

    if numel(R) < 4
        error('Se necesitan al menos 4 latidos.');
    end

    RRm = round(median(diff(R)));
    a   = round(0.5*RRm);
    b   = RRm - a - 1;

    R = R(R - a >= 1 & R + b <= numel(x));

    if numel(R) < 3
        error('Menos de 3 latidos completos.');
    end

    segs = zeros(RRm, numel(R));
    for k = 1:numel(R)
        segs(:,k) = x(R(k)-a : R(k)+b);
    end

    plantilla = median(segs, 2);

    c = zeros(1, numel(R));
    for k = 1:numel(R)
        cc = corrcoef(segs(:,k), plantilla);
        c(k) = cc(1,2);
    end

    validos = c >= 0.9;
    if nnz(validos) < 3
        validos = true(1, numel(R));
    end

    lat   = mean(segs(:,validos), 2);
    n_lat = nnz(validos);

    rampa = linspace(lat(1), lat(end), RRm)';
    lat   = lat - rampa + mean(rampa);
end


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