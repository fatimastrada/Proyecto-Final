%% DETECCION DE QRS Y ONDA P EN 7 REGISTROS - 3 FILTROS
% ==========================================================
% Usa el MISMO detector de QRS y de onda P (y los mismos parametros)
% que prueba_d.m.
%
%   1) Pide 7 study_id.
%   2) Descarga cada ECG del servidor (puerto 8001) y filtra la señal
%      original con filtrar_ecg: Butterworth, FIR 301 y FIR 501.
%   3) Para cada filtro detecta el pico R y la onda P (inicio, pico y fin)
%      en la derivacion II y lo grafica (una figura por registro).
%   4) Presencia de P del registro: >= MIN_PCT_LATIDOS % de latidos con P
%      (en II o, si p.presencia_multi, en II / V1 / III / aVF).
%   5) Muestra solo:
%        - QRS : precision (latido a latido, estimada con el RR del equipo)
%        - P   : sensibilidad y precision (por registro, contra
%                machine_measurements)
%
% Requiere filtrar_ecg.m en el path y el servidor corriendo.
% ==========================================================

clear; clc; close all;

addpath('C:\Users\Fatim\Desktop\Facultad\Tesis\codig_tesis\Filtrado');

URL          = 'http://localhost:8001';
MACHINE_FILE = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';

N_REGISTROS     = 7;
DERIVACION      = 'II';
MIN_PCT_LATIDOS = 30;     % % de latidos con P para "P presente"
ARCHIVO_SALIDA  = 'deteccion_7_registros.csv';

%% ==========================================================
% PARAMETROS DE LA DETECCION (copiados de prueba_d.m)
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
p.frac_qrs       = 0.12;   % inicio QRS (para MEDIR el PR): pendiente cae al
                           % 20 % del maximo (elegido en la calibracion)
p.frac_qrs_ventana = 0.12; % inicio QRS para el FIN DE LA VENTANA de busqueda de
                           % la P (valor original). Separado del anterior para
                           % que medir mejor el PR no achique la ventana
p.qrs_negativo   = true;   % QRS predominantemente negativo (QS, rS): el inicio
                           % del QRS se busca con la envolvente de la pendiente
                           % (el R "positivo" esta al final del complejo)
p.mezcla_borde   = 0;      % 0 = tangente pura ... 1 = limite externo (P mas ancha)
p.usar_Q_estimada = true;  % si no hay onda Q, anclar la busqueda en el inicio
                           % del QRS estimado desde la R (antes: latido descartado)
p.umbral_modo    = 'relativo'; % umbral de los flancos de la wavelet gruesa:
                           %  'ventana'  = frac_pico * mediana(|W|) de la ventana
                           %               (version original)
                           %  'relativo' = max(frac_max * max|W| de la ventana,
                           %               frac_pico * ruido de fondo del registro)
p.frac_max       = 0.25;   % fraccion del maximo de |W| en la ventana ('relativo')
p.dist_min_ms    = 60;     % distancia minima entre el centro de la P y el inicio del QRS
p.dist_max_ms    = 250;    % distancia maxima entre el centro de la P y el inicio del QRS
p.preferir_cercano = true; % entre los pares de flancos con score >= frac_score*maximo,
                           % elegir el MAS CERCANO al QRS (evita la cola de la T)
p.frac_score     = 0.5;    % fraccion del mejor score para considerar un par
p.qrs_on_envolvente = false; % inicio del QRS con la envolvente de |W fina| alrededor
                           % de R (valido tambien para QRS negativos tipo QS/rS);
                           % false = metodo original (desde la Q)
p.borde_P        = 'umbral';   % limites de la P: 'umbral' = donde la P cae al
                           % frac_amp_borde de su amplitud respecto de la linea
                           % isoelectrica; 'tangente' = metodo original
p.frac_amp_borde = 0.15;   % fraccion de la amplitud de P para los limites
                           % (umbral 15 % elegido en la calibracion)
p.multi_deriv    = false;  % ubicar la P combinando varias derivaciones
                           % (inicio mas temprano / fin mas tardio, como el
                           % equipo). Se activa si la calibracion lo confirma
p.deriv_multi    = {'II','III','aVF','V1'}; % derivaciones a combinar (II primero)
p.presencia_multi = true; % decidir la PRESENCIA de P latido a latido en varias
                           % derivaciones: un latido tiene P si se detecta en II
                           % o en alguna de p.deriv_presencia. Activar solo
                           % despues de verificar falsos positivos (registros sin P)
p.deriv_presencia = {'II','V1','III','aVF'}; % derivaciones para la presencia
p.medicion_P    = 'mediana';            % como se mide duracion de P y PR del registro:
                           %  'promedio'           = sobre el latido promedio
                           %  'mediana'            = mediana de las mediciones
                           %                         latido a latido
                           %  'promedio_o_mediana' = latido promedio y, si falla,
                           %                         mediana latido a latido
p.multi_tol_ms   = 40;     % se descartan derivaciones cuyo inicio/fin se aparta
                           % mas de esto de la mediana (P mal detectada)
p.relajar_extremos = false; % si aun no hay 2 extremos, usar todos los extremos
                           % locales (sin umbral); amplitud, duracion y
                           % coherencia siguen filtrando. Aumenta sensibilidad,
                           % pero puede aumentar falsos positivos.

%% ==========================================================
% STUDY_ID
% ==========================================================

ids = {};
while numel(ids) < N_REGISTROS
    txt = input(sprintf('Ingrese study_id (%d de %d; puede pegar varios separados por espacio o coma): ', ...
        numel(ids)+1, N_REGISTROS), 's');
    nuevos = strsplit(strtrim(txt), {' ', ',', ';', '\t'});
    nuevos = nuevos(~cellfun(@isempty, nuevos));
    ids = [ids, nuevos]; %#ok<AGROW>
end
ids = ids(1:N_REGISTROS);

%% ==========================================================
% REFERENCIA (machine_measurements)
% ==========================================================

fprintf('\nLeyendo machine_measurements...\n');
opts = detectImportOptions(MACHINE_FILE);
opts.SelectedVariableNames = {'study_id','rr_interval','p_onset','p_end'};
opts = setvartype(opts, {'rr_interval','p_onset','p_end'}, 'double');
mm = readtable(MACHINE_FILE, opts);
for v = {'rr_interval','p_onset','p_end'}
    c = mm.(v{1}); c(c >= 29999 | c < 0) = NaN; mm.(v{1}) = c;
end
ids_mm = string(mm.study_id);

%% ==========================================================
% PROCESAR
% ==========================================================

nombres_filtro = {'Butterworth', 'FIR 301', 'FIR 501'};
colores = {[0 0.45 0.74], [0.85 0.33 0.10], [0.47 0.67 0.19]};
filas = {};

for i_r = 1:N_REGISTROS
    id = ids{i_r};
    try
        k_mm = find(ids_mm == string(id), 1);
        if isempty(k_mm), error('no esta en machine_measurements'); end
        RR_ref = mm.rr_interval(k_mm);
        P_ref  = ~isnan(mm.p_onset(k_mm)) && ~isnan(mm.p_end(k_mm));

        d   = webread([URL '/ecg?id=' id], weboptions('Timeout', 60));
        ecg = double(d.data);
        fs  = double(d.fs);
        ch  = find(strcmpi(strtrim(string(d.sig_name)), DERIVACION), 1);
        if isempty(ch), error('sin derivacion %s', DERIVACION); end

        % Derivacion II primero (+ V1, III, aVF para la presencia multiderivacion)
        chs = canales_lista(d.sig_name, ch, p.deriv_presencia);
        original = fillmissing(ecg(:, ch), 'linear');
        [b1, b2, b3] = filtrar_ecg(ecg(:, chs), fs, '');
        filtradas = {b1, b2, b3};

        t = (0:size(ecg,1)-1)'/fs;

        figure('Name', sprintf('%s', id), 'Color', 'w', 'Position', [60 60 1300 850]);
        ax = gobjects(4,1);
        ax(1) = subplot(4,1,1);
        plot(t, original, 'k'); grid on;
        title(sprintf('Study %s - derivacion %s - señal ORIGINAL | P equipo: %s', ...
            id, DERIVACION, ternario(P_ref, 'SI', 'NO')), 'Interpreter', 'none');
        ylabel('mV');

        for f = 1:3
            X  = filtradas{f};
            x  = X(:,1);
            rk = detectar_onda_P(x, fs, p);

            % Presencia de P del registro
            M = barrido_presencia(X, fs, p, p.frac_max);
            pct_II = M(1,1);
            pct_P  = ternario(p.presencia_multi, M(1,2), M(1,1));
            P_det  = pct_P >= MIN_PCT_LATIDOS;

            if P_ref && P_det,      clase = 'VP';
            elseif P_ref && ~P_det, clase = 'FN';
            elseif ~P_ref && P_det, clase = 'FP';
            else,                   clase = 'VN';
            end

            % QRS: FP = intervalo RR < 0.6 RR del equipo (QRS de mas)
            R = sort(rk.R(:));
            if numel(R) >= 2 && isfinite(RR_ref)
                FP_qrs = nnz(diff(R) < 0.6*RR_ref/1000*fs);
            else
                FP_qrs = NaN;
            end
            VP_qrs = numel(R) - FP_qrs;

            filas(end+1,:) = {id, nombres_filtro{f}, P_ref, pct_II, pct_P, P_det, ...
                clase, numel(R), VP_qrs, FP_qrs}; %#ok<SAGROW>

            % ---------------- Grafica ----------------
            ax(f+1) = subplot(4,1,f+1);
            plot(t, x, 'Color', colores{f}); hold on; grid on;
            yl = [min(x) max(x)]; yl = yl + [-0.1 0.1]*diff(yl);
            okP = find(~isnan(rk.inicio_P) & ~isnan(rk.fin_P));
            for k = okP(:)'
                patch(t([rk.inicio_P(k) rk.fin_P(k) rk.fin_P(k) rk.inicio_P(k)]), ...
                    [yl(1) yl(1) yl(2) yl(2)], [1 0.85 0.4], ...
                    'EdgeColor', 'none', 'FaceAlpha', 0.35, 'HandleVisibility', 'off');
            end
            plot(t, x, 'Color', colores{f}, 'HandleVisibility', 'off');
            h = gobjects(0);
            Rv = R(~isnan(R));
            h(end+1) = plot(t(Rv), x(Rv), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
            on = rk.inicio_P(okP); pk = rk.pico_P(okP); of = rk.fin_P(okP);
            pk = pk(~isnan(pk));
            h(end+1) = plot(t(on), x(on), 'g>', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
            h(end+1) = plot(t(pk), x(pk), 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 5);
            h(end+1) = plot(t(of), x(of), 'b<', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
            ylim(yl); ylabel('mV');
            title(sprintf(['%s | R: %d | latidos con P: %.0f %% (II) / %.0f %% (usado) | ' ...
                'P detectada: %s -> %s'], nombres_filtro{f}, numel(Rv), pct_II, pct_P, ...
                ternario(P_det, 'SI', 'NO'), clase));
            if f == 1
                legend(h, {'Pico R', 'Inicio P', 'Pico P', 'Fin P'}, ...
                    'Location', 'northeastoutside');
            end
        end
        xlabel('Tiempo (s)');
        linkaxes(ax, 'x'); xlim([0 t(end)]);

        fprintf('[%d/%d] %s procesado\n', i_r, N_REGISTROS, id);
    catch ME
        fprintf('[%d/%d] %s omitido: %s\n', i_r, N_REGISTROS, id, ME.message);
    end
end

if isempty(filas), error('No se pudo procesar ningun registro.'); end

T = cell2table(filas, 'VariableNames', {'Study_ID','Filtro','P_equipo', ...
    'Pct_latidos_P_II','Pct_latidos_P_usado','P_detectada','Clase_P', ...
    'Latidos_R','QRS_VP','QRS_FP'});
writetable(T, ARCHIVO_SALIDA);

%% ==========================================================
% RESULTADOS
% ==========================================================

fprintf('\n==================================================\n');
fprintf('RESULTADOS - %d registros - derivacion %s\n', numel(unique(T.Study_ID)), DERIVACION);
fprintf('P presente si >= %g %% de latidos con P (%s)\n', MIN_PCT_LATIDOS, ...
    ternario(p.presencia_multi, 'II / V1 / III / aVF', 'solo II'));
fprintf('==================================================\n\n');

fprintf('%-12s | %-18s | %-16s | %-16s\n', 'Filtro', 'Precision QRS', ...
    'Sensibilidad P', 'Precision P');
fprintf('%s\n', repmat('-', 1, 70));
for f = 1:3
    tf = T(strcmp(T.Filtro, nombres_filtro{f}), :);
    sinus = tf.P_equipo & ~isnan(tf.QRS_FP);
    VPq = sum(tf.QRS_VP(sinus)); FPq = sum(tf.QRS_FP(sinus));
    VP = nnz(strcmp(tf.Clase_P,'VP')); FN = nnz(strcmp(tf.Clase_P,'FN'));
    FP = nnz(strcmp(tf.Clase_P,'FP'));
    fprintf('%-12s | %6.2f %% (%d/%d) | %5.1f %% (%d/%d) | %s\n', nombres_filtro{f}, ...
        100*VPq/max(VPq+FPq,1), VPq, VPq+FPq, ...
        100*VP/max(VP+FN,1), VP, VP+FN, ...
        ternario(VP+FP > 0, sprintf('%5.1f %% (%d/%d)', 100*VP/(VP+FP), VP, VP+FP), 'sin P detectadas'));
end

n_sinP = numel(unique(T.Study_ID(~T.P_equipo)));
fprintf('\nRegistros sin P segun el equipo: %d\n', n_sinP);
if n_sinP == 0
    fprintf(['ATENCION: sin registros sin P no puede haber falsos positivos, ' ...
             'asi que la precision de P\nsale 100 %% por definicion. Para medirla ' ...
             'incluir registros sin P (por ej. FA).\n']);
end
fprintf(['Precision QRS: latido a latido en registros con P (ritmo sinusal); un ' ...
         'intervalo RR < 0.6 RR del equipo\ncuenta como QRS falso positivo.\n']);
fprintf('Detalle por registro y filtro: %s\n', ARCHIVO_SALIDA);


%% ==========================================================
% FUNCIONES LOCALES (copiadas de prueba_d.m)
% ==========================================================

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end


function canales = canales_lista(nombres, canal_principal, lista)
% Derivacion principal primero y luego las de 'lista' disponibles.
    canales = canal_principal;
    nom = strtrim(string(nombres));
    for k = 1:numel(lista)
        c = find(strcmpi(nom, lista{k}), 1);
        if ~isempty(c) && ~ismember(c, canales)
            canales(end+1) = c; %#ok<AGROW>
        end
    end
end


function M = barrido_presencia(X, fs, p, fm_list)
% Porcentaje de latidos con P para cada frac_max de fm_list:
%   M(a,1) = solo derivacion principal (X(:,1))
%   M(a,2) = multiderivacion: un latido tiene P si se detecta en la
%            principal o en alguna otra derivacion (R a menos de 100 ms)
    M = nan(numel(fm_list), 2);
    tol = round(0.100*fs);
    for a = 1:numel(fm_list)
        pa = p; pa.frac_max = fm_list(a);
        r1 = detectar_onda_P(X(:,1), fs, pa);
        n  = numel(r1.Q);
        if n == 0, continue, end
        tieneP = ~isnan(r1.inicio_P);
        M(a,1) = 100*nnz(tieneP)/n;
        for L = 2:size(X,2)
            rL = detectar_onda_P(X(:,L), fs, pa);
            RL = rL.R(~isnan(rL.inicio_P));
            if isempty(RL), continue, end
            for k = find(~tieneP)'
                if any(abs(RL - r1.R(k)) <= tol), tieneP(k) = true; end
            end
        end
        M(a,2) = 100*nnz(tieneP)/n;
    end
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

    Q_estimada = false(n,1);

    % Ruido de fondo de la wavelet gruesa: mediana de la mitad inferior
    % de |W| en todo el registro (tramos casi planos, sin QRS, T ni P)
    aW = sort(abs(W));
    ruido_W = median(aW(1:max(1,floor(numel(aW)/2))));

    for k = 1:n

        Q = ubicaciones_Q(k);

        % Latido sin onda Q: se estima el inicio del QRS hacia atras
        % desde la R con la wavelet fina y se usa como ancla.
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

        % Inicio del QRS (escala fina)
        qrs_on_vent = NaN;
        if isfield(p,'qrs_on_envolvente') && p.qrs_on_envolvente ...
                && ~isnan(ubicaciones_R(k))

            % Envolvente de la pendiente (maximo movil de 20 ms): no se
            % anula en el pico de R ni en el de S, por lo que el
            % retroceso no se detiene a mitad del complejo. Funciona
            % igual con QRS positivos o negativos (QS, rS).
            Rk = ubicaciones_R(k);
            a0 = max(1, Rk - round(0.200*fs));
            a1 = min(N, Rk + round(0.100*fs));

            env = movmax(abs(Wf(a0:a1)), max(1, round(0.020*fs)));
            [mq, iq] = max(env);

            j = iq;
            while j > 1 && env(j) > p.frac_qrs*mq
                j = j - 1;
            end

            % El maximo movil centrado adelanta el cruce en media
            % ventana: se compensa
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

            % Fin de la ventana de busqueda de la P: umbral propio,
            % independiente del usado para MEDIR el inicio del QRS
            j = iq;
            while j > a0 && abs(Wf(j)) > p.frac_qrs_ventana*mq
                j = j - 1;
            end
            qrs_on_vent = min(j,Q);
        end
        if isnan(qrs_on_vent)
            qrs_on_vent = qrs_on;
        end
        % QRS predominantemente negativo: el R elegido (maximo positivo)
        % queda al final del complejo y el inicio sale tarde. Se busca
        % el inicio con la envolvente de la pendiente y se toma el mas
        % temprano de los dos.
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

        % Ventana de busqueda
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

        % Extremos de la wavelet gruesa
        if isfield(p,'umbral_modo') && strcmpi(p.umbral_modo,'relativo')
            th_pico = max(p.frac_max*max(abs(w)), p.frac_pico*ruido_W);
        else
            th_pico = p.frac_pico*median(abs(w));
        end

        c   = w(2:end-1);
        pos = find(c > w(1:end-2) & c >= w(3:end) & c >  th_pico) + 1;
        neg = find(c < w(1:end-2) & c <= w(3:end) & c < -th_pico) + 1;

        ext = sort([pos(:); neg(:)]);

        % Ultimo recurso: todos los extremos locales, sin umbral
        if numel(ext) < 2 && isfield(p,'relajar_extremos') && p.relajar_extremos
            pos = find(c > w(1:end-2) & c >= w(3:end) & c > 0) + 1;
            neg = find(c < w(1:end-2) & c <= w(3:end) & c < 0) + 1;
            ext = sort([pos(:); neg(:)]);
        end

        if numel(ext) < 2, motivo(k)=3; continue, end

        % Pares candidatos de flancos consecutivos de signo opuesto
        cand_a = []; cand_b = []; cand_s = [];

        for jj = 1:numel(ext)-1

            e1 = ext(jj);
            e2 = ext(jj+1);

            if sign(w(e1)) == sign(w(e2)), continue, end

            sep = (e2-e1)/fs;
            if sep < p.sep_min || sep > p.sep_max, continue, end

            % Distancia del centro del par al inicio del QRS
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
            % Entre los pares con score suficiente, el mas cercano al QRS
            elegibles = find(cand_s >= p.frac_score*max(cand_s));
            [~, ie]   = max(cand_b(elegibles));
            sel       = elegibles(ie);
        else
            [~, sel] = max(cand_s);          % criterio original
        end

        ia = cand_a(sel);
        ib = cand_b(sel);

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

        % Limites de la P por umbral de amplitud: desde el pico se
        % avanza hacia cada lado hasta que la P cae al frac_amp_borde de
        % su amplitud respecto de la linea isoelectrica. Evita que la
        % tangente de un flanco lento se extienda demasiado hacia atras.
        if isfield(p,'borde_P') && strcmpi(p.borde_P,'umbral')

            % Cada lado usa SU propia linea de base (antes y despues de
            % la P) y la busqueda no sale de los limites externos de la
            % escala gruesa: el umbral solo puede ACORTAR la P.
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
    r.Q_estimada     = Q_estimada;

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