%% PRECISION DEL DETECTOR DE ONDA P (validacion CON registros sin onda P)
% ==========================================================
% Igual que evaluacion_detectores_final.m, pero agrega registros SIN onda P
% para poder medir falsos positivos y calcular la PRECISION de la
% presencia de P.
%   - Registros con P: los MISMOS 200 de la validacion (semilla 2).
%   - Registros sin P: EV_N_SIN_P nuevos, excluyendo los de ajuste
%     (registros_ajuste.csv) y los sin P usados para elegir la regla de
%     presencia (evaluacion_detectores_filtros.csv, corrida de ajuste).
%   - Resultados en evaluacion_precision_semilla2.csv (no pisa el CSV anterior).
% ==========================================================
%
% DETECCION DE ONDA P SOBRE LAS TRES SEÑALES FILTRADAS
% ==========================================================
% Compara que filtrado se adapta mejor a la deteccion de la onda P.
%
%   1) Descarga el ECG del servidor (puerto 8001).
%   2) Filtra la derivacion elegida con filtrar_ecg:
%        - Butterworth
%        - FIR 301 coeficientes
%        - FIR 501 coeficientes
%   3) Sobre CADA señal filtrada:
%        - detecta QRS, R y Q   (algoritmo de detectar_QRS)
%        - detecta la onda P    (algoritmo de deteccion_onda_P2, v4)
%   4) Muestra una figura por filtro.
%   5) Cuantifica las fluctuaciones previas a la onda P (RMS y espectro
%      del segmento TP) en la original y en cada filtro.
%   6) Promedia los latidos de cada señal filtrada y detecta la P sobre
%      el latido promedio (reduce el ruido ~1/sqrt(N) sin deformar la P).
%   7) Compara la duracion de P y el PR con la referencia del equipo
%      (p_onset, p_end, qrs_onset de machine_measurements).
%   8) Tabla comparativa final.
%   9) (Opcional) Evaluacion de los detectores sobre muchos registros
%      con machine_measurements, para cada filtro:
%        - QRS: precision (RR detectado vs rr_interval)
%        - Onda P: sensibilidad, precision y especificidad
%
% Requiere filtrar_ecg.m en la misma carpeta.
% Las funciones de deteccion estan incluidas al final del script.
% ==========================================================

clear; clc; close all;

% ==========================================================
% MODO DE SALIDA
% ==========================================================
% true  = muestra SOLO sensibilidad y precision (QRS y onda P) y graficos
%         limpios: señal con pico R e inicio / pico / fin de la P.
% false = informe completo (wavelets, espectros, diagnosticos, barridos,
%         calibracion). Util para ajustar el detector, no para leer resultados.
MODO_SIMPLE = true;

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
p.presencia_multi = true;  % decidir la PRESENCIA de P latido a latido en varias
                           % derivaciones: un latido tiene P si se detecta en II
                           % o en alguna de p.deriv_presencia. Activar solo
                           % despues de verificar falsos positivos (registros sin P)
p.deriv_presencia = {'II','V1','III','aVF'}; % derivaciones para la presencia
p.presencia_max_iqr_RP_ms = 60;  % P presente solo si el intervalo R - inicio P
                           % es estable entre latidos (rango intercuartil <=
                           % este valor, ms). En FA las ondas f no estan
                           % ancladas al QRS. Inf = no se exige (elegir con la
                           % tabla "PRESENCIA CON P ANCLADA AL QRS")
p.presencia_pct_alto        = 60;  % 2.a regla de presencia: si la P aparece en >= este
                           % % de latidos, se tolera mas dispersion del intervalo
                           % R - inicio P (IQR <= p.presencia_max_iqr_alto_ms).
                           % El IQR multiderivacion mezcla derivaciones cuyo inicio
                           % de P difiere unos ms entre si, y eso lo infla.
                           % Inf = desactivar (vuelve a la regla original)
p.presencia_max_iqr_alto_ms = 100; % IQR maximo (ms) de la 2.a regla
p.medicion_P    = 'mediana';            % como se mide duracion de P y PR del registro:
                           %  'promedio'           = sobre el latido promedio
                           %  'mediana'            = mediana de las mediciones
                           %                         latido a latido
                           %  'promedio_o_mediana' = latido promedio y, si falla,
                           %                         mediana latido a latido
                           %  'mediana_multi'      = mediana latido a latido de la
                           %                         medicion GLOBAL en p.deriv_medicion
                           %                         (inicio P mas temprano, fin P mas
                           %                         tardio, QRS mas temprano: como el
                           %                         equipo de 12 derivaciones)
p.deriv_medicion = {'II','I','III','aVF','aVL','V1','V2'}; % para 'mediana_multi'
p.multi_tol_ms   = 40;     % se descartan derivaciones cuyo inicio/fin se aparta
                           % mas de esto de la mediana (P mal detectada)
% --- Confiabilidad de la UBICACION (no cambia la deteccion de presencia) ---
% La ubicacion (PR y duracion) del registro solo se informa si es confiable:
%   - al menos ubic_min_lat latidos con P medida en II, y
%   - dispersion latido a latido del PR (rango intercuartil) <= ubic_max_iqr_PR_ms.
% Si no es confiable, el registro queda "P presente, sin ubicar" (cuenta como
% FN de ubicacion, NO como ubicacion erronea). Sube la precision de ubicacion
% a costa de la sensibilidad de ubicacion. Inf = siempre informar.
p.ubic_min_lat       = 1;   % (con 3 se perdian ~3 registros bien ubicados)
p.ubic_max_iqr_PR_ms = Inf;
% Correccion del sesgo sistematico respecto del equipo (12 derivaciones).
% Se aprende en la mitad de CALIBRACION (seccion 10); 0 = sin correccion.
p.corr_PR_ms  = 0;         % se RESTA al PR medido
p.corr_Dur_ms = 0;         % se RESTA a la duracion medida
p.relajar_extremos = false; % si aun no hay 2 extremos, usar todos los extremos
                           % locales (sin umbral); amplitud, duracion y
                           % coherencia siguen filtrando. Aumenta sensibilidad,
                           % pero puede aumentar falsos positivos.

%% ==========================================================
% CARGAR ECG DESDE EL SERVIDOR
% ==========================================================

URL = 'http://localhost:8001';

MACHINE_FILE = ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';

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

    res{f} = detectar_onda_P(senales_filtradas{f}, fs, p);
    if MODO_SIMPLE, continue, end

    fprintf('\n============================================\n');
    fprintf('FILTRO: %s\n', nombres_filtro{f});
    fprintf('============================================\n');

    r = res{f};

    fprintf('QRS detectados: %d\n', numel(r.R));
    fprintf('Latidos sin onda Q (inicio de QRS estimado): %d\n', ...
        nnz(r.Q_estimada));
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
% RESULTADO DEL REGISTRO (MODO_SIMPLE)
% ==========================================================
% Una sola figura: señal original y las 3 filtradas, con el pico R y el
% inicio / pico / fin de cada onda P detectada. La decision "P presente"
% usa la misma regla que la evaluacion (seccion 9).

if MODO_SIMPLE

    MIN_PCT_LATIDOS_REG = 30;     % igual que EV_MIN_PCT_LATIDOS

    % Derivaciones para decidir la presencia (la elegida primero)
    chs_pres = canales_lista(nombres, canal, p.deriv_presencia);
    [x1_, x2_, x3_] = filtrar_ecg(ecg(:, chs_pres), fs, '');
    pres_filt = {x1_, x2_, x3_};

    % P segun el equipo
    P_equipo_txt = 'sin dato';
    try
        o_ = detectImportOptions(MACHINE_FILE);
        o_.SelectedVariableNames = {'study_id','p_onset','p_end'};
        o_ = setvartype(o_, {'p_onset','p_end'}, 'double');
        m_ = readtable(MACHINE_FILE, o_);
        k_ = find(string(m_.study_id) == string(study_id), 1);
        if ~isempty(k_)
            P_equipo_txt = ternario(m_.p_onset(k_) < 29999 && m_.p_end(k_) < 29999, 'SI', 'NO');
        end
    catch
    end

    colores_f = {[0 0.45 0.74], [0.85 0.33 0.10], [0.47 0.67 0.19]};

    figure('Name', ['Deteccion de R y onda P - ECG ' study_id], ...
        'Color', 'w', 'Position', [60 60 1300 850]);
    ax_ = gobjects(n_filtros+1, 1);
    ax_(1) = subplot(n_filtros+1, 1, 1);
    plot(tiempo, senal, 'k'); grid on; ylabel('mV');
    title(sprintf('ECG %s - derivacion %s - señal original  |  P segun el equipo: %s', ...
        study_id, nombre_canal, P_equipo_txt), 'Interpreter', 'none');

    fprintf('\n==================================================\n');
    fprintf('ECG %s - derivacion %s  |  P segun el equipo: %s\n', ...
        study_id, nombre_canal, P_equipo_txt);
    fprintf('==================================================\n');
    fprintf('%-12s | %-8s | %-14s | %s\n', 'Filtro', 'Picos R', 'Latidos con P', 'P presente');
    fprintf('%s\n', repmat('-', 1, 52));

    for f = 1:n_filtros
        r  = res{f};
        x  = senales_filtradas{f};

        % Decision de presencia
        M_   = barrido_presencia(pres_filt{f}, fs, p, p.frac_max);
        pct_ = ternario(p.presencia_multi, M_(1,2), M_(1,1));
        iqr_ = ternario(p.presencia_multi, M_(1,4), M_(1,3));
        P_si = (pct_ >= MIN_PCT_LATIDOS_REG && (isinf(p.presencia_max_iqr_RP_ms) || ...
               (~isnan(iqr_) && iqr_ <= p.presencia_max_iqr_RP_ms))) || ...
               (pct_ >= p.presencia_pct_alto && ~isnan(iqr_) && ...
                iqr_ <= p.presencia_max_iqr_alto_ms);

        Rv  = r.R(~isnan(r.R));
        okP = find(~isnan(r.inicio_P) & ~isnan(r.fin_P));

        fprintf('%-12s | %8d | %6.0f %%       | %s\n', nombres_filtro{f}, ...
            numel(Rv), pct_, ternario(P_si, 'SI', 'NO'));

        % Grafico
        ax_(f+1) = subplot(n_filtros+1, 1, f+1);
        yl = [min(x) max(x)]; yl = yl + [-0.1 0.1]*diff(yl);
        hold on; grid on;
        for k = okP(:)'
            patch(tiempo([r.inicio_P(k) r.fin_P(k) r.fin_P(k) r.inicio_P(k)]), ...
                [yl(1) yl(1) yl(2) yl(2)], [1 0.85 0.4], ...
                'EdgeColor', 'none', 'FaceAlpha', 0.35, 'HandleVisibility', 'off');
        end
        plot(tiempo, x, 'Color', colores_f{f}, 'HandleVisibility', 'off');
        pk = r.pico_P(okP); pk = pk(~isnan(pk));
        h_ = gobjects(4,1);
        h_(1) = plot(tiempo(Rv), x(Rv), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
        h_(2) = plot(tiempo(r.inicio_P(okP)), x(r.inicio_P(okP)), 'g>', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
        h_(3) = plot(tiempo(pk), x(pk), 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 5);
        h_(4) = plot(tiempo(r.fin_P(okP)), x(r.fin_P(okP)), 'b<', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
        ylim(yl); ylabel('mV');
        title(sprintf('%s  |  latidos con P: %.0f %%  |  P presente: %s', ...
            nombres_filtro{f}, pct_, ternario(P_si, 'SI', 'NO')));
        if f == 1
            legend(h_, {'Pico R', 'Inicio P', 'Pico P', 'Fin P'}, ...
                'Location', 'northeastoutside');
        end
    end
    xlabel('Tiempo (s)');
    linkaxes(ax_, 'x'); xlim([0 tiempo(end)]);
    fprintf(['(P presente = P en >= %g %% de los latidos y anclada al QRS; ' ...
             'zona amarilla = onda P detectada)\n'], MIN_PCT_LATIDOS_REG);
end

if ~MODO_SIMPLE   % ---- informe completo del registro (hasta la seccion 9)

%  ==========================================================
% UNA FIGURA POR FILTRO: SEÑAL FILTRADA + WAVELET
% ==========================================================
%   1) Señal filtrada completa con R y ondas P detectadas
%   2) Wavelets (gruesa y fina) de la señal completa
%   3) Ampliacion del primer latido con P detectada
%   4) Wavelets de ese latido, con inicio, pico y fin de P
% Los ejes de tiempo de 1-2 y de 3-4 estan vinculados (zoom conjunto).

for f = 1:n_filtros

    r  = res{f};
    x  = r.x;
    W  = r.W;
    Wf = r.Wf;

    acept = find(~isnan(r.inicio_P));

    figure('Name', ['Onda P y wavelet - ' nombres_filtro{f} ' - ECG ' study_id], ...
           'NumberTitle','off', 'Color','white');

    % ------------------------------------------------------
    % 1) Señal filtrada completa con las P detectadas
    % ------------------------------------------------------

    ax1 = subplot(4,1,1);

    h_ecg = plot(tiempo, x, 'k', 'LineWidth', 0.8);
    hold on;

    h_R = plot(tiempo(r.R), x(r.R), 'rv', ...
        'MarkerFaceColor','r', 'MarkerSize',5);

    h_P = gobjects(0); h_ini = gobjects(0);
    h_pico = gobjects(0); h_fin = gobjects(0);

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
        legend([h_ecg h_R], {'ECG filtrado (sin linea de base)','R'}, ...
            'Location','eastoutside');
    else
        legend([h_ecg h_R h_P h_ini h_pico h_fin], ...
            {'ECG filtrado (sin linea de base)','R','Onda P', ...
             'Inicio P','Pico P','Fin P'}, 'Location','eastoutside');
    end

    ylabel('Amplitud (mV)');
    title(sprintf('%s - ECG %s - %s | P detectada en %d de %d latidos', ...
        nombres_filtro{f}, study_id, nombre_canal, ...
        numel(acept), numel(r.Q)));
    grid on; hold off;

    % ------------------------------------------------------
    % 2) Wavelets de la señal completa
    % ------------------------------------------------------

    ax2 = subplot(4,1,2);

    plot(tiempo, W, 'r', 'LineWidth', 1);
    hold on;
    plot(tiempo, Wf, 'Color', [0.6 0.6 0.6]);
    yline(0, 'k:', 'HandleVisibility','off');

    for k = acept(:)'
        xline(tiempo(r.inicio_P(k)), 'm--', 'HandleVisibility','off');
        xline(tiempo(r.fin_P(k)),    'c--', 'HandleVisibility','off');
    end

    legend(sprintf('Wavelet gruesa (\\sigma = %g ms)', p.sigma_ms), ...
           sprintf('Wavelet fina (\\sigma = %g ms)', p.sigma_fino_ms), ...
           'Location','eastoutside');

    xlabel('Tiempo (s)');
    ylabel('Wavelet');
    grid on; hold off;

    linkaxes([ax1 ax2], 'x');

    % ------------------------------------------------------
    % 3) y 4) Ampliacion del primer latido con P detectada
    % ------------------------------------------------------

    if isempty(acept)

        ax3 = subplot(4,1,3);
        text(0.5, 0.5, 'No se detecto onda P en ningun latido', ...
            'HorizontalAlignment','center', 'Units','normalized');
        axis(ax3, 'off');

        continue;

    end

    k = acept(1);
    Q = r.Q(k);

    ini_g = max(1, Q - round(0.400*fs));
    fin_g = min(numel(x), Q + round(0.150*fs));
    rango = ini_g:fin_g;

    % 3) Señal filtrada del latido

    ax3 = subplot(4,1,3);

    plot(tiempo(rango), x(rango), 'k', 'LineWidth',1.2);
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

    xline(tiempo(r.inicio_P(k)),'m--', 'HandleVisibility','off');
    xline(tiempo(r.pico_P(k)),  'b--', 'HandleVisibility','off');
    xline(tiempo(r.fin_P(k)),   'c--', 'HandleVisibility','off');

    legend('ECG filtrado (sin linea de base)','Segmento PQ / linea iso', ...
        'Inicio P','Pico P','Fin P','Inicio QRS','Q', ...
        'Location','eastoutside');

    ylabel('Amplitud (mV)');
    title(sprintf('Latido %d - Duracion P = %.1f ms - PR = %.1f ms', ...
        k, (r.fin_P(k)-r.inicio_P(k))/fs*1000, ...
        (r.qrs_on(k)-r.inicio_P(k))/fs*1000));
    grid on; hold off;

    % 4) Wavelets del latido

    ax4 = subplot(4,1,4);

    plot(tiempo(rango), W(rango), 'r', 'LineWidth',1.2);
    hold on;
    plot(tiempo(rango), Wf(rango), 'Color', [0.6 0.6 0.6], 'LineWidth',1);
    yline(0, 'k:', 'HandleVisibility','off');

    xline(tiempo(r.inicio_P(k)),'m--', 'HandleVisibility','off');
    xline(tiempo(r.pico_P(k)),  'b--', 'HandleVisibility','off');
    xline(tiempo(r.fin_P(k)),   'c--', 'HandleVisibility','off');
    xline(tiempo(r.qrs_on(k)),  'k--', 'HandleVisibility','off');

    legend('Wavelet gruesa','Wavelet fina', 'Location','eastoutside');

    xlabel('Tiempo (s)');
    ylabel('Wavelet');
    grid on; hold off;

    linkaxes([ax3 ax4], 'x');
    xlim(ax3, [tiempo(ini_g) tiempo(fin_g)]);

end

%  ==========================================================
% FLUCTUACIONES PREVIAS A LA ONDA P (segmento TP)
% ==========================================================
% Se toman los MISMOS tramos para la original y los tres filtros:
% desde el final de la T del latido anterior hasta 10 ms antes del
% inicio de P (inicios de P de la deteccion con Butterworth).
% Se mide el RMS de la fluctuacion y su espectro.

ref = res{1};

tramos = tramos_previos_P(ref.R, ref.Q, ref.inicio_P, fs, numel(senal));

x_original = quitar_linea_base(double(senal), fs);

senales_tp = [{x_original}; cellfun(@(r) r.x, res, 'UniformOutput', false)];
nombres_tp = [{'Original'}; nombres_filtro];

Ruido_preP_uV = nan(n_filtros,1);
ruido_original_uV = NaN;

fprintf('\n============================================\n');
fprintf('FLUCTUACIONES PREVIAS A LA ONDA P\n');
fprintf('============================================\n');
fprintf('Tramos TP analizados: %d\n\n', size(tramos,1));

if isempty(tramos)

    fprintf('No hay tramos TP suficientemente largos para analizar.\n');

else

    figure('Name', ['Espectro previo a P - ECG ' study_id], ...
           'NumberTitle','off', 'Color','white');
    hold on;

    for s_i = 1:numel(senales_tp)

        [f_psd, P_psd, rms_v] = espectro_tramos(senales_tp{s_i}, tramos, fs);

        plot(f_psd, 10*log10(P_psd + eps), 'LineWidth', 1.3, ...
            'DisplayName', nombres_tp{s_i});

        fprintf('  %-12s RMS = %6.1f uV\n', nombres_tp{s_i}, 1000*rms_v);

        if s_i == 1
            ruido_original_uV = 1000*rms_v;
        else
            Ruido_preP_uV(s_i-1) = 1000*rms_v;
        end
    end

    xline(20, 'k--', '20 Hz', 'HandleVisibility','off');
    xline(30, 'k:',  '30 Hz', 'HandleVisibility','off');
    xlim([0 60]);
    xlabel('Frecuencia (Hz)');
    ylabel('Potencia (dB/Hz)');
    title(['Espectro de las fluctuaciones previas a P - ECG ' study_id ...
           ' - ' nombre_canal]);
    legend('Location','best');
    grid on; hold off;

end

%  ==========================================================
% PROMEDIO DE LATIDOS Y DETECCION DE P SOBRE EL LATIDO PROMEDIO
% ==========================================================
% Para cada filtro: se alinean los latidos por el pico R, se descartan
% los atipicos (correlacion < 0.9 con la mediana) y se promedian.
% El latido promedio se repite 8 veces para formar una señal periodica
% y se le aplica el MISMO detector de P. Asi la P se mide sobre una
% señal con ~1/sqrt(N) del ruido original.

DurP_prom_ms  = nan(n_filtros,1);
PR_prom_ms    = nan(n_filtros,1);
AmpP_prom_mV  = nan(n_filtros,1);
N_promediados = zeros(n_filtros,1);

figure('Name', ['Latido promedio - ECG ' study_id], ...
       'NumberTitle','off', 'Color','white');

for f = 1:n_filtros

    subplot(n_filtros,1,f);

    try

        [lat, a_R, n_lat] = latido_promedio(senales_filtradas{f}, ...
            res{f}.R, fs);

        N_promediados(f) = n_lat;

        RRm = numel(lat);
        n_rep = 8;
        senal_rep = repmat(lat, n_rep, 1);

        rp = detectar_onda_P(senal_rep, fs, p);

        % Copia central (todas son identicas)
        R_esperado = a_R + 1 + 4*RRm;
        [~, kc] = min(abs(rp.R - R_esperado));
        [~, kq] = min(abs(rp.Q - R_esperado));

        k_ok = find(~isnan(rp.inicio_P));

        if ~isempty(k_ok)

            [~, ii] = min(abs(k_ok - kq));
            kq = k_ok(ii);

            DurP_prom_ms(f) = (rp.fin_P(kq) - rp.inicio_P(kq))/fs*1000;
            PR_prom_ms(f)   = (rp.qrs_on(kq) - rp.inicio_P(kq))/fs*1000;
            AmpP_prom_mV(f) = rp.x(rp.pico_P(kq)) - rp.iso(kq);

        end

        % Grafica de una copia del latido promedio
        R_c = rp.R(kc);
        i0 = max(1, R_c - a_R);
        i1 = min(numel(rp.x), i0 + RRm - 1);
        tt = ((i0:i1) - R_c)'/fs;

        plot(tt, rp.x(i0:i1), 'k', 'LineWidth', 1.2);
        hold on;

        if ~isempty(k_ok)

            plot(([rp.fin_P(kq) rp.qrs_on(kq)] - R_c)/fs, ...
                 [rp.iso(kq) rp.iso(kq)], 'b', 'LineWidth', 2.5);

            plot((rp.inicio_P(kq)-R_c)/fs, rp.x(rp.inicio_P(kq)), 'mo', ...
                'MarkerFaceColor','m');
            plot((rp.pico_P(kq)-R_c)/fs,   rp.x(rp.pico_P(kq)),   'bo', ...
                'MarkerFaceColor','b');
            plot((rp.fin_P(kq)-R_c)/fs,    rp.x(rp.fin_P(kq)),    'co', ...
                'MarkerFaceColor','c');
            plot((rp.qrs_on(kq)-R_c)/fs,   rp.x(rp.qrs_on(kq)),   'ks', ...
                'MarkerFaceColor','y');

            title(sprintf(['%s - latido promedio (%d latidos) | ' ...
                'Duracion P = %.1f ms | PR = %.1f ms'], ...
                nombres_filtro{f}, n_lat, DurP_prom_ms(f), PR_prom_ms(f)));
        else
            title(sprintf('%s - latido promedio (%d latidos) | P no detectada', ...
                nombres_filtro{f}, n_lat));
        end

        xlim([-0.45 0.25]);
        ylabel('mV');
        grid on; hold off;

    catch ME

        title(sprintf('%s - no se pudo promediar: %s', ...
            nombres_filtro{f}, ME.message));
        axis off;

    end

end

xlabel('Tiempo relativo al pico R (s)');

%  ==========================================================
% REFERENCIA DEL EQUIPO (machine_measurements)
% ==========================================================
% p_onset, p_end y qrs_onset vienen en milisegundos.
% El equipo los mide sobre el latido representativo de las 12
% derivaciones, por lo que puede haber unos ms de diferencia con
% una derivacion aislada.

DurP_ref_ms = NaN;
PR_ref_ms   = NaN;

try

    opts = detectImportOptions(MACHINE_FILE);
    opts.SelectedVariableNames = intersect( ...
        {'study_id','p_onset','p_end','qrs_onset'}, ...
        opts.VariableNames, 'stable');

    mm = readtable(MACHINE_FILE, opts);

    fila = find(string(mm.study_id) == string(study_id), 1);

    if ~isempty(fila) && all(ismember({'p_onset','p_end','qrs_onset'}, ...
            mm.Properties.VariableNames))

        p_on  = double(mm.p_onset(fila));
        p_off = double(mm.p_end(fila));
        q_on  = double(mm.qrs_onset(fila));

        % En MIMIC-IV-ECG, 29999 indica valor no medido
        valores = [p_on p_off q_on];
        valores(valores >= 29999) = NaN;
        p_on = valores(1); p_off = valores(2); q_on = valores(3);

        fprintf('\nReferencia del equipo: p_onset = %g | p_end = %g | qrs_onset = %g\n', ...
            p_on, p_off, q_on);

        DurP_ref_ms = p_off - p_on;
        PR_ref_ms   = q_on - p_on;

        fprintf('Duracion P (equipo) = %.1f ms | PR (equipo) = %.1f ms\n', ...
            DurP_ref_ms, PR_ref_ms);

    else

        fprintf('\nNo se encontro referencia del equipo para este Study ID.\n');

    end

catch ME

    fprintf('\nNo se pudo leer machine_measurements: %s\n', ME.message);

end

%  ==========================================================
% TABLA COMPARATIVA
% ==========================================================
% Un filtro se adapta mejor a la deteccion si:
%   - detecta P en mas latidos
%   - la duracion y el PR varian poco entre latidos
%   - deja menos fluctuacion previa a la P (Ruido_preP_uV)
%   - la P del latido promedio se acerca a la referencia del equipo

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

Error_DurP_ms = DurP_prom_ms - DurP_ref_ms;
Error_PR_ms   = PR_prom_ms - PR_ref_ms;

comparacion_latidos = table(nombres_filtro, Latidos, P_detectadas, ...
    Porcentaje, DurP_media_ms, DurP_DE_ms, PR_medio_ms, PR_DE_ms, ...
    AmpP_media_mV, Ruido_preP_uV, ...
    'VariableNames', {'Filtro','Latidos','P_detectadas','Porcentaje', ...
    'DurP_media_ms','DurP_DE_ms','PR_medio_ms','PR_DE_ms', ...
    'AmpP_media_mV','Ruido_preP_uV'});

comparacion_promedio = table(nombres_filtro, N_promediados, ...
    DurP_prom_ms, PR_prom_ms, AmpP_prom_mV, ...
    repmat(DurP_ref_ms, n_filtros, 1), Error_DurP_ms, ...
    repmat(PR_ref_ms, n_filtros, 1), Error_PR_ms, ...
    'VariableNames', {'Filtro','Latidos_promediados', ...
    'DurP_prom_ms','PR_prom_ms','AmpP_prom_mV', ...
    'DurP_equipo_ms','Error_DurP_ms','PR_equipo_ms','Error_PR_ms'});

fprintf('\n============================================\n');
fprintf('COMPARACION DE FILTROS - ECG %s - %s\n', study_id, nombre_canal);
fprintf('============================================\n');

fprintf('\nDeteccion latido a latido:\n\n');
disp(comparacion_latidos);

if isfinite(ruido_original_uV)
    fprintf('Fluctuacion previa a P en la original: %.1f uV\n\n', ...
        ruido_original_uV);
end

fprintf('Deteccion sobre el latido promedio:\n\n');
disp(comparacion_promedio);

fprintf(['Criterio: mas P detectadas, menor DE de duracion y PR, menor ' ...
         'Ruido_preP y menor |Error| frente al equipo.\n']);


end   % if ~MODO_SIMPLE


%% ==========================================================
% 9) EVALUACION DE LOS DETECTORES CON MACHINE_MEASUREMENTS
% ==========================================================
% Evalua los detectores de QRS y de onda P sobre muchos registros,
% con cada uno de los tres filtros, para ver que señal filtrada
% funciona mejor.
%
% La referencia (machine_measurements) tiene UN valor por ECG,
% medido sobre el latido representativo de las 12 derivaciones,
% por lo que la evaluacion es POR REGISTRO.
%
% DETECTOR DE QRS
%   Registro correcto si |RR mediano detectado - rr_interval| <=
%   TOL_RR_PCT %. Precision = registros correctos / evaluados.
%
% DETECTOR DE ONDA P
%   Referencia: P presente si p_onset y p_end son validos
%               (29999 o vacio = no medido -> P ausente, ej. FA).
%   Deteccion:  P presente si aparece en >= MIN_PCT_LATIDOS % de los
%               latidos.
%   Nivel 1 - presencia:            VP, FN, FP, VN
%   Nivel 2 - presencia + ubicacion: VP solo si ademas el PR y la
%               duracion de P del latido promedio coinciden con el
%               equipo dentro de +-TOL_P_MS. Una P mal ubicada cuenta
%               como FP y como FN.
%   Sensibilidad = VP/(VP+FN) | Precision = VP/(VP+FP)
%   Especificidad (nivel 1) = VN/(VN+FP)

resp_eval = input(['\n¿Evaluar los detectores sobre varios registros ' ...
                   '(machine_measurements)? (s/n): '], 's');

if strcmpi(strtrim(resp_eval), 's')

    % ------------------------------------------------------
    % Configuracion de la evaluacion
    % ------------------------------------------------------

    EV_DERIVACION      = 'II';
    EV_N_CON_P         = 200;    % registros con P informada (200 = IC 95% de ~+-5 puntos)
    EV_N_SIN_P         = 100;    % registros SIN P para medir falsos positivos (precision)
    EV_TOL_RR_PCT      = 5;      % tolerancia del RR (%)
    EV_TOL_P_MS        = 20;     % tolerancia de PR y duracion de P (ms)
    EV_MIN_PCT_LATIDOS = 30;     % % de latidos con P para "P presente"
                                 % (30 % dio la mayor sensibilidad en
                                 % derivacion II; verificar falsos positivos
                                 % con registros sin P)
    EV_SEMILLA         = 2;      % seleccion aleatoria reproducible
                                 % 1 = registros usados para AJUSTAR el detector
                                 % 2 = registros NUEVOS para VALIDARLO
    % Registros ya usados (se excluyen para que la validacion sea con
    % registros que el detector nunca "vio"). '' = no excluir.
    % Lista FIJA de los 100 registros de ajuste (no se sobrescribe al correr
    % prueba_d.m). Debe estar en la carpeta desde donde se corre el script.
    EV_EXCLUIR_CSV     = 'registros_ajuste.csv';
    if EV_SEMILLA == 1
        EV_ARCHIVO     = 'evaluacion_detectores_filtros.csv';
        EV_EXCLUIR_CSV = '';
    else
        EV_ARCHIVO     = sprintf('evaluacion_precision_semilla%d.csv', EV_SEMILLA);
    end

    % Objetivos de desempeño (para el informe "cumple / no cumple")
    OBJ_PREC_QRS = 99;     % precision del detector de QRS por latido (%)
    OBJ_SENS_QRS = 99;     % sensibilidad del detector de QRS por latido (%)
    OBJ_SENS_P   = 90;     % sensibilidad del detector de onda P (%)
    OBJ_PREC_P   = 90;     % precision del detector de onda P (%)
    MIN_SIN_P    = 20;     % registros sin P minimos para evaluar precision de P

    % Barrido de la decision de presencia (solo Butterworth)
    FM_BARRIDO      = unique([p.frac_max 0.20]);   % valores de frac_max
    UMBRAL_BARRIDO  = [20 25 30];                   % % minimo de latidos con P
    nombres_barrido = {};
    for a_ = 1:numel(FM_BARRIDO)
        tag_ = strrep(sprintf('%.2f', FM_BARRIDO(a_)), '.', '');
        nombres_barrido = [nombres_barrido, {['PctP_II_fm' tag_], ['PctP_multi_fm' tag_], ...
                           ['IQR_RP_II_fm' tag_], ['IQR_RP_multi_fm' tag_]}]; %#ok<AGROW>
    end

    % ------------------------------------------------------
    % Leer machine_measurements
    % ------------------------------------------------------

    fprintf('\nLeyendo machine_measurements...\n');

    opts_ev = detectImportOptions(MACHINE_FILE);
    opts_ev.SelectedVariableNames = {'study_id','rr_interval', ...
        'p_onset','p_end','qrs_onset','qrs_end'};
    opts_ev = setvartype(opts_ev, {'rr_interval','p_onset','p_end', ...
        'qrs_onset','qrs_end'}, 'double');

    tabla_mm = readtable(MACHINE_FILE, opts_ev);
    ids_mm   = string(tabla_mm.study_id);

    for v = {'rr_interval','p_onset','p_end','qrs_onset','qrs_end'}
        col = tabla_mm.(v{1});
        col(col >= 29999 | col < 0) = NaN;      % 29999 = no medido
        tabla_mm.(v{1}) = col;
    end

    con_P = ~isnan(tabla_mm.p_onset) & ~isnan(tabla_mm.p_end) & ...
            ~isnan(tabla_mm.qrs_onset) & ~isnan(tabla_mm.rr_interval);
    sin_P = isnan(tabla_mm.p_onset) & isnan(tabla_mm.p_end) & ...
            ~isnan(tabla_mm.rr_interval);

    fprintf('Registros: %d (con P: %d | sin P: %d)\n', ...
        height(tabla_mm), nnz(con_P), nnz(sin_P));

    % Registros disponibles en el servidor (si responde a /lista)
    disponibles = true(height(tabla_mm),1);
    try
        lista = webread([URL '/lista?incluir_validacion=1']);
        disponibles = ismember(ids_mm, string(lista.ids));
        fprintf('Disponibles en el servidor: %d\n', nnz(disponibles));
    catch
        fprintf('El servidor no responde a /lista: se usa todo machine_measurements.\n');
    end

    % ------------------------------------------------------
    % Seleccion aleatoria (con candidatos de reserva)
    % ------------------------------------------------------

    rng(EV_SEMILLA);

    idx_con = find(con_P & disponibles);
    idx_sin = find(sin_P & disponibles);

    % Excluir los registros usados en la evaluacion anterior
    if ~isempty(EV_EXCLUIR_CSV)
        if exist(EV_EXCLUIR_CSV, 'file')
            t_usados = readtable(EV_EXCLUIR_CSV);
            usados = string(t_usados.Study_ID);
            n_antes = numel(idx_con) + numel(idx_sin);
            idx_con = idx_con(~ismember(ids_mm(idx_con), usados));
            idx_sin = idx_sin(~ismember(ids_mm(idx_sin), usados));
            fprintf('Excluidos por haber sido usados antes (%s): %d registros\n', ...
                EV_EXCLUIR_CSV, n_antes - numel(idx_con) - numel(idx_sin));
        else
            error(['No se encontro %s: sin esa lista no se pueden excluir los ' ...
                   'registros de ajuste y la validacion no seria valida.'], EV_EXCLUIR_CSV);
        end
    end

    % Orden aleatorio de TODOS los candidatos: se recorren hasta
    % completar el objetivo (si alguno no esta en el servidor, se
    % pasa al siguiente)
    idx_con = idx_con(randperm(numel(idx_con)));

    % Excluir los registros SIN P que se usaron para elegir la regla de
    % presencia (corrida de ajuste). Se hace despues de mezclar los registros
    % con P para que estos sigan siendo exactamente los mismos 200.
    EV_EXCLUIR_SINP_CSV = 'evaluacion_detectores_filtros.csv';
    if exist(EV_EXCLUIR_SINP_CSV, 'file')
        t_aj = readtable(EV_EXCLUIR_SINP_CSV);
        usados_sinP = unique(string(t_aj.Study_ID(~logical(t_aj.P_equipo))));
        n_antes = numel(idx_sin);
        idx_sin = idx_sin(~ismember(ids_mm(idx_sin), usados_sinP));
        fprintf('Excluidos registros sin P usados en el ajuste (%s): %d\n', ...
            EV_EXCLUIR_SINP_CSV, n_antes - numel(idx_sin));
    else
        fprintf(['ATENCION: no se encontro %s; no se pudieron excluir los registros ' ...
                 'sin P usados en el ajuste.\n'], EV_EXCLUIR_SINP_CSV);
    end
    idx_sin = idx_sin(randperm(numel(idx_sin)));

    fprintf('Candidatos: %d con P | %d sin P\n', numel(idx_con), numel(idx_sin));

    grupos = {idx_con, EV_N_CON_P, 'con P'; idx_sin, EV_N_SIN_P, 'sin P'};

    % ------------------------------------------------------
    % Procesar registros (los tres filtros en cada uno)
    % ------------------------------------------------------

    filas_ev = {};

    for g = 1:size(grupos,1)

        candidatos = grupos{g,1};
        objetivo   = grupos{g,2};
        hechos     = 0;

        for c_i = 1:numel(candidatos)

            if hechos >= objetivo, break, end

            i_mm = candidatos(c_i);
            id_k = char(ids_mm(i_mm));

            try

                resp_k = webread([URL '/ecg?id=' id_k], weboptions('Timeout', 60));

                ecg_k = double(resp_k.data);
                fs_k  = double(resp_k.fs);

                canal_k = find(strcmpi(strtrim(string(resp_k.sig_name)), ...
                    EV_DERIVACION), 1);
                if isempty(canal_k)
                    error('sin derivacion %s', EV_DERIVACION);
                end

                % Derivacion principal (columna 1) + derivaciones extra
                % para la ubicacion multiderivacion
                canales_k = canales_multi(resp_k.sig_name, canal_k, p);
                senal_k = ecg_k(:,canales_k);

                [b1, b2, b3] = filtrar_ecg(senal_k, fs_k, '');
                filtradas_k = {b1, b2, b3};

                % Derivaciones para la presencia multiderivacion y el barrido
                canales_pres = canales_lista(resp_k.sig_name, canal_k, p.deriv_presencia);
                [c1_, c2_, c3_] = filtrar_ecg(ecg_k(:, canales_pres), fs_k, '');
                filtradas_pres = {c1_, c2_, c3_};
                % Derivaciones para la medicion global multiderivacion
                canales_med = canales_lista(resp_k.sig_name, canal_k, p.deriv_medicion);
                [d1_, d2_, d3_] = filtrar_ecg(ecg_k(:, canales_med), fs_k, '');
                filtradas_med = {d1_, d2_, d3_};

                % Referencia
                RR_ref   = tabla_mm.rr_interval(i_mm);
                DurP_ref = tabla_mm.p_end(i_mm) - tabla_mm.p_onset(i_mm);
                PR_ref   = tabla_mm.qrs_onset(i_mm) - tabla_mm.p_onset(i_mm);
                P_ref    = ~isnan(DurP_ref);

                txt = '';

                for f = 1:n_filtros

                    Xk = filtradas_k{f};
                    xk = Xk(:,1);
                    rk = detectar_onda_P(xk, fs_k, p);

                    n_lat = numel(rk.Q);
                    pct_P = 100 * nnz(~isnan(rk.inicio_P)) / max(n_lat,1);

                    % Barrido de presencia (solo Butterworth): % de latidos con
                    % P en II y en varias derivaciones, para cada frac_max
                    % (para los 3 filtros)
                    M = barrido_presencia(filtradas_pres{f}, fs_k, p, FM_BARRIDO);
                    barr = reshape(M', 1, []);
                    fila_fm = find(FM_BARRIDO == p.frac_max, 1);
                    if p.presencia_multi
                        pct_P = M(fila_fm, 2); iqr_rp = M(fila_fm, 4);
                    else
                        pct_P = M(fila_fm, 1); iqr_rp = M(fila_fm, 3);
                    end

                    if numel(rk.R) >= 2
                        RR_det = median(diff(rk.R)) / fs_k * 1000;
                    else
                        RR_det = NaN;
                    end

                    % Duracion de P y PR del registro, por los tres modos
                    [Dur_prom, PR_prom] = medir_P_multi(Xk, rk.R, fs_k, p);
                    [Dur_med,  PR_med, iqr_med, n_med] = medir_P_mediana(rk, fs_k);
                    [Dur_mm,   PR_mm,  iqr_mm,  n_mm]  = medir_P_mediana_multi( ...
                                                  filtradas_med{f}, rk, fs_k, p);
                    [DurP_det, PR_det]  = elegir_medicion(Dur_prom, PR_prom, ...
                                    Dur_med, PR_med, p.medicion_P, Dur_mm, PR_mm);
                    if strcmpi(p.medicion_P, 'mediana_multi')
                        iqr_PR_k = iqr_mm;  n_med_k = n_mm;
                    else
                        iqr_PR_k = iqr_med; n_med_k = n_med;
                    end
                    % Correccion de sesgo y confiabilidad de la ubicacion
                    PR_det   = PR_det   - p.corr_PR_ms;
                    DurP_det = DurP_det - p.corr_Dur_ms;
                    ubic_conf = ubicacion_confiable(PR_det, DurP_det, ...
                                                    iqr_PR_k, n_med_k, p);

                    % QRS
                    err_RR_pct = 100 * abs(RR_det - RR_ref) / RR_ref;
                    QRS_ok     = err_RR_pct <= EV_TOL_RR_PCT;

                    % Onda P
                    % P presente: suficientes latidos con P Y la P anclada al
                    % QRS (intervalo R - inicio P estable entre latidos)
                    % (2.a regla: P en muchos latidos -> se tolera mas dispersion)
                    P_det    = (pct_P >= EV_MIN_PCT_LATIDOS && ...
                               (isinf(p.presencia_max_iqr_RP_ms) || ...
                                (~isnan(iqr_rp) && iqr_rp <= p.presencia_max_iqr_RP_ms))) || ...
                               (pct_P >= p.presencia_pct_alto && ~isnan(iqr_rp) && ...
                                iqr_rp <= p.presencia_max_iqr_alto_ms);
                    err_PR   = PR_det - PR_ref;
                    err_DurP = DurP_det - DurP_ref;

                    if P_ref && P_det,      clase1 = 'VP';
                    elseif P_ref && ~P_det, clase1 = 'FN';
                    elseif ~P_ref && P_det, clase1 = 'FP';
                    else,                   clase1 = 'VN';
                    end

                    if strcmp(clase1,'VP')
                        if ~ubic_conf
                            clase2 = 'FN';      % P presente pero sin ubicar
                        elseif abs(err_PR) <= EV_TOL_P_MS && abs(err_DurP) <= EV_TOL_P_MS
                            clase2 = 'VP';
                        else
                            clase2 = 'FP+FN';
                        end
                    else
                        clase2 = clase1;
                    end

                    motivos_k = arrayfun(@(mm_i) nnz(rk.motivo == mm_i), 0:9);

                    % QRS latido a latido (estimado con el RR del equipo):
                    % un intervalo RR < 0.6*RR_equipo indica un QRS de
                    % mas (FP); un intervalo de ~k RR indica k-1 QRS
                    % perdidos (FN). Tambien se cuentan latidos perdidos
                    % al principio y al final del registro.
                    RRs = RR_ref/1000*fs_k;            % RR del equipo en muestras
                    Rk  = sort(rk.R(:));
                    N_k = numel(xk);

                    if numel(Rk) >= 2 && isfinite(RRs)
                        dRR    = diff(Rk);
                        FP_qrs = nnz(dRR < 0.6*RRs);
                        FN_qrs = sum(max(0, round(dRR/RRs) - 1));
                        FN_qrs = FN_qrs + max(0, floor((Rk(1) - 1)/RRs - 0.5)) ...
                                        + max(0, floor((N_k - Rk(end))/RRs - 0.5));
                        TP_qrs = numel(Rk) - FP_qrs;
                    else
                        FP_qrs = NaN; FN_qrs = NaN; TP_qrs = NaN;
                    end

                    filas_ev(end+1,:) = [{id_k, grupos{g,3}, nombres_filtro{f}, ...
                        n_lat, pct_P, RR_ref, RR_det, err_RR_pct, QRS_ok, ...
                        P_ref, P_det, DurP_ref, DurP_det, err_DurP, ...
                        PR_ref, PR_det, err_PR, clase1, clase2, ...
                        nnz(rk.Q_estimada)}, num2cell(motivos_k), ...
                        {TP_qrs, FP_qrs, FN_qrs}, ...
                        {Dur_prom, PR_prom, Dur_med, PR_med}, num2cell(barr), ...
                        {iqr_PR_k, n_med_k, ubic_conf}, ...
                        {Dur_mm, PR_mm, iqr_med, n_med, iqr_mm, n_mm}]; %#ok<AGROW>

                    txt = [txt sprintf(' | %s: %s/%s', nombres_filtro{f}, ...
                        clase1, clase2)]; %#ok<AGROW>
                end

                hechos = hechos + 1;
                if MODO_SIMPLE, txt = ''; end
                fprintf('[%s %3d/%d] %s%s\n', grupos{g,3}, hechos, ...
                    objetivo, id_k, txt);

            catch ME_k

                fprintf('  %s omitido: %s\n', id_k, ME_k.message);

            end
        end

        if hechos < objetivo
            fprintf('Atencion: solo se procesaron %d de %d registros %s.\n', ...
                hechos, objetivo, grupos{g,3});
        end
    end

    if isempty(filas_ev)
        error('No se pudo procesar ningun registro en la evaluacion.');
    end

    % ------------------------------------------------------
    % Tabla por registro y filtro
    % ------------------------------------------------------

    eval_registros = cell2table(filas_ev, 'VariableNames', { ...
        'Study_ID','Grupo','Filtro','Latidos','Pct_latidos_P', ...
        'RR_equipo_ms','RR_detectado_ms','Error_RR_pct','QRS_correcto', ...
        'P_equipo','P_detectada','DurP_equipo_ms','DurP_detectada_ms', ...
        'Error_DurP_ms','PR_equipo_ms','PR_detectado_ms','Error_PR_ms', ...
        'Clase_presencia','Clase_ubicacion','Latidos_Q_estimada', ...
        'Aceptados','M1_Q_invalido','M2_ventana_corta','M3_sin_extremos', ...
        'M4_sin_par_flancos','M5_duracion_orden','M6_amplitud', ...
        'M7_polaridad','M8_incoherencia','M9_sin_isoelectrica', ...
        'QRS_VP','QRS_FP','QRS_FN', ...
        'DurP_prom_ms','PR_prom_ms','DurP_med_ms','PR_med_ms', ...
        nombres_barrido{:}, 'IQR_PR_lat_ms','N_lat_medidos','Ubicacion_confiable', ...
        'DurP_mm_ms','PR_mm_ms','IQR_med_ms','N_med','IQR_mm_ms','N_mm'});

    writetable(eval_registros, EV_ARCHIVO);

    % ------------------------------------------------------
    % Metricas por filtro
    % ------------------------------------------------------

    Prec_QRS = nan(n_filtros,1); Err_RR = nan(n_filtros,1);
    Se_QRS_lat = nan(n_filtros,1); Prec_QRS_lat = nan(n_filtros,1);
    Se_P     = nan(n_filtros,1); Prec_P = nan(n_filtros,1);
    Esp_P    = nan(n_filtros,1);
    Se_P_ub  = nan(n_filtros,1); Prec_P_ub = nan(n_filtros,1);
    MAE_PR   = nan(n_filtros,1); MAE_Dur  = nan(n_filtros,1);
    Sesgo_PR = nan(n_filtros,1); Sesgo_Dur = nan(n_filtros,1);
    N_reg    = zeros(n_filtros,1);

    for f = 1:n_filtros

        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        N_reg(f) = height(t);

        % QRS
        ok = ~isnan(t.Error_RR_pct);
        Prec_QRS(f) = 100 * nnz(t.QRS_correcto & ok) / nnz(ok);
        Err_RR(f)   = mean(t.Error_RR_pct(ok));

        % QRS latido a latido (solo registros con P = ritmo sinusal regular;
        % en FA el RR es irregular y la estimacion no es valida)
        q = t.P_equipo & ~isnan(t.QRS_VP);
        VPq = sum(t.QRS_VP(q)); FPq = sum(t.QRS_FP(q)); FNq = sum(t.QRS_FN(q));
        Se_QRS_lat(f)   = 100 * VPq / (VPq + FNq);
        Prec_QRS_lat(f) = 100 * VPq / (VPq + FPq);

        % P - presencia
        c1 = t.Clase_presencia;
        VP = nnz(strcmp(c1,'VP')); FN = nnz(strcmp(c1,'FN'));
        FP = nnz(strcmp(c1,'FP')); VN = nnz(strcmp(c1,'VN'));

        Se_P(f)   = 100 * VP / (VP + FN);
        Prec_P(f) = 100 * VP / (VP + FP);
        Esp_P(f)  = 100 * VN / (VN + FP);

        % P - presencia + ubicacion
        c2  = t.Clase_ubicacion;
        mal = nnz(strcmp(c2,'FP+FN'));
        VP2 = nnz(strcmp(c2,'VP'));
        FN2 = nnz(strcmp(c2,'FN')) + mal;
        FP2 = nnz(strcmp(c2,'FP')) + mal;

        Se_P_ub(f)   = 100 * VP2 / (VP2 + FN2);
        Prec_P_ub(f) = 100 * VP2 / (VP2 + FP2);

        % Error de ubicacion
        amb = t.P_equipo & t.P_detectada;
        MAE_PR(f)    = mean(abs(t.Error_PR_ms(amb)),   'omitnan');
        MAE_Dur(f)   = mean(abs(t.Error_DurP_ms(amb)), 'omitnan');
        Sesgo_PR(f)  = mean(t.Error_PR_ms(amb),   'omitnan');
        Sesgo_Dur(f) = mean(t.Error_DurP_ms(amb), 'omitnan');
    end

    eval_resumen = table(nombres_filtro, N_reg, Prec_QRS, Err_RR, ...
        Se_QRS_lat, Prec_QRS_lat, ...
        Se_P, Prec_P, Esp_P, Se_P_ub, Prec_P_ub, ...
        MAE_PR, Sesgo_PR, MAE_Dur, Sesgo_Dur, ...
        'VariableNames', {'Filtro','Registros', ...
        'QRS_registros_ok_pct','Error_RR_pct', ...
        'Sens_QRS_lat_pct','Prec_QRS_lat_pct', ...
        'Sens_P_pct','Prec_P_pct','Espec_P_pct', ...
        'Sens_P_ubic_pct','Prec_P_ubic_pct', ...
        'MAE_PR_ms','Sesgo_PR_ms','MAE_DurP_ms','Sesgo_DurP_ms'});

    writetable(eval_resumen, strrep(EV_ARCHIVO, '.csv', '_resumen.csv'));

    % ------------------------------------------------------
    % RESULTADOS (MODO_SIMPLE): solo sensibilidad y precision
    % ------------------------------------------------------
    if MODO_SIMPLE

        n_conP_ = numel(unique(eval_registros.Study_ID(eval_registros.P_equipo)));
        n_sinP_ = numel(unique(eval_registros.Study_ID(~eval_registros.P_equipo)));
        ok_ = @(v, o) ternario(v >= o, 'ok', '  ');

        % Informe final: sensibilidad y precision de ambos detectores con IC 95 %
        informe_final(eval_registros, nombres_filtro, EV_SEMILLA, EV_TOL_P_MS);
        fprintf('\nDetalle por registro: %s\n', EV_ARCHIVO);


        % Figura
        figure('Name', 'Sensibilidad y precision por filtro', 'Color', 'w', ...
            'Position', [100 100 1150 430]);
        paneles = {[Se_QRS_lat(:) Prec_QRS_lat(:)], 'Detector de QRS (latido a latido)', OBJ_PREC_QRS;
                   [Se_P(:)       Prec_P(:)],       ternario(n_sinP_ == 0, 'Detector de onda P (por registro) - precision 100 % por construccion', 'Detector de onda P (por registro)'), OBJ_SENS_P};
        for s_ = 1:2
            subplot(1, 2, s_);
            datos_ = paneles{s_,1};
            hb_ = bar(1:n_filtros, datos_);
            set(gca, 'XTick', 1:n_filtros, 'XTickLabel', nombres_filtro);
            hb_(1).FaceColor = [0.20 0.45 0.75];
            hb_(2).FaceColor = [0.95 0.60 0.20];
            hold on; grid on;
            lo_ = max(0, min([datos_(:); paneles{s_,3}]) - 5);
            ylim([lo_ 100.5]);
            plot([0.5 n_filtros+0.5], paneles{s_,3}*[1 1], 'k--', 'LineWidth', 1);
            try
                for j_ = 1:2
                    text(hb_(j_).XEndPoints, hb_(j_).YEndPoints, ...
                        compose('%.1f', hb_(j_).YData), 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'FontSize', 9);
                end
            catch
            end
            ylabel('%'); title(paneles{s_,2});
            legend({'Sensibilidad', 'Precision', sprintf('Objetivo %g %%', paneles{s_,3})}, ...
                'Location', 'southoutside', 'Orientation', 'horizontal');
        end
    end

    if ~MODO_SIMPLE   % ---- informe completo de la evaluacion

    fprintf('\n==================================================\n');
    fprintf('EVALUACION DE DETECTORES POR FILTRO - derivacion %s\n', EV_DERIVACION);
    fprintf('Registros: %d con P | %d sin P\n', ...
        numel(unique(eval_registros.Study_ID(eval_registros.P_equipo))), ...
        numel(unique(eval_registros.Study_ID(~eval_registros.P_equipo))));
    fprintf(['Tolerancias: RR %g %% | P %g ms | P presente si >= %g %% ' ...
             'de latidos\n'], EV_TOL_RR_PCT, EV_TOL_P_MS, EV_MIN_PCT_LATIDOS);
    fprintf('==================================================\n\n');

    disp(eval_resumen);

    fprintf('Detalle por registro: %s\n', EV_ARCHIVO);

    % ------------------------------------------------------
    % ¿Se cumplen los objetivos?
    % ------------------------------------------------------

    n_sinP = numel(unique(eval_registros.Study_ID(~eval_registros.P_equipo)));
    marca  = @(v, obj) ternario(v >= obj, 'CUMPLE', 'NO cumple');

    fprintf('\n==================================================\n');
    fprintf('OBJETIVOS DE DESEMPEÑO\n');
    fprintf('==================================================\n');

    for f = 1:n_filtros
        fprintf('\n%s\n', nombres_filtro{f});
        fprintf('  QRS  precision (latidos)  : %6.2f %%  (objetivo %g %%)  %s\n', ...
            Prec_QRS_lat(f), OBJ_PREC_QRS, marca(Prec_QRS_lat(f), OBJ_PREC_QRS));
        fprintf('  QRS  sensibilidad (latidos): %6.2f %%  (objetivo %g %%)  %s\n', ...
            Se_QRS_lat(f), OBJ_SENS_QRS, marca(Se_QRS_lat(f), OBJ_SENS_QRS));
        fprintf('  P    sensibilidad presencia: %6.1f %%  (objetivo %g %%)  %s\n', ...
            Se_P(f), OBJ_SENS_P, marca(Se_P(f), OBJ_SENS_P));
        if n_sinP >= MIN_SIN_P
            fprintf('  P    precision presencia   : %6.1f %%  (objetivo %g %%)  %s\n', ...
                Prec_P(f), OBJ_PREC_P, marca(Prec_P(f), OBJ_PREC_P));
        else
            fprintf(['  P    precision presencia   : NO EVALUABLE (solo %d registros ' ...
                     'sin P; se necesitan >= %d)\n'], n_sinP, MIN_SIN_P);
        end
        fprintf('  P    sensibilidad ubicacion: %6.1f %%  (objetivo %g %%)  %s\n', ...
            Se_P_ub(f), OBJ_SENS_P, marca(Se_P_ub(f), OBJ_SENS_P));
        fprintf('  P    precision ubicacion   : %6.1f %%  (objetivo %g %%)  %s\n', ...
            Prec_P_ub(f), OBJ_PREC_P, marca(Prec_P_ub(f), OBJ_PREC_P));
    end

    % ------------------------------------------------------
    % Formas alternativas de reportar / decidir
    % ------------------------------------------------------
    fprintf('\n==================================================\n');
    fprintf('ERROR DE UBICACION (media +- desvio) Y PRESENCIA ALTERNATIVA\n');
    fprintf('==================================================\n');
    for f = 1:n_filtros
        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        amb = t.P_equipo & t.P_detectada & ~isnan(t.Error_PR_ms);
        conP = t.P_equipo;
        sinP = ~t.P_equipo;
        % Solo el LATIDO PROMEDIO (no la mediana por latido)
        prom_conP  = 100*mean(~isnan(t.DurP_prom_ms(conP)));
        union_conP = 100*mean(t.P_detectada(conP) | ~isnan(t.DurP_prom_ms(conP)));
        fprintf('\n%s\n', nombres_filtro{f});
        fprintf('  Error PR       : %+.1f +- %.1f ms   (n = %d)\n', ...
            mean(t.Error_PR_ms(amb)), std(t.Error_PR_ms(amb)), nnz(amb));
        fprintf('  Error duracion : %+.1f +- %.1f ms\n', ...
            mean(t.Error_DurP_ms(amb),'omitnan'), std(t.Error_DurP_ms(amb),'omitnan'));
        ePR = t.Error_PR_ms(amb); eDu = t.Error_DurP_ms(amb);
        fprintf(['  Mediana |error| : PR %.1f ms | duracion %.1f ms\n' ...
                 '  Dentro de +-20 ms: PR %.0f %% | duracion %.0f %% | ambos %.0f %%\n' ...
                 '  Errores groseros (|error| > 50 ms, P equivocada): PR %d | duracion %d (de %d)\n'], ...
            median(abs(ePR)), median(abs(eDu),'omitnan'), ...
            100*mean(abs(ePR) <= 20), 100*mean(abs(eDu) <= 20), ...
            100*mean(abs(ePR) <= 20 & abs(eDu) <= 20), ...
            nnz(abs(ePR) > 50), nnz(abs(eDu) > 50), numel(ePR));
        fprintf('  Sensibilidad de presencia decidiendo con el LATIDO PROMEDIO: %.1f %%\n', ...
            prom_conP);
        fprintf('  Sensibilidad de presencia con >= %g %% de latidos O latido promedio: %.1f %%\n', ...
            EV_MIN_PCT_LATIDOS, union_conP);
        if any(sinP)
            fprintf('  P detectada en el latido promedio de registros SIN P: %d de %d\n', ...
                nnz(~isnan(t.DurP_prom_ms(sinP))), nnz(sinP));
        end
    end
    % Comparacion de los modos de medicion (mismas detecciones)
    fprintf('\n--------------------------------------------------\n');
    fprintf('MODO DE MEDICION DE LA P (sensibilidad / precision de ubicacion)\n');
    fprintf('--------------------------------------------------\n');
    modos_med = {'promedio','mediana','promedio_o_mediana','mediana_multi'};
    for f = 1:n_filtros
        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        fprintf('%s:\n', nombres_filtro{f});
        for mo = 1:numel(modos_med)
            Du = nan(height(t),1); Pr = nan(height(t),1);
            for r_i = 1:height(t)
                [Du(r_i), Pr(r_i)] = elegir_medicion(t.DurP_prom_ms(r_i), t.PR_prom_ms(r_i), ...
                    t.DurP_med_ms(r_i), t.PR_med_ms(r_i), modos_med{mo}, ...
                    t.DurP_mm_ms(r_i), t.PR_mm_ms(r_i));
            end
            Pr = Pr - p.corr_PR_ms;  Du = Du - p.corr_Dur_ms;
            if strcmpi(modos_med{mo}, 'mediana_multi')
                IQm = t.IQR_mm_ms;  Nm = t.N_mm;
            else
                IQm = t.IQR_med_ms; Nm = t.N_med;
            end
            conf = conf_ubicacion(Pr, Du, Nm, IQm, p.ubic_min_lat, p.ubic_max_iqr_PR_ms);
            [Se_m, Pr_m] = metricas_ubicacion(t, Pr, Du, conf, EV_TOL_P_MS);
            ePRm = Pr(t.P_equipo & t.P_detectada) - t.PR_equipo_ms(t.P_equipo & t.P_detectada);
            fprintf('  %-20s Se %5.1f %% | Pr %5.1f %% | P sin medir: %d | mediana |err PR| %.0f ms%s\n', ...
                modos_med{mo}, Se_m, Pr_m, ...
                nnz(t.P_equipo & t.P_detectada & isnan(Pr)), median(abs(ePRm),'omitnan'), ...
                ternario(strcmp(modos_med{mo}, p.medicion_P), '   <- en uso', ''));
        end
    end

    % ------------------------------------------------------
    % Barrido de la confiabilidad de la ubicacion
    % ------------------------------------------------------
    % Se informa la ubicacion solo en registros con PR latido a latido
    % estable (rango intercuartil <= umbral). Los demas quedan "P presente,
    % sin ubicar". No requiere volver a procesar: usa las columnas de la tabla.
    IQR_BARRIDO = [Inf 40 30 25 20 15];
    fprintf('\n==================================================\n');
    fprintf('CONFIABILIDAD DE LA UBICACION (IQR del PR latido a latido)\n');
    fprintf('Se / Pr de ubicacion | registros ubicados (de los con P detectada)\n');
    fprintf('==================================================\n');
    fprintf('%-13s', 'IQR max (ms)');
    for u = IQR_BARRIDO, fprintf('| %-19s', ternario(isinf(u), 'sin limite', sprintf('%g', u))); end
    fprintf('\n');
    for f = 1:n_filtros
        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        fprintf('%-13s', nombres_filtro{f});
        n_det = nnz(t.P_equipo & t.P_detectada);
        for u = IQR_BARRIDO
            conf = conf_ubicacion(t.PR_detectado_ms, t.DurP_detectada_ms, ...
                       t.N_lat_medidos, t.IQR_PR_lat_ms, p.ubic_min_lat, u);
            [Se_u, Pr_u] = metricas_ubicacion(t, t.PR_detectado_ms, ...
                                  t.DurP_detectada_ms, conf, EV_TOL_P_MS);
            fprintf('| %4.1f / %4.1f  %2d/%-2d ', Se_u, Pr_u, ...
                nnz(conf & t.P_equipo & t.P_detectada), n_det);
        end
        fprintf('\n');
    end
    fprintf('En uso: IQR max = %g ms | min. latidos = %d | correccion PR %+g ms, dur %+g ms\n', ...
        p.ubic_max_iqr_PR_ms, p.ubic_min_lat, -p.corr_PR_ms, -p.corr_Dur_ms);
    fprintf(['Subir la precision asi baja la sensibilidad de ubicacion: los ' ...
             'registros no ubicados\nsiguen contando como P PRESENTE (la ' ...
             'sensibilidad de presencia no cambia).\n']);

    fprintf(['\nReferencia (QT Database, delineador wavelet de Martinez et al. 2004):\n' ...
             '  error inicio P ~ +2 +- 15 ms | error fin P ~ -4 +- 13 ms\n']);

    fprintf(['\nNota: QRS latido a latido estimado con el RR del equipo en ' ...
             'registros sinusales (FP = intervalo < 0.6 RR; FN = intervalo ' ...
             'de k RR -> k-1 perdidos).\n']);

    % ------------------------------------------------------
    % Diagnostico: en que etapa se pierde la onda P
    % ------------------------------------------------------
    % Solo registros CON P segun el equipo. Porcentaje de latidos
    % que termina en cada motivo (0 = aceptado).

    nombres_mot = {'Aceptados','M1_Q_invalido','M2_ventana_corta', ...
        'M3_sin_extremos','M4_sin_par_flancos','M5_duracion_orden', ...
        'M6_amplitud','M7_polaridad','M8_incoherencia','M9_sin_isoelectrica'};

    diag_mot = zeros(n_filtros, numel(nombres_mot));
    pct_Qest = zeros(n_filtros,1);

    umbrales = [30 50 70];
    Se_umbral = zeros(n_filtros, numel(umbrales));

    for f = 1:n_filtros

        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}) ...
                           & eval_registros.P_equipo, :);

        tot = sum(t.Latidos);
        for m_i = 1:numel(nombres_mot)
            diag_mot(f,m_i) = 100 * sum(t.(nombres_mot{m_i})) / tot;
        end
        pct_Qest(f) = 100 * sum(t.Latidos_Q_estimada) / tot;

        for u = 1:numel(umbrales)
            Se_umbral(f,u) = 100 * mean(t.Pct_latidos_P >= umbrales(u));
        end
    end

    tabla_diag = array2table(round(diag_mot,1), 'VariableNames', nombres_mot, ...
        'RowNames', nombres_filtro);
    tabla_diag.Latidos_Q_estimada = round(pct_Qest,1);

    fprintf('\n==================================================\n');
    fprintf('DIAGNOSTICO - %% de latidos por motivo (registros con P)\n');
    fprintf('==================================================\n\n');
    disp(tabla_diag);

    tabla_umbral = array2table(round(Se_umbral,1), 'RowNames', nombres_filtro, ...
        'VariableNames', compose('Sens_P_umbral_%d', umbrales));

    fprintf(['Sensibilidad de presencia segun el %% minimo de latidos ' ...
             'con P exigido:\n\n']);
    disp(tabla_umbral);

    % ------------------------------------------------------
    % Barrido de la decision de presencia (Butterworth)
    % ------------------------------------------------------
    tb = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{1}), :);
    conP_b = tb.P_equipo; sinP_b = ~tb.P_equipo;

    fprintf('\n==================================================\n');
    fprintf('BARRIDO DE LA PRESENCIA DE P (Butterworth)\n');
    fprintf('Sens = registros con P detectados | FP = registros SIN P con P detectada\n');
    fprintf('==================================================\n');
    fprintf('%-28s', 'Configuracion');
    for u = UMBRAL_BARRIDO, fprintf('|  >=%2d%% latidos: Sens / FP   ', u); end
    fprintf('\n');
    for a_ = 1:numel(FM_BARRIDO)
        tag_ = strrep(sprintf('%.2f', FM_BARRIDO(a_)), '.', '');
        for mod_ = {'II', 'multi'}
            col_ = ['PctP_' mod_{1} '_fm' tag_];
            v_ = tb.(col_);
            fprintf('%-28s', sprintf('%s, frac_max = %.2f', ...
                ternario(strcmp(mod_{1},'II'), 'Solo II', 'Multiderivacion'), FM_BARRIDO(a_)));
            for u = UMBRAL_BARRIDO
                fprintf('|        %5.1f %%  /  %d de %d    ', ...
                    100*mean(v_(conP_b) >= u), nnz(v_(sinP_b) >= u), nnz(sinP_b));
            end
            fprintf('\n');
        end
    end
    fprintf(['Configuracion en uso: %s, frac_max = %.2f, >= %g %% de latidos\n' ...
             '(cambiar p.presencia_multi, p.frac_max y EV_MIN_PCT_LATIDOS)\n'], ...
        ternario(p.presencia_multi, 'multiderivacion', 'solo II'), p.frac_max, EV_MIN_PCT_LATIDOS);
    if nnz(sinP_b) < MIN_SIN_P
        fprintf(['ATENCION: con %d registros sin P la columna FP no alcanza para elegir;\n' ...
                 'una configuracion mas permisiva puede aumentar los falsos positivos.\n'], nnz(sinP_b));
    end

    % ------------------------------------------------------
    % Presencia exigiendo P anclada al QRS (los 3 filtros)
    % ------------------------------------------------------
    IQR_RP_BARRIDO = [Inf 60 40 30 25 20];
    tag_fm = strrep(sprintf('%.2f', p.frac_max), '.', '');
    fprintf('\n==================================================\n');
    fprintf('PRESENCIA CON P ANCLADA AL QRS (frac_max = %.2f)\n', p.frac_max);
    fprintf(['P presente = >= %g %% de latidos con P  Y  rango intercuartil del ' ...
             'intervalo R - inicio P <= IQR max\n'], EV_MIN_PCT_LATIDOS);
    fprintf('Celda: Sensibilidad %% | FP (de los sin P) | Precision %%\n');
    fprintf('==================================================\n');
    for f = 1:n_filtros
        tf = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        cP = logical(tf.P_equipo); sP = ~cP;
        fprintf('\n%s\n%-16s', nombres_filtro{f}, 'IQR max (ms)');
        for u = IQR_RP_BARRIDO
            fprintf('| %-21s', ternario(isinf(u), 'sin limite', sprintf('%g', u)));
        end
        fprintf('\n');
        for mod_ = {'II', 'multi'}
            pct_ = tf.(['PctP_' mod_{1} '_fm' tag_fm]);
            iqr_ = tf.(['IQR_RP_' mod_{1} '_fm' tag_fm]);
            fprintf('%-16s', ternario(strcmp(mod_{1},'II'), 'Solo II', 'Multiderivacion'));
            for u = IQR_RP_BARRIDO
                det_ = pct_ >= EV_MIN_PCT_LATIDOS & (isinf(u) | (~isnan(iqr_) & iqr_ <= u));
                VP_ = nnz(det_ & cP); FP_ = nnz(det_ & sP);
                fprintf('| %5.1f | %2d | %5.1f   ', 100*VP_/max(nnz(cP),1), FP_, ...
                    100*VP_/max(VP_+FP_,1));
            end
            fprintf('\n');
        end
    end
    fprintf(['\nEn uso: %s, IQR max = %g ms (p.presencia_max_iqr_RP_ms). Elegir la ' ...
             'columna con\nsensibilidad >= %g %% y menos FP. Registros sin P: %d\n'], ...
        ternario(p.presencia_multi, 'multiderivacion', 'solo II'), ...
        p.presencia_max_iqr_RP_ms, OBJ_SENS_P, nnz(~eval_registros.P_equipo & ...
        strcmp(eval_registros.Filtro, nombres_filtro{1})));

    % ------------------------------------------------------
    % Peores casos de PR (filtro 1): latido promedio con los
    % limites detectados y los del equipo
    % ------------------------------------------------------
    % Los limites del equipo se ubican tomando como referencia el
    % inicio del QRS detectado:
    %   inicio P equipo = inicio QRS detectado - PR equipo
    %   fin P equipo    = inicio P equipo + duracion P equipo

    N_PEORES = 4;

    t1 = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{1}) ...
        & eval_registros.P_equipo & ~isnan(eval_registros.Error_PR_ms), :);
    [~, orden] = sort(abs(t1.Error_PR_ms), 'descend');
    t1 = t1(orden(1:min(N_PEORES, height(t1))), :);

    if height(t1) > 0

        figure('Name', ['Peores casos de PR - ' nombres_filtro{1}], ...
               'NumberTitle','off', 'Color','white');

        for c_i = 1:height(t1)

            try
                id_k   = t1.Study_ID{c_i};
                resp_k = webread([URL '/ecg?id=' id_k], weboptions('Timeout', 60));
                fs_k   = double(resp_k.fs);
                canal_k = find(strcmpi(strtrim(string(resp_k.sig_name)), ...
                    EV_DERIVACION), 1);

                [b1, ~, ~] = filtrar_ecg(double(resp_k.data(:,canal_k)), fs_k, '');

                rk = detectar_onda_P(b1(:), fs_k, p);
                [lat, a_R] = latido_promedio(b1(:), rk.R, fs_k);
                RRm = numel(lat);
                rp  = detectar_onda_P(repmat(lat, 8, 1), fs_k, p);

                R_esp = a_R + 1 + 4*RRm;
                [~, kc] = min(abs(rp.R - R_esp));
                R_c = rp.R(kc);
                k_ok = find(~isnan(rp.inicio_P));
                [~, ii] = min(abs(rp.Q(k_ok) - R_esp));
                kq = k_ok(ii);

                i0 = max(1, R_c - round(0.45*fs_k));
                i1 = min(numel(rp.x), R_c + round(0.25*fs_k));
                tt = ((i0:i1) - R_c)'/fs_k;

                ini_eq = rp.qrs_on(kq) - round(t1.PR_equipo_ms(c_i)/1000*fs_k);
                fin_eq = ini_eq + round(t1.DurP_equipo_ms(c_i)/1000*fs_k);

                % Señal
                subplot(height(t1), 2, 2*c_i-1);
                plot(tt, rp.x(i0:i1), 'k', 'LineWidth', 1.2); hold on;
                xline((rp.inicio_P(kq)-R_c)/fs_k, 'm-', 'LineWidth', 1.5);
                xline((rp.fin_P(kq)-R_c)/fs_k,    'c-', 'LineWidth', 1.5);
                xline((ini_eq-R_c)/fs_k, 'g--', 'LineWidth', 1.5);
                xline((fin_eq-R_c)/fs_k, 'r--', 'LineWidth', 1.5);
                xline((rp.qrs_on(kq)-R_c)/fs_k, 'k:');
                title(sprintf('%s | error PR = %+.0f ms | error dur = %+.0f ms', ...
                    id_k, t1.Error_PR_ms(c_i), t1.Error_DurP_ms(c_i)));
                ylabel('mV'); grid on; hold off;
                if c_i == 1
                    legend('Latido promedio','Inicio P detectado','Fin P detectado', ...
                        'Inicio P equipo','Fin P equipo','Inicio QRS', ...
                        'Location','northwest');
                end

                % Wavelet gruesa
                subplot(height(t1), 2, 2*c_i);
                plot(tt, rp.W(i0:i1), 'r'); hold on;
                yline(0, 'k:');
                xline((rp.inicio_P(kq)-R_c)/fs_k, 'm-');
                xline((rp.fin_P(kq)-R_c)/fs_k,    'c-');
                xline((ini_eq-R_c)/fs_k, 'g--');
                xline((fin_eq-R_c)/fs_k, 'r--');
                title('Wavelet gruesa'); grid on; hold off;

            catch ME_c
                subplot(height(t1), 2, 2*c_i-1);
                title(sprintf('%s - no se pudo graficar: %s', ...
                    t1.Study_ID{c_i}, ME_c.message));
                axis off;
            end
        end

        xlabel('Tiempo relativo al pico R (s)');
    end

    fprintf(['Parametros: usar_Q_estimada = %s | umbral_modo = %s ' ...
             '(frac_max = %g) | relajar_extremos = %s\n' ...
             '            dist P-QRS = %g-%g ms | preferir_cercano = %s ' ...
             '(frac_score = %g)\n' ...
             '            qrs_on_envolvente = %s | borde_P = %s (frac_amp_borde = %g)\n' ...
             '            frac_qrs = %g (medicion) | frac_qrs_ventana = %g (ventana P)\n'], ...
             mat2str(p.usar_Q_estimada), p.umbral_modo, p.frac_max, ...
             mat2str(p.relajar_extremos), p.dist_min_ms, p.dist_max_ms, ...
             mat2str(p.preferir_cercano), p.frac_score, ...
             mat2str(p.qrs_on_envolvente), p.borde_P, p.frac_amp_borde, ...
             p.frac_qrs, p.frac_qrs_ventana);
    fprintf(['Nota: el equipo mide sobre las 12 derivaciones; la deteccion, ' ...
             'sobre la derivacion %s.\n'], EV_DERIVACION);

    % ------------------------------------------------------
    % Figura resumen
    % ------------------------------------------------------

    figure('Name','Evaluacion de detectores por filtro', ...
           'NumberTitle','off', 'Color','white');

    cat_f = reordercats(categorical(nombres_filtro), nombres_filtro);

    metricas_ev = {Prec_QRS_lat, 'Precision QRS por latido (%)';
                   Se_P,      'Sensibilidad P - presencia (%)';
                   Prec_P,    'Precision P - presencia (%)';
                   Se_P_ub,   'Sensibilidad P - ubicacion (%)';
                   Prec_P_ub, 'Precision P - ubicacion (%)';
                   MAE_PR,    'Error absoluto PR (ms)'};

    for m_i = 1:size(metricas_ev,1)
        subplot(2,3,m_i);
        bar(cat_f, metricas_ev{m_i,1});
        title(metricas_ev{m_i,2});
        grid on;
    end

    sgtitle(sprintf('Evaluacion de detectores - derivacion %s - tolerancia P %g ms', ...
        EV_DERIVACION, EV_TOL_P_MS));

    end   % if ~MODO_SIMPLE

end


%% ==========================================================
% 10) CALIBRACION DE LA UBICACION DE LA P (opcional)
% ==========================================================
% Prueba combinaciones de parametros de UBICACION de la P sobre los
% registros CON P de la evaluacion, con el filtro EV_FILTRO_CAL:
%   - p.frac_qrs           : umbral del inicio del QRS (medicion del PR)
%   - p.frac_amp_borde     : umbral de los limites de la P
%   - p.ubic_max_iqr_PR_ms : confiabilidad (dispersion del PR latido a latido)
% Para cada combinacion se aprende ademas la CORRECCION DE SESGO (mediana del
% error de PR y de duracion en la mitad de calibracion) y se aplica a ambas
% mitades.
%
% La PRESENCIA de P es la misma de la evaluacion (seccion 9, incluida la
% multiderivacion si esta activa): estos parametros no la modifican.
%
% Metodologia: los registros se dividen al azar en dos mitades.
%   CALIBRACION -> se elige la mejor combinacion (CAL_CRITERIO)
%   VALIDACION  -> se reporta el desempeño en registros que NO se usaron
%                  para elegirla ni para aprender la correccion.

if exist('eval_registros', 'var') && ~MODO_SIMPLE
    resp_cal = input('\n¿Calibrar los parametros de ubicacion de la P? (s/n): ', 's');
else
    resp_cal = 'n';
end

if strcmpi(strtrim(resp_cal), 's')

    % ------------------------------------------------------
    % Configuracion (editable)
    % ------------------------------------------------------
    EV_FILTRO_CAL = 2;          % 1 = Butterworth | 2 = FIR 301 | 3 = FIR 501
    G_frac_qrs = [0.12 0.20];
    G_amp      = [0.10 0.12 0.15 0.18];
    G_iqr      = [Inf 30];     % IQR maximo del PR latido a latido (ms)
    CAL_CRITERIO  = 'precision';   % 'promedio'  = max (Se + Pr)/2
                                   % 'precision' = max Pr con Se >= CAL_MIN_SE
    CAL_MIN_SE    = 50;            % sensibilidad de ubicacion minima (%)

    configs = struct('frac_qrs',{},'frac_amp',{},'iqr',{});
    for a = 1:numel(G_frac_qrs)
        for b = 1:numel(G_amp)
            for c = 1:numel(G_iqr)
                configs(end+1) = struct('frac_qrs', G_frac_qrs(a), ...
                    'frac_amp', G_amp(b), 'iqr', G_iqr(c)); %#ok<SAGROW>
            end
        end
    end
    n_cfg = numel(configs);
    nom_cal = nombres_filtro{EV_FILTRO_CAL};

    % ------------------------------------------------------
    % Registros con P (una sola descarga)
    % ------------------------------------------------------
    t_b = eval_registros(strcmp(eval_registros.Filtro, nom_cal) ...
                         & eval_registros.P_equipo, :);

    ids_cal  = t_b.Study_ID;
    PR_ref_c = t_b.PR_equipo_ms;
    Du_ref_c = t_b.DurP_equipo_ms;
    pres_c   = logical(t_b.P_detectada);   % presencia de la evaluacion
    n_r      = numel(ids_cal);

    sen = cell(n_r,1); fs_r = nan(n_r,1);

    fprintf('\nDescargando y filtrando (%s) %d registros para la calibracion...\n', ...
        nom_cal, n_r);

    opciones_web = weboptions('Timeout', 60);    % por defecto son 5 s
    for i = 1:n_r
        for intento = 1:3
            try
                rr_k = webread([URL '/ecg?id=' ids_cal{i}], opciones_web);
                fs_r(i) = double(rr_k.fs);
                ch = find(strcmpi(strtrim(string(rr_k.sig_name)), EV_DERIVACION), 1);
                if strcmpi(p.medicion_P, 'mediana_multi')
                    ch = canales_lista(rr_k.sig_name, ch, p.deriv_medicion);
                end
                [s1_, s2_, s3_] = filtrar_ecg(double(rr_k.data(:,ch)), fs_r(i), '');
                s_ = {s1_, s2_, s3_};
                sen{i} = s_{EV_FILTRO_CAL};
                break
            catch ME_d
                if intento == 3
                    fprintf('  %s no se pudo descargar: %s\n', ids_cal{i}, ME_d.message);
                    sen{i} = [];
                else
                    pause(1);
                end
            end
        end
    end

    validos_r = ~cellfun(@isempty, sen);
    fprintf('Registros disponibles para calibrar: %d de %d\n', nnz(validos_r), n_r);

    % Division calibracion / validacion
    rng(EV_SEMILLA + 1);
    perm = randperm(n_r);
    en_cal = false(n_r,1);
    en_cal(perm(1:floor(n_r/2))) = true;

    % ------------------------------------------------------
    % Deteccion: una vez por (frac_qrs, frac_amp); el IQR y la
    % correccion de sesgo se aplican despues, sin volver a detectar
    % ------------------------------------------------------
    res_cfg = nan(n_cfg, 10);   % [Se Pr nUb] cal | [Se Pr nUb] val | sesgoPR sesgoDu | MAE_PR MAE_Du (val)
    corr_cfg = nan(n_cfg, 2);
    cache = containers.Map();

    for c_i = 1:n_cfg
        clave = sprintf('%.3f_%.3f', configs(c_i).frac_qrs, configs(c_i).frac_amp);
        if ~isKey(cache, clave)
            pc = p;
            pc.frac_qrs       = configs(c_i).frac_qrs;
            pc.frac_amp_borde = configs(c_i).frac_amp;
            PR_d = nan(n_r,1); Du_d = nan(n_r,1); IQ_d = nan(n_r,1); N_d = zeros(n_r,1);
            for i = find(validos_r)'
                rk = detectar_onda_P(sen{i}(:,1), fs_r(i), pc);
                if strcmpi(pc.medicion_P, 'mediana_multi')
                    [Dm, Pm, IQ_d(i), N_d(i)] = medir_P_mediana_multi(sen{i}, rk, fs_r(i), pc);
                else
                    [Dm, Pm, IQ_d(i), N_d(i)] = medir_P_mediana(rk, fs_r(i));
                end
                if any(strcmpi(pc.medicion_P, {'mediana','mediana_multi'}))
                    Dp = NaN; Pp = NaN;
                else
                    [Dp, Pp] = medir_latido_promedio(sen{i}(:,1), rk.R, fs_r(i), pc);
                end
                [Du_d(i), PR_d(i)] = elegir_medicion(Dp, Pp, Dm, Pm, ...
                                         strrep(pc.medicion_P, '_multi', ''));
            end
            cache(clave) = {PR_d, Du_d, IQ_d, N_d};
        end
        v = cache(clave);
        [PR_d, Du_d, IQ_d, N_d] = v{:};

        conf = ~isnan(PR_d) & ~isnan(Du_d) & N_d >= p.ubic_min_lat;
        if ~isinf(configs(c_i).iqr)
            conf = conf & IQ_d <= configs(c_i).iqr;
        end
        ub = validos_r & pres_c & conf;          % registros ubicados

        % Correccion de sesgo aprendida SOLO en la mitad de calibracion
        m_cal = en_cal & ub;
        bPR = median(PR_d(m_cal) - PR_ref_c(m_cal), 'omitnan');
        bDu = median(Du_d(m_cal) - Du_ref_c(m_cal), 'omitnan');
        if isnan(bPR), bPR = 0; end
        if isnan(bDu), bDu = 0; end
        corr_cfg(c_i,:) = [bPR bDu];

        e_PR = PR_d - bPR - PR_ref_c;
        e_Du = Du_d - bDu - Du_ref_c;
        ok_ub = ub & abs(e_PR) <= EV_TOL_P_MS & abs(e_Du) <= EV_TOL_P_MS;

        for h = 1:2
            if h == 1, m = en_cal & validos_r; else, m = ~en_cal & validos_r; end
            VP  = nnz(ok_ub(m));
            mal = nnz(ub(m) & ~ok_ub(m));
            FN  = nnz(m) - VP - mal;            % no detectadas o sin ubicar (+ mal abajo)
            res_cfg(c_i, (h-1)*3 + (1:3)) = [ ...
                100*VP/max(VP+FN+mal,1), 100*VP/max(VP+mal,1), nnz(ub(m))];
        end
        mv = ~en_cal & ub;
        res_cfg(c_i, 7:10) = [mean(e_PR(mv),'omitnan'), mean(e_Du(mv),'omitnan'), ...
                              mean(abs(e_PR(mv)),'omitnan'), mean(abs(e_Du(mv)),'omitnan')];

        fprintf('  Config %2d/%d | frac_qrs=%.2f borde=%.2f IQRmax=%-4g | corr PR %+5.1f dur %+5.1f | cal: Se %5.1f Pr %5.1f (%d ubic.)\n', ...
            c_i, n_cfg, configs(c_i).frac_qrs, configs(c_i).frac_amp, configs(c_i).iqr, ...
            -bPR, -bDu, res_cfg(c_i,1), res_cfg(c_i,2), res_cfg(c_i,3));
    end

    % ------------------------------------------------------
    % Mejor combinacion (calibracion) y su desempeño en validacion
    % ------------------------------------------------------
    switch CAL_CRITERIO
        case 'precision'
            puntaje = res_cfg(:,2);
            puntaje(res_cfg(:,1) < CAL_MIN_SE) = -Inf;
            if all(isinf(puntaje)), puntaje = (res_cfg(:,1) + res_cfg(:,2))/2; end
        otherwise
            puntaje = (res_cfg(:,1) + res_cfg(:,2)) / 2;
    end
    % desempate: mayor sensibilidad
    [~, best] = max(puntaje + 1e-3*res_cfg(:,1));

    tabla_cal = table((1:n_cfg)', [configs.frac_qrs]', [configs.frac_amp]', ...
        [configs.iqr]', -corr_cfg(:,1), -corr_cfg(:,2), ...
        res_cfg(:,1), res_cfg(:,2), res_cfg(:,3), ...
        res_cfg(:,4), res_cfg(:,5), res_cfg(:,6), res_cfg(:,7), res_cfg(:,8), ...
        'VariableNames', {'Config','frac_qrs','frac_amp_borde','IQR_max_ms', ...
        'Corr_PR_ms','Corr_Dur_ms','Cal_Sens_ubic','Cal_Prec_ubic','Cal_N_ubic', ...
        'Val_Sens_ubic','Val_Prec_ubic','Val_N_ubic','Val_Sesgo_PR','Val_Sesgo_Dur'});

    tabla_cal = sortrows(tabla_cal, {'Cal_Prec_ubic','Cal_Sens_ubic'}, 'descend');
    writetable(tabla_cal, strrep(EV_ARCHIVO, '.csv', '_calibracion.csv'));

    fprintf('\n==================================================\n');
    fprintf('CALIBRACION DE LA UBICACION DE LA P (%s, medicion %s)\n', nom_cal, p.medicion_P);
    fprintf('Calibracion: %d registros | Validacion: %d registros | criterio: %s\n', ...
        nnz(en_cal & validos_r), nnz(~en_cal & validos_r), CAL_CRITERIO);
    fprintf('Corr_* = valor que se SUMA a la medicion (aprendido en calibracion)\n');
    fprintf('==================================================\n\n');
    disp(tabla_cal(1:min(12,height(tabla_cal)), :));

    fprintf('MEJOR COMBINACION (elegida en calibracion) - copiar al bloque de parametros:\n');
    fprintf('  p.frac_qrs           = %.2f;\n', configs(best).frac_qrs);
    fprintf('  p.frac_amp_borde     = %.2f;\n', configs(best).frac_amp);
    fprintf('  p.ubic_max_iqr_PR_ms = %g;\n',   configs(best).iqr);
    fprintf('  p.corr_PR_ms         = %.1f;\n', corr_cfg(best,1));
    fprintf('  p.corr_Dur_ms        = %.1f;\n', corr_cfg(best,2));
    fprintf(['\nDesempeño en VALIDACION (registros no usados para elegirla):\n' ...
             '  Sensibilidad ubicacion: %.1f %%\n  Precision ubicacion   : %.1f %%\n' ...
             '  Registros ubicados    : %d\n' ...
             '  Error PR  : MAE %.1f ms | sesgo %+.1f ms\n' ...
             '  Error dur : MAE %.1f ms | sesgo %+.1f ms\n'], ...
        res_cfg(best,4), res_cfg(best,5), res_cfg(best,6), ...
        res_cfg(best,9), res_cfg(best,7), res_cfg(best,10), res_cfg(best,8));
    fprintf('\nTabla completa: %s\n', strrep(EV_ARCHIVO, '.csv', '_calibracion.csv'));
    fprintf(['Nota: con ~35 registros por mitad, cada porcentaje tiene un margen de ' ...
             '+-15 puntos aprox.;\nlas diferencias menores a eso entre ' ...
             'configuraciones no son significativas.\n']);
end


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function informe_final(T, filtros, semilla, tol_ms)
% Sensibilidad y precision de los detectores de QRS y de onda P, con IC 95 %
% (Wilson), a partir de la tabla de la evaluacion (eval_registros).
%   QRS     : latido a latido, en registros con P (ritmo sinusal).
%   P       : presencia por registro. La precision solo existe si hay
%             registros sin P (si no, no puede haber falsos positivos).
    z = 1.96;
    T.Study_ID = string(T.Study_ID);
    T.P_equipo = logical(T.P_equipo);
    n_conP = numel(unique(T.Study_ID(T.P_equipo)));
    n_sinP = numel(unique(T.Study_ID(~T.P_equipo)));
    nf = numel(filtros);
    R = struct();
    FN_ids = cell(nf,1);
    for f = 1:nf
        t = T(strcmp(T.Filtro, filtros{f}), :);
        % QRS
        q   = t.P_equipo & ~isnan(t.QRS_VP);
        VPq = sum(t.QRS_VP(q)); FPq = sum(t.QRS_FP(q)); FNq = sum(t.QRS_FN(q));
        [R(f).SeQ, R(f).SeQl, R(f).SeQh] = wilson(VPq, VPq + FNq, z);
        [R(f).PrQ, R(f).PrQl, R(f).PrQh] = wilson(VPq, VPq + FPq, z);
        R(f).lat = VPq + FNq; R(f).VPq = VPq; R(f).FNq = FNq; R(f).FPq = FPq;
        % P - presencia
        c1 = string(t.Clase_presencia);
        VP = nnz(c1 == "VP"); FN = nnz(c1 == "FN"); FP = nnz(c1 == "FP");
        [R(f).SeP, R(f).SePl, R(f).SePh] = wilson(VP, VP + FN, z);
        VN = nnz(c1 == "VN");
        [R(f).PrP, R(f).PrPl, R(f).PrPh] = wilson(VP, VP + FP, z);
        [R(f).EsP, R(f).EsPl, R(f).EsPh] = wilson(VN, VN + FP, z);
        R(f).VP = VP; R(f).nP = VP + FN; R(f).FP = FP; R(f).nS = VN + FP;
        FN_ids{f} = t.Study_ID(t.P_equipo & c1 == "FN");
    end

    fmt = @(s, lo, hi) sprintf('%6.2f %% (%6.2f-%6.2f)', s, lo, hi);
    lin = repmat('=', 1, 100);
    fprintf('\n%s\nRESULTADOS  -  %d registros con P  |  %d sin P  |  %s\n%s\n', lin, n_conP, n_sinP, ...
        ternario(semilla == 1, 'registros de AJUSTE', 'registros NUEVOS (validacion)'), lin);

    fprintf('\nDETECTOR DE QRS (latido a latido)\n');
    fprintf('%-12s | %-28s | %-28s | %s\n', 'Filtro', 'Sensibilidad (IC 95%)', 'Precision (IC 95%)', 'Latidos (perdidos / de mas)');
    for f = 1:nf
        fprintf('%-12s | %-28s | %-28s | %d (%d / %d)\n', filtros{f}, ...
            fmt(R(f).SeQ, R(f).SeQl, R(f).SeQh), fmt(R(f).PrQ, R(f).PrQl, R(f).PrQh), ...
            R(f).lat, R(f).FNq, R(f).FPq);
    end

    fprintf('\nDETECTOR DE ONDA P - PRESENCIA (por registro)\n');
    fprintf('%-12s | %-26s | %-26s | %s\n', 'Filtro', 'Sensibilidad (IC 95%)', ...
        'Precision (IC 95%)', 'Con P detect. / Sin P con P detect.');
    for f = 1:nf
        prt = fmt(R(f).PrP, R(f).PrPl, R(f).PrPh);
        if n_sinP == 0, prt = [prt ' (*)']; end
        fprintf('%-12s | %-26s | %-26s | %d de %d / %d de %d\n', filtros{f}, ...
            fmt(R(f).SeP, R(f).SePl, R(f).SePh), prt, ...
            R(f).VP, R(f).nP, R(f).FP, R(f).nS);
    end
    if n_sinP > 0
        fprintf(['Nota: la precision depende de la proporcion de registros con y sin P de la muestra\n' ...
                 '(%d con P y %d sin P).\n'], n_conP, n_sinP);
    end
    if n_sinP == 0
        fprintf(['(*) Solo hay registros con P: no puede haber falsos positivos de presencia,\n' ...
                 '    por lo que la precision de presencia es 100 %% por construccion.\n']);
    end


    fn_todos = FN_ids{1}; fn_alguno = FN_ids{1};
    for f = 2:nf, fn_todos = intersect(fn_todos, FN_ids{f}); fn_alguno = union(fn_alguno, FN_ids{f}); end
    fprintf('\nRegistros con P no detectados: %d por todos los filtros | %d por al menos uno\n', ...
        numel(fn_todos), numel(fn_alguno));
    for f = 1:nf
        fprintf('  %-12s FN (%d): %s\n', filtros{f}, numel(FN_ids{f}), strjoin(FN_ids{f}(:)', ', '));
    end

    % Texto para la tesis
    fprintf('\n%s\nTEXTO PARA LA TESIS\n%s\n', lin, lin);
    fprintf(['Los detectores se evaluaron sobre %d registros con onda P y %d registros sin onda P, ' ...
             'no utilizados durante el ajuste, tomando como referencia las mediciones automaticas ' ...
             'del electrocardiografo incluidas en MIMIC-IV-ECG (machine_measurements). El detector ' ...
             'de QRS se evaluo latido a latido en los registros con onda P.\n'], n_conP, n_sinP);
    for f = 1:nf
        fprintf(['%s: QRS sensibilidad %.2f %% (IC 95 %%: %.2f-%.2f %%) y precision %.2f %% ' ...
                 '(IC 95 %%: %.2f-%.2f %%) sobre %d latidos; onda P sensibilidad de presencia ' ...
                 '%.1f %% (IC 95 %%: %.1f-%.1f %%) y precision %.1f %% (IC 95 %%: %.1f-%.1f %%).\n'], ...
            filtros{f}, R(f).SeQ, R(f).SeQl, R(f).SeQh, R(f).PrQ, R(f).PrQl, R(f).PrQh, R(f).lat, ...
            R(f).SeP, R(f).SePl, R(f).SePh, R(f).PrP, R(f).PrPl, R(f).PrPh);
    end
    if n_sinP == 0
        fprintf(['Dado que la muestra incluye solo registros con onda P, no puede haber falsos ' ...
                 'positivos de presencia: la precision de presencia es 100 %% por construccion y ' ...
                 'no refleja la capacidad del detector de rechazar registros sin onda P.\n']);
    end
end


function [s, lo, hi] = wilson(x, n, z)
% Proporcion en % con intervalo de confianza de Wilson.
    if n == 0, s = NaN; lo = NaN; hi = NaN; return, end
    ph = x/n;
    c  = (ph + z^2/(2*n)) / (1 + z^2/n);
    h  = z*sqrt(ph*(1-ph)/n + z^2/(4*n^2)) / (1 + z^2/n);
    s = 100*ph; lo = 100*(c-h); hi = 100*(c+h);
end


function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end


function [DurP, PR, iqr_PR, n] = medir_P_mediana(rk, fs)
% Duracion de P y PR del registro como MEDIANA de las mediciones
% latido a latido (solo latidos con P detectada). Devuelve ademas el
% rango intercuartil del PR latido a latido (ms) y la cantidad de latidos.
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


function [DurP, PR, iqr_PR, n] = medir_P_mediana_multi(X, r1, fs, p)
% Medicion GLOBAL multiderivacion latido a latido (como el equipo de 12
% derivaciones): en cada latido de la derivacion principal (X(:,1), ya
% analizada en r1) se buscan las P de las demas derivaciones (R a menos
% de 100 ms) y se toma
%   inicio de P   = el mas temprano
%   fin de P      = el mas tardio
%   inicio de QRS = el mas temprano
% descartando derivaciones que se apartan mas de p.multi_tol_ms (P) o
% 20 ms (QRS) de la mediana del latido (si hay >= 3 derivaciones).
% Luego se toma la mediana sobre los latidos.
    DurP = NaN; PR = NaN; iqr_PR = NaN; n = 0;
    nb = numel(r1.R);
    if nb == 0, return, end
    nL  = size(X,2);
    ON  = nan(nb,nL); OFF = nan(nb,nL); QON = nan(nb,nL);
    ON(:,1) = r1.inicio_P(:); OFF(:,1) = r1.fin_P(:); QON(:,1) = r1.qrs_on(:);
    tolR = round(0.100*fs);
    for L = 2:nL
        try
            rL = detectar_onda_P(X(:,L), fs, p);
        catch
            continue
        end
        if isempty(rL.R), continue, end
        for k = 1:nb
            [d, j] = min(abs(rL.R - r1.R(k)));
            if d <= tolR
                ON(k,L) = rL.inicio_P(j); OFF(k,L) = rL.fin_P(j);
                QON(k,L) = rL.qrs_on(j);
            end
        end
    end
    tolP = round(p.multi_tol_ms/1000*fs);
    tolQ = round(0.020*fs);
    dur = nan(nb,1); pr = nan(nb,1);
    for k = 1:nb
        on = ON(k,:); off = OFF(k,:);
        okP = ~isnan(on) & ~isnan(off);
        if ~any(okP), continue, end
        if nnz(okP) >= 3
            okP = okP & abs(on - median(on(okP))) <= tolP ...
                      & abs(off - median(off(okP))) <= tolP;
            if ~any(okP), continue, end
        end
        q = QON(k, ~isnan(QON(k,:)));
        if isempty(q), continue, end
        if numel(q) >= 3
            q_f = q(abs(q - median(q)) <= tolQ);
            if ~isempty(q_f), q = q_f; end
        end
        Pon = min(on(okP)); Poff = max(off(okP)); Qon = min(q);
        if Qon <= Pon || Poff <= Pon, continue, end
        dur(k) = (Poff - Pon)/fs*1000;
        pr(k)  = (Qon  - Pon)/fs*1000;
    end
    ok = ~isnan(dur) & ~isnan(pr);
    n  = nnz(ok);
    if n == 0, return, end
    DurP   = median(dur(ok));
    PR     = median(pr(ok));
    iqr_PR = cuantil_simple(pr(ok), 0.75) - cuantil_simple(pr(ok), 0.25);
end


function q = cuantil_simple(v, pr)
% Cuantil por interpolacion lineal (sin Statistics Toolbox).
    v = sort(v(~isnan(v(:))));
    if isempty(v), q = NaN; return, end
    if numel(v) == 1, q = v; return, end
    pos = 1 + pr*(numel(v) - 1);
    q = interp1(1:numel(v), v, pos);
end


function conf = conf_ubicacion(PR, Dur, N, IQR, min_lat, max_iqr)
% Version vectorial de ubicacion_confiable.
    conf = ~isnan(PR) & ~isnan(Dur) & N >= min_lat;
    if ~isinf(max_iqr)
        conf = conf & ~isnan(IQR) & IQR <= max_iqr;
    end
end


function [Se, Pr] = metricas_ubicacion(t, PR, Dur, conf, tol)
% Sensibilidad y precision de ubicacion por registro.
%   VP : P presente (equipo y detector), ubicada y dentro de la tolerancia
%   mal: P presente y ubicada FUERA de tolerancia (cuenta como FP y FN)
%   FN : P del equipo no detectada, o detectada pero sin ubicar
%   FP : P detectada en un registro sin P
    det = t.P_equipo & t.P_detectada;
    ok  = det & conf & abs(PR - t.PR_equipo_ms) <= tol & ...
                       abs(Dur - t.DurP_equipo_ms) <= tol;
    VP  = nnz(ok);
    mal = nnz(det & conf & ~ok);
    FN  = nnz(t.P_equipo & ~t.P_detectada) + nnz(det & ~conf) + mal;
    FP  = nnz(~t.P_equipo & t.P_detectada) + mal;
    Se  = 100*VP/max(VP+FN,1);
    Pr  = 100*VP/max(VP+FP,1);
end


function ok = ubicacion_confiable(PR, Dur, iqr_PR, n, p)
% La ubicacion se informa solo si hay medicion, suficientes latidos
% y poca dispersion latido a latido del PR.
    ok = ~isnan(PR) && ~isnan(Dur) && n >= p.ubic_min_lat && ...
         (isinf(p.ubic_max_iqr_PR_ms) || (~isnan(iqr_PR) && iqr_PR <= p.ubic_max_iqr_PR_ms));
end


function [DurP, PR] = elegir_medicion(Dp, Pp, Dm, Pm, modo, Dmm, Pmm)
% Combina la medicion del latido promedio (Dp, Pp), la mediana
% latido a latido en II (Dm, Pm) y la mediana latido a latido global
% multiderivacion (Dmm, Pmm) segun el modo elegido.
    if nargin < 6, Dmm = NaN; Pmm = NaN; end
    switch lower(modo)
        case 'promedio'
            DurP = Dp; PR = Pp;
        case 'mediana'
            DurP = Dm; PR = Pm;
        case 'mediana_multi'
            DurP = Dmm; PR = Pmm;
        otherwise                       % 'promedio_o_mediana'
            if ~isnan(Dp) && ~isnan(Pp)
                DurP = Dp; PR = Pp;
            else
                DurP = Dm; PR = Pm;
            end
    end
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
% Para cada frac_max de fm_list:
%   M(a,1) = % de latidos con P, solo derivacion principal (X(:,1))
%   M(a,2) = % de latidos con P, multiderivacion: un latido tiene P si se
%            detecta en la principal o en otra derivacion (R a < 100 ms)
%   M(a,3) = estabilidad del intervalo R - inicio de P (rango intercuartil,
%            ms) en los latidos con P de la derivacion principal
%   M(a,4) = idem, multiderivacion (si II no tiene P se usa la otra)
% En ritmo sinusal la P esta "anclada" al QRS (IQR chico); en FA las
% ondas f caen en cualquier lugar respecto del QRS (IQR grande).
    M = nan(numel(fm_list), 4);
    tol = round(0.100*fs);
    for a = 1:numel(fm_list)
        pa = p; pa.frac_max = fm_list(a);
        r1 = detectar_onda_P(X(:,1), fs, pa);
        n  = numel(r1.Q);
        if n == 0, continue, end
        tieneP = ~isnan(r1.inicio_P);
        rp = (r1.R(:) - r1.inicio_P(:)) / fs * 1000;     % R - inicio P (ms)
        M(a,1) = 100*nnz(tieneP)/n;
        M(a,3) = iqr_ms(rp(tieneP));
        rp_m = rp;
        for L = 2:size(X,2)
            rL = detectar_onda_P(X(:,L), fs, pa);
            okL = find(~isnan(rL.inicio_P));
            if isempty(okL), continue, end
            for k = find(~tieneP)'
                [d, j] = min(abs(rL.R(okL) - r1.R(k)));
                if d <= tol
                    tieneP(k) = true;
                    rp_m(k) = (rL.R(okL(j)) - rL.inicio_P(okL(j))) / fs * 1000;
                end
            end
        end
        M(a,2) = 100*nnz(tieneP)/n;
        M(a,4) = iqr_ms(rp_m(tieneP));
    end
end


function v = iqr_ms(x)
% Rango intercuartil (NaN si hay menos de 3 valores).
    x = x(~isnan(x));
    if numel(x) < 3, v = NaN; return, end
    v = cuantil_simple(x, 0.75) - cuantil_simple(x, 0.25);
end


function canales = canales_multi(nombres, canal_principal, p)
% Indices de columnas: la derivacion principal primero y, si
% p.multi_deriv, las demas derivaciones de p.deriv_multi disponibles.
    canales = canal_principal;
    if ~isfield(p,'multi_deriv') || ~p.multi_deriv, return, end
    nom = strtrim(string(nombres));
    for k = 1:numel(p.deriv_multi)
        c = find(strcmpi(nom, p.deriv_multi{k}), 1);
        if ~isempty(c) && ~ismember(c, canales)
            canales(end+1) = c; %#ok<AGROW>
        end
    end
end


function [DurP, PR, n_lat, n_der] = medir_P_multi(X, R, fs, p)
% Ubica la P sobre el latido promedio de una o varias derivaciones.
% X(:,1) es la derivacion principal. Con varias derivaciones (como el
% equipo): inicio de P = el mas temprano, fin de P = el mas tardio,
% inicio de QRS = el mas temprano, descartando derivaciones cuya P se
% aparta mas de p.multi_tol_ms de la mediana.

    DurP = NaN; PR = NaN; n_lat = 0; n_der = 0;

    if ~isfield(p,'multi_deriv') || ~p.multi_deriv
        X = X(:,1);
    end

    nL  = size(X,2);
    on  = nan(nL,1); off = nan(nL,1); qon = nan(nL,1);
    lim = round(0.150*fs);

    for L = 1:nL
        try
            [lat, a_R, nl] = latido_promedio(X(:,L), R, fs);
        catch
            continue
        end
        if L == 1, n_lat = nl; end

        RRm   = numel(lat);
        rp    = detectar_onda_P(repmat(lat, 8, 1), fs, p);
        R_esp = a_R + 1 + 4*RRm;            % R de la copia central

        [dq, kq] = min(abs(rp.Q - R_esp));
        if isempty(kq) || isnan(dq) || dq > lim, continue, end
        if ~isnan(rp.qrs_on(kq)), qon(L) = rp.qrs_on(kq) - R_esp; end

        k_ok = find(~isnan(rp.inicio_P));
        if isempty(k_ok), continue, end
        [dd, ii] = min(abs(rp.Q(k_ok) - R_esp));
        if dd > lim, continue, end

        on(L)  = rp.inicio_P(k_ok(ii)) - R_esp;
        off(L) = rp.fin_P(k_ok(ii))    - R_esp;
    end

    okP = ~isnan(on);
    n_der = nnz(okP);
    if n_der == 0 || all(isnan(qon)), return, end

    if n_der >= 3
        tol = round(p.multi_tol_ms/1000*fs);
        okP = okP & abs(on  - median(on(okP)))  <= tol ...
                  & abs(off - median(off(okP))) <= tol;
        n_der = nnz(okP);
        if n_der == 0, return, end
    end

    q = qon(~isnan(qon));
    if numel(q) >= 3
        q_f = q(abs(q - median(q)) <= round(0.020*fs));
        if ~isempty(q_f), q = q_f; end      % con un numero par de valores la
    end                                      % mediana puede no tener vecinos

    Pon  = min(on(okP));
    Poff = max(off(okP));
    Qon  = min(q);

    if isempty(Pon) || isempty(Poff) || isempty(Qon)
        return                               % DurP y PR quedan en NaN
    end

    DurP = (Poff - Pon)/fs*1000;
    PR   = (Qon  - Pon)/fs*1000;
end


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