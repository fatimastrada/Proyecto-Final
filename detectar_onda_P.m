%% DETECCION ROBUSTA DE ONDA P
% Usa Q como referencia y analiza cada QRS individualmente.
%
% Detecta:
%   - inicio de P
%   - pico de P
%   - final de P
%   - segmento PQ
%
% La deteccion de P utiliza una transformada wavelet
% implementada manualmente, sin Wavelet Toolbox.
%
%% ==========================================================

clear;
clc;
close all;

%% ==========================================================
% CARGAR ECG
% ==========================================================

URL = 'http://localhost:8000';

study_id = input('Ingrese el Study ID: ','s');

[ecg,fs,nombres,tiempo] = leer_ecg_cluster(study_id);

fprintf('\nDerivaciones disponibles:\n');

for i = 1:length(nombres)
    fprintf('%d - %s\n',i,nombres{i});
end

canal = input('\nIngrese la derivacion: ');

senal = double(ecg(:,canal));
senal = senal(:);

tiempo = (0:length(senal)-1)/fs;


%% ==========================================================
% DETECCION QRS
% ==========================================================

[b,a] = butter(3,[5 20]/(fs/2),'bandpass');

senal_qrs = filtfilt(b,a,senal);

derivada = diff(senal_qrs);

cuadrada = derivada.^2;

ventana = round(0.150*fs);

integrada = movmean(cuadrada,ventana);

umbral = 0.30*max(integrada);

[~,loc_qrs] = findpeaks(integrada,...
    'MinPeakHeight',umbral,...
    'MinPeakDistance',round(0.250*fs));


%% ==========================================================
% DETECCION DE R
% ==========================================================

ubicaciones_R = zeros(size(loc_qrs));

for k = 1:length(loc_qrs)

    inicio_R = max(1,loc_qrs(k)-round(0.100*fs));

    fin_R = min(length(senal),...
        loc_qrs(k)+round(0.100*fs));

    [~,pos] = max(abs(senal(inicio_R:fin_R)));

    ubicaciones_R(k) = inicio_R+pos-1;

end


%% ==========================================================
% DETECCION DE Q
% ==========================================================

ubicaciones_Q = nan(size(ubicaciones_R));

for k = 1:length(ubicaciones_R)

    R = ubicaciones_R(k);

    inicio_Q = max(1,R-round(0.120*fs));

    fin_Q = R-round(0.010*fs);

    if fin_Q <= inicio_Q
        continue
    end

    segmento_Q = senal(inicio_Q:fin_Q);

    segmento_Q = movmean( ...
        segmento_Q,...
        round(0.008*fs));

    [~,loc] = findpeaks(-segmento_Q,...
        'MinPeakDistance',round(0.012*fs));

    if isempty(loc)
        continue
    end

    loc = loc+inicio_Q-1;

    distancia_Q = R-loc;

    candidatos = loc( ...
        distancia_Q >= round(0.010*fs) & ...
        distancia_Q <= round(0.120*fs));

    if isempty(candidatos)
        continue
    end

    % Ultima deflexion negativa antes de R
    ubicaciones_Q(k) = candidatos(end);

end


senal = double(ecg(:,canal));
senal = senal(:);

tiempo = (0:length(senal)-1)/fs;


%% ==========================================================
% DETECCION QRS
% ==========================================================

[ubicaciones_R, ubicaciones_Q] = detectar_QRS(senal, fs, false);

%% ==========================================================
% DETECCION DE P
% ==========================================================

inicio_P = nan(size(ubicaciones_Q));
pico_P = nan(size(ubicaciones_Q));
fin_P = nan(size(ubicaciones_Q));

inicio_PQ = nan(size(ubicaciones_Q));
fin_PQ = nan(size(ubicaciones_Q));

% Guardamos tambien la señal wavelet para poder observarla
wavelet_P_total = nan(size(senal));


for k = 1:length(ubicaciones_Q)

    if isnan(ubicaciones_Q(k))
        continue
    end

    Q = ubicaciones_Q(k);


    %% ------------------------------------------------------
    % VENTANA DE BUSQUEDA DE P
    % ------------------------------------------------------

    inicio_ventana = max(1,...
        Q-round(0.300*fs));

    fin_ventana = max(1,...
        Q-round(0.040*fs));

    if fin_ventana <= inicio_ventana
        continue
    end

    segmento = senal(inicio_ventana:fin_ventana);


    %% ------------------------------------------------------
    % SUAVIZADO DE LA SEÑAL ORIGINAL
    % ------------------------------------------------------

    suavizado = movmean( ...
        segmento,...
        round(0.015*fs));


    %% ------------------------------------------------------
    % LINEA ISOELECTRICA DEL SEGMENTO PQ
    % ------------------------------------------------------

    pq_ini = max(inicio_ventana,...
        Q-round(0.040*fs));

    pq_fin_actual = max(inicio_ventana,...
        Q-round(0.020*fs));

    if pq_fin_actual <= pq_ini
        continue
    end

    segmento_PQ = senal(pq_ini:pq_fin_actual);

    linea_iso = median(segmento_PQ);

    inicio_PQ(k) = pq_ini;
    fin_PQ(k) = pq_fin_actual;


    %% ======================================================
    % WAVELET MANUAL
    % ======================================================

    % Nivel 3.
    %
    % La funcion no utiliza wavedec ni wrcoef.
    % Por lo tanto no requiere Wavelet Toolbox.

    [wavelet_segmento,escala_wavelet] = ...
        wavelet_manual(segmento,fs,3);

    % Guardar para visualizacion
    wavelet_P_total( ...
        inicio_ventana:fin_ventana) = ...
        wavelet_segmento;


    %% ------------------------------------------------------
    % NORMALIZACION DE LA SEÑAL WAVELET
    % ------------------------------------------------------

    wavelet_segmento = wavelet_segmento(:);

    % La wavelet puede tener signo contrario dependiendo
    % de la polaridad de la onda P.
    %
    % Por eso analizamos el valor absoluto para encontrar
    % la zona de mayor actividad.

    wavelet_abs = abs(wavelet_segmento);


    %% ======================================================
    % BUSCAR ACTIVIDAD COMPATIBLE CON P
    % ======================================================

    % Suavizado leve del coeficiente wavelet

    wavelet_suave = movmean( ...
        wavelet_abs,...
        round(0.010*fs));


    %% ------------------------------------------------------
    % DESCARTAR ZONA DEMASIADO CERCANA A Q
    % ------------------------------------------------------

    % La onda P debe finalizar antes de Q.
    %
    % Dejamos 40 ms de separación.

    limite_derecho = length(segmento);


    %% ------------------------------------------------------
    % BUSCAR MAXIMO WAVELET
    % ------------------------------------------------------

    [max_wavelet,loc_wavelet] = ...
        max(wavelet_suave(1:limite_derecho));


    %% ------------------------------------------------------
    % VERIFICAR EXISTENCIA DE P
    % ------------------------------------------------------

    umbral_wavelet = ...
        0.20*max(wavelet_suave);

    if max_wavelet < umbral_wavelet
        continue
    end


    %% ======================================================
    % PICO DE P
    % ======================================================

    % El máximo wavelet indica la zona donde existe
    % una variacion importante asociada a la onda P.
    %
    % Sin embargo, el pico final se obtiene sobre la señal
    % ECG original.

    ventana_pico = round(0.040*fs);

    pico_ini = max(1,...
        loc_wavelet-ventana_pico);

    pico_fin = min(length(segmento),...
        loc_wavelet+ventana_pico);

    segmento_pico = suavizado(pico_ini:pico_fin);


    % Buscar desviacion respecto de la linea iso

    distancia_pico = ...
        segmento_pico-linea_iso;

    [maximo,loc_max] = max(distancia_pico);

    [minimo,loc_min] = min(distancia_pico);


    % Determinar polaridad

    if abs(maximo) >= abs(minimo)

        loc_P = pico_ini+loc_max-1;

    else

        loc_P = pico_ini+loc_min-1;

    end


    amplitud_P = ...
        suavizado(loc_P)-linea_iso;


    %% ------------------------------------------------------
    % VERIFICAR QUE EXISTA UNA P
    % ------------------------------------------------------

    umbral_deteccion = ...
        0.15*std(suavizado);

    if abs(amplitud_P) < umbral_deteccion
        continue
    end


    pico = inicio_ventana+loc_P-1;


  %% ======================================================
% DETERMINAR INICIO Y FINAL DE P
% ======================================================

% Amplitud absoluta de la onda P
amplitud_P_abs = abs(amplitud_P);


%% ------------------------------------------------------
% NORMALIZACION DE LA ACTIVIDAD WAVELET
% ------------------------------------------------------

% Actividad de fondo de la wavelet
actividad_base = median(wavelet_suave);

% Actividad máxima asociada a la P
actividad_max = max_wavelet;

% Rango dinámico de la actividad
actividad_rango = actividad_max - actividad_base;

if actividad_rango <= 0
    continue
end


%% ------------------------------------------------------
% UMBRALES ADAPTATIVOS
% ------------------------------------------------------

% Umbral alto:
% identifica la zona claramente perteneciente a P

umbral_alto = ...
    actividad_base + 0.30*actividad_rango;


% Umbral bajo:
% permite extender la detección hacia los bordes

umbral_bajo = ...
    actividad_base + 0.10*actividad_rango;


%% ------------------------------------------------------
% DISTANCIA A LA LINEA ISOELECTRICA
% ------------------------------------------------------

distancia_iso = ...
    abs(suavizado-linea_iso);


% Umbral de proximidad a la línea isoeléctrica.
%
% No debe ser demasiado pequeño porque una P de baja amplitud
% puede no regresar exactamente a la línea.

umbral_iso = ...
    max(0.12*amplitud_P_abs,...
        0.5*std(suavizado));


cerca_iso = ...
    distancia_iso <= umbral_iso;


%% ------------------------------------------------------
% PERSISTENCIA
% ------------------------------------------------------

% Aproximadamente 12 ms

persistencia = max(3,...
    round(0.012*fs));


%% ======================================================
% FINAL DE P
% ======================================================

% Se busca desde el pico hacia Q.

derecha = loc_P:length(suavizado);


actividad_derecha = ...
    wavelet_suave(derecha);


iso_derecha = ...
    cerca_iso(derecha);


%% ------------------------------------------------------
% CONDICION DE FINAL
% ------------------------------------------------------

% Para considerar que terminó la P:
%
% 1) la actividad wavelet debe ser baja
% 2) la señal debe estar próxima a la línea isoeléctrica

condicion_fin = ...
    (actividad_derecha <= umbral_bajo) & ...
    iso_derecha;


%% ------------------------------------------------------
% PERSISTENCIA DEL FINAL
% ------------------------------------------------------

suma_fin = movsum( ...
    double(condicion_fin),...
    [0 persistencia-1]);


candidatos_fin = find( ...
    suma_fin >= persistencia);


%% ------------------------------------------------------
% SELECCION DEL FINAL
% ------------------------------------------------------

if ~isempty(candidatos_fin)

    % Primer punto donde la señal permanece
    % suficientemente cerca de la línea isoeléctrica.

    fin_local = ...
        derecha(candidatos_fin(1));

else

    % --------------------------------------------------
    % RESPALDO
    % --------------------------------------------------

    % Si no se cumple simultáneamente wavelet + iso,
    % utilizar solamente la actividad wavelet.

    condicion_fin_wavelet = ...
        actividad_derecha <= umbral_bajo;


    suma_fin_wavelet = movsum( ...
        double(condicion_fin_wavelet),...
        [0 persistencia-1]);


    candidatos_fin_wavelet = find( ...
        suma_fin_wavelet >= persistencia);


    if ~isempty(candidatos_fin_wavelet)

        fin_local = ...
            derecha(candidatos_fin_wavelet(1));

    else

        % Último respaldo:
        % buscar el mínimo de distancia a la línea iso.

        [~,pos_iso] = ...
            min(distancia_iso(loc_P:end));

        fin_local = ...
            loc_P+pos_iso-1;

    end

end


%% ======================================================
% INICIO DE P
% ======================================================

% Buscar hacia atrás desde el pico.

limite_inicio = max(1,...
    loc_P-round(0.150*fs));


izquierda = ...
    limite_inicio:loc_P;


actividad_izquierda = ...
    wavelet_suave(izquierda);


iso_izquierda = ...
    cerca_iso(izquierda);


%% ------------------------------------------------------
% CONDICION DE ACTIVIDAD
% ------------------------------------------------------

% La actividad debe ser claramente superior al ruido
% para considerarse parte de P.

condicion_inicio = ...
    (actividad_izquierda >= umbral_bajo);


%% ------------------------------------------------------
% PERSISTENCIA
% ------------------------------------------------------

suma_inicio = movsum( ...
    double(condicion_inicio),...
    [persistencia-1 0]);


candidatos_inicio = find( ...
    suma_inicio >= persistencia);


%% ------------------------------------------------------
% SELECCION DEL INICIO
% ------------------------------------------------------

if ~isempty(candidatos_inicio)

    % Primera zona estable de actividad asociada a P.

    indice_inicio_actividad = ...
        izquierda(candidatos_inicio(1));


    % --------------------------------------------------
    % BUSCAR EL BORDE REAL HACIA ATRAS
    % --------------------------------------------------

    indices_anteriores = ...
        limite_inicio:indice_inicio_actividad;


    actividad_anterior = ...
        wavelet_suave(indices_anteriores);


    iso_anterior = ...
        cerca_iso(indices_anteriores);


    % Para el inicio se busca el último punto hacia atrás
    % donde todavía estamos cerca de la línea isoeléctrica.

    condicion_borde_inicio = ...
        (actividad_anterior <= umbral_bajo) & ...
        iso_anterior;


    suma_borde_inicio = movsum( ...
        double(condicion_borde_inicio),...
        [persistencia-1 0]);


    candidatos_borde_inicio = find( ...
        suma_borde_inicio >= persistencia);


    if ~isempty(candidatos_borde_inicio)

        % Elegimos el candidato más cercano a la actividad
        % de la P.

        ini = ...
            indices_anteriores( ...
            candidatos_borde_inicio(end));

    else

        % Respaldo: usar directamente el primer punto
        % de actividad persistente.

        ini = ...
            indice_inicio_actividad;

    end

else

    %% --------------------------------------------------
    % RESPALDO PARA EL INICIO
    %% --------------------------------------------------

    % Umbral todavía más bajo

    umbral_respaldo = ...
        actividad_base + ...
        0.05*actividad_rango;


    condicion_respaldo = ...
        actividad_izquierda >= umbral_respaldo;


    suma_respaldo = movsum( ...
        double(condicion_respaldo),...
        [persistencia-1 0]);


    candidatos_respaldo = find( ...
        suma_respaldo >= persistencia);


    if ~isempty(candidatos_respaldo)

        ini = ...
            izquierda(candidatos_respaldo(1));

    else

        ini = NaN;

    end

end


%% ======================================================
% REFINAMIENTO DEL INICIO
% ======================================================

if ~isnan(ini)

    % Buscar hacia adelante desde el inicio detectado
    % hasta encontrar el primer punto donde la señal
    % realmente comienza a separarse de la línea iso.

    limite_refinamiento = ...
        min(loc_P,ini+round(0.030*fs));


    candidatos_refinamiento = ...
        ini:limite_refinamiento;


    distancia_refinamiento = ...
        distancia_iso(candidatos_refinamiento);


    % El inicio no debe estar exactamente sobre la línea
    % durante demasiado tiempo.

    umbral_refinamiento = ...
        0.08*amplitud_P_abs;


    indice_valido = find( ...
        distancia_refinamiento >= ...
        umbral_refinamiento,...
        1,...
        'first');


    if ~isempty(indice_valido)

        ini = ...
            candidatos_refinamiento(indice_valido);

    end

end


%% ======================================================
% VALIDACIONES FINALES
% ======================================================

if isnan(ini)

    continue

end


% La P no puede durar menos de aproximadamente 30 ms.

duracion_minima_P = ...
    round(0.030*fs);


% La P no debería superar aproximadamente 150 ms.

duracion_maxima_P = ...
    round(0.150*fs);


% ------------------------------------------------------
% Duración mínima
% ------------------------------------------------------

if (loc_P-ini) < duracion_minima_P

    ini = ...
        max(1,...
        loc_P-duracion_minima_P);

end


% ------------------------------------------------------
% Duración máxima
% ------------------------------------------------------

if (loc_P-ini) > duracion_maxima_P

    ini = ...
        loc_P-duracion_maxima_P;

end


% ------------------------------------------------------
% Validar final
% ------------------------------------------------------

if (fin_local-loc_P) < duracion_minima_P

    fin_local = ...
        min(length(suavizado),...
        loc_P+duracion_minima_P);

end


% No permitir que el final llegue al final de la ventana.

fin_local = ...
    min(fin_local,length(suavizado));


% ------------------------------------------------------
% Orden lógico
% ------------------------------------------------------

if ini >= loc_P
    continue
end


if fin_local <= loc_P
    continue
end
    %% ======================================================
    % GUARDAR RESULTADOS
    % ======================================================

    inicio_P(k) = ...
        inicio_ventana+ini-1;

    pico_P(k) = ...
        pico;

    fin_P(k) = ...
        inicio_ventana+fin_local-1;

end


%% ==========================================================
% MOSTRAR RESULTADOS
% ==========================================================

fprintf('\n============================================\n');
fprintf('RESULTADOS\n');
fprintf('============================================\n');

for k = 1:length(ubicaciones_Q)

    if ~isnan(inicio_P(k))

        duracion_P = ...
            (fin_P(k)-inicio_P(k))/fs*1000;

        intervalo_PQ = ...
            (ubicaciones_Q(k)-fin_P(k))/fs*1000;


        fprintf(['QRS %d: ' ...
            'P inicio = %.3f s | ' ...
            'P pico = %.3f s | ' ...
            'P fin = %.3f s | ' ...
            'Duracion P = %.1f ms | ' ...
            'PQ = %.1f ms\n'],...
            k,...
            tiempo(inicio_P(k)),...
            tiempo(pico_P(k)),...
            tiempo(fin_P(k)),...
            duracion_P,...
            intervalo_PQ);

    end

end


%% ==========================================================
% GRAFICAS INDIVIDUALES
% ==========================================================

for k = 1:length(ubicaciones_Q)

    if isnan(inicio_P(k))
        continue
    end

    Q = ubicaciones_Q(k);

    ini_graf = max(1,...
        Q-round(0.400*fs));

    fin_graf = min(length(senal),...
        Q+round(0.150*fs));


    figure( ...
        'Name',['QRS ' num2str(k) ' - Onda P'],...
        'NumberTitle','off',...
        'Color','white');


    %% ECG

    plot( ...
        tiempo(ini_graf:fin_graf),...
        senal(ini_graf:fin_graf),...
        'k',...
        'LineWidth',1.2);

    hold on;


    %% Linea isoelectrica PQ

    plot( ...
        tiempo(inicio_PQ(k):fin_PQ(k)),...
        linea_iso*ones(1,...
        fin_PQ(k)-inicio_PQ(k)+1),...
        'b',...
        'LineWidth',2);


    %% Inicio P

    plot( ...
        tiempo(inicio_P(k)),...
        senal(inicio_P(k)),...
        'mo',...
        'MarkerFaceColor','m',...
        'MarkerSize',7);


    %% Pico P

    plot( ...
        tiempo(pico_P(k)),...
        senal(pico_P(k)),...
        'bo',...
        'MarkerFaceColor','b',...
        'MarkerSize',7);


    %% Fin P

    plot( ...
        tiempo(fin_P(k)),...
        senal(fin_P(k)),...
        'co',...
        'MarkerFaceColor','c',...
        'MarkerSize',7);


    %% Q

    plot( ...
        tiempo(Q),...
        senal(Q),...
        'go',...
        'MarkerFaceColor','g',...
        'MarkerSize',7);


    %% Limites de P

    xline( ...
        tiempo(inicio_P(k)),...
        'm--');

    xline( ...
        tiempo(fin_P(k)),...
        'c--');


    xlabel('Tiempo (s)');
    ylabel('Amplitud (mV)');

    title([ ...
        'QRS ' num2str(k) ...
        ' - Inicio, pico y final de onda P']);


    legend( ...
        'ECG',...
        'Linea iso PQ',...
        'Inicio P',...
        'Pico P',...
        'Fin P',...
        'Q');


    grid on;

    hold off;

end


%% ==========================================================
% FUNCION WAVELET MANUAL
% ==========================================================
%
% Esta funcion reemplaza:
%
%   wavedec()
%   wrcoef()
%
% y NO requiere Wavelet Toolbox.
%
% Se utiliza una descomposicion wavelet Haar.
%
% Nivel 3:
%
%       ECG
%        |
%        v
%      Nivel 1
%        |
%        v
%      Nivel 2
%        |
%        v
%      Nivel 3
%
% El detalle de nivel 3 se interpola nuevamente a la
% frecuencia original para poder compararlo con el ECG.
%
%% ==========================================================

function [detalle,escala] = wavelet_manual(senal,fs,nivel)

    % Convertir a vector columna

    senal = double(senal(:));


    % -------------------------------------------------------
    % Filtros Haar
    % -------------------------------------------------------

    h = [1 1]/sqrt(2);

    g = [-1 1]/sqrt(2);


    % -------------------------------------------------------
    % Inicializar
    % -------------------------------------------------------

    aproximacion = senal;

    detalle_nivel = [];


    % -------------------------------------------------------
    % Descomposicion
    % -------------------------------------------------------

    for n = 1:nivel

        % Filtrado pasa-bajos

        baja = conv( ...
            aproximacion,...
            h,...
            'same');


        % Filtrado pasa-altos

        alta = conv( ...
            aproximacion,...
            g,...
            'same');


        % Submuestreo

        aproximacion = ...
            baja(1:2:end);


        % Guardar detalle del nivel solicitado

        if n == nivel

            detalle_nivel = ...
                alta(1:2:end);

        end

    end


    % -------------------------------------------------------
    % Reconstruccion a longitud original
    % -------------------------------------------------------

    if isempty(detalle_nivel)

        detalle = zeros(size(senal));

        escala = 2^nivel;

        return

    end


    indices_originales = ...
        1:length(senal);


    indices_detalle = ...
        linspace( ...
        1,...
        length(senal),...
        length(detalle_nivel));


    detalle = interp1( ...
        indices_detalle,...
        detalle_nivel,...
        indices_originales,...
        'linear',...
        'extrap');


    detalle = detalle(:);


    % -------------------------------------------------------
    % Escala temporal
    % -------------------------------------------------------

    escala = 2^nivel;

end