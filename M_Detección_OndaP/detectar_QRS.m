%% DETECCION DE QRS, R Y ONDA Q

function [ubicaciones_R, ubicaciones_Q] = detectar_QRS(senal, fs, mostrar)

% ============================================================
% CONFIGURACION DEL MODO DE EJECUCION
% ============================================================

% Si no se indica mostrar, se muestran los resultados
if nargin < 3
    mostrar = true;
end


% ============================================================
% MODO INDEPENDIENTE
% ============================================================
% Si se ejecuta detectar_QRS sin señal ni fs, se carga el ECG
% desde el servidor y se permite seleccionar Study ID y canal.

if nargin < 2 || isempty(senal) || isempty(fs)

    URL = 'http://localhost:8000';

    if mostrar

        disp('==============================================');
        disp('       DETECCION DE COMPLEJOS QRS');
        disp('==============================================');

    end


    %% Obtener lista de ECG

    try

        respuesta = webread([URL '/lista']);
        ids = respuesta.ids;

        if mostrar

            fprintf( ...
                '\nCantidad de ECG disponibles: %d\n', ...
                respuesta.cantidad);

        end

    catch ME

        error( ...
            'No se pudo conectar con el servidor: %s', ...
            ME.message);

    end


    %% Seleccionar Study ID

    study_id = input( ...
        '\nIngrese el Study ID: ', ...
        's');


    if ~ismember(study_id, ids)

        error( ...
            'El Study ID no se encuentra en la lista.');

    end


    %% Leer ECG

    [ecg, fs, nombres, tiempo] = ...
        leer_ecg_cluster(study_id);


    if mostrar

        fprintf( ...
            '\nECG %s cargado correctamente.\n', ...
            study_id);

        fprintf( ...
            'Frecuencia de muestreo: %.2f Hz\n', ...
            fs);

    end


    %% Mostrar derivaciones

    if mostrar

        fprintf('\nDerivaciones disponibles:\n');

        for k = 1:length(nombres)

            fprintf( ...
                '%d - %s\n', ...
                k, ...
                nombres{k});

        end

    end


    %% Elegir derivacion

    canal = input( ...
        '\nIngrese el numero de la derivacion que desea analizar: ');


    senal = double(ecg(:, canal));

    nombre_canal = nombres{canal};

    senal = senal(:);

    tiempo = (0:length(senal)-1) / fs;


else

    % ========================================================
    % MODO LLAMADO DESDE OTRA FUNCION
    % ========================================================
    % Por ejemplo:
    %
    % [R,Q] = detectar_QRS(senal,fs,false);
    %
    % En este caso NO se pide Study ID ni canal.

    senal = double(senal(:));

    tiempo = (0:length(senal)-1) / fs;

    study_id = '';

    nombre_canal = '';

end


% ============================================================
% PREPROCESAMIENTO PARA RESALTAR EL QRS
% ============================================================

f_low = 5;

f_high = 20;

[b, a] = butter( ...
    3, ...
    [f_low f_high]/(fs/2), ...
    'bandpass');

senal_qrs = filtfilt( ...
    b, ...
    a, ...
    senal);


% ============================================================
% DERIVADA
% ============================================================

derivada = diff(senal_qrs);


% ============================================================
% ELEVAR AL CUADRADO
% ============================================================

senal_cuadrada = derivada .^ 2;


% ============================================================
% INTEGRACION DE VENTANA MOVIL
% ============================================================

ventana = round(0.150 * fs);

senal_integrada = movmean( ...
    senal_cuadrada, ...
    ventana);


% ============================================================
% DETECCION DE CANDIDATOS QRS
% ============================================================

distancia_minima = round(0.250 * fs);

umbral = 0.30 * max(senal_integrada);

[picos_qrs, ubicaciones_qrs] = findpeaks( ...
    senal_integrada, ...
    'MinPeakHeight', umbral, ...
    'MinPeakDistance', distancia_minima);


% ============================================================
% BUSCAR LA UBICACION DEL R
% ============================================================

ubicaciones_R = zeros(size(ubicaciones_qrs));

ventana_R = round(0.100 * fs);


for k = 1:length(ubicaciones_qrs)

    inicio = max( ...
        1, ...
        ubicaciones_qrs(k) - ventana_R);

    fin = min( ...
        length(senal), ...
        ubicaciones_qrs(k) + ventana_R);

    segmento = senal(inicio:fin);


    % Buscar la R como el maximo positivo

    [~, posicion] = max(segmento);

    ubicaciones_R(k) = ...
        inicio + posicion - 1;

end


% Eliminar posibles duplicados

ubicaciones_R = unique(ubicaciones_R);


% ============================================================
% BUSCAR LA ONDA Q A PARTIR DE CADA R
% ============================================================

ventana_Q = round(0.100 * fs);

distancia_minima_Q = round(0.010 * fs);

distancia_maxima_Q = round(0.100 * fs);

ubicaciones_Q = nan(size(ubicaciones_R));


for k = 1:length(ubicaciones_R)

    R = ubicaciones_R(k);


    % --------------------------------------------------------
    % Definir ventana de busqueda
    % --------------------------------------------------------

    inicio_Q = max( ...
        1, ...
        R - ventana_Q);

    fin_Q = R - distancia_minima_Q;


    if fin_Q <= inicio_Q

        continue;

    end


    segmento_Q = senal( ...
        inicio_Q:fin_Q);


    % --------------------------------------------------------
    % Suavizado
    % --------------------------------------------------------

    suavizado = round(0.008 * fs);


    if suavizado < 1

        suavizado = 1;

    end


    segmento_suave = movmean( ...
        segmento_Q, ...
        suavizado);


    % --------------------------------------------------------
    % Linea de base local
    % --------------------------------------------------------

    linea_base = median(segmento_Q);


    % --------------------------------------------------------
    % Buscar minimos locales
    % --------------------------------------------------------

    distancia_minima_pico = ...
        round(0.012 * fs);


    [~, loc_minimos] = findpeaks( ...
        -segmento_suave, ...
        'MinPeakDistance', ...
        distancia_minima_pico);


    if isempty(loc_minimos)

        continue;

    end


    % --------------------------------------------------------
    % Convertir posiciones locales a globales
    % --------------------------------------------------------

    loc_minimos = ...
        loc_minimos + inicio_Q - 1;


    % --------------------------------------------------------
    % Filtrar por distancia respecto de R
    % --------------------------------------------------------

    distancia_R = R - loc_minimos;


    candidatos = loc_minimos( ...
        distancia_R >= distancia_minima_Q & ...
        distancia_R <= distancia_maxima_Q);


    if isempty(candidatos)

        continue;

    end


    % --------------------------------------------------------
    % Evaluar profundidad de las deflexiones
    % --------------------------------------------------------

    amplitudes = senal(candidatos);

    profundidad = ...
        linea_base - amplitudes;


    % --------------------------------------------------------
    % Aceptar Q pequeñas pero realmente negativas
    % --------------------------------------------------------

    amplitud_R = ...
        abs(senal(R) - linea_base);


    umbral_Q = ...
        0.01 * amplitud_R;


    umbral_Q = ...
        max(umbral_Q, 0.002);


    candidatos_validos = candidatos( ...
        profundidad >= umbral_Q);


    % --------------------------------------------------------
    % Si no hay candidatos suficientemente negativos
    % --------------------------------------------------------

    if isempty(candidatos_validos)

        ubicaciones_Q(k) = NaN;

        continue;

    end


    % --------------------------------------------------------
    % Elegir el candidato MAS CERCANO A R
    % --------------------------------------------------------

    distancia_candidatos = ...
        R - candidatos_validos;


    [~, indice_Q] = ...
        min(distancia_candidatos);


    ubicaciones_Q(k) = ...
        candidatos_validos(indice_Q);

end


% ============================================================
% MOSTRAR RESULTADOS
% ============================================================
% TODO lo que genera resultados visibles esta dentro de
% "if mostrar".
%
% Por lo tanto:
%
% detectar_QRS(senal,fs,true)
%
% muestra QRS/R/Q.
%
% detectar_QRS(senal,fs,false)
%
% NO muestra QRS/R/Q.

if mostrar


    %% ========================================================
    % RESULTADOS
    % =========================================================

    fprintf('\n----------------------------------------------\n');

    fprintf( ...
        'QRS detectados: %d\n', ...
        length(ubicaciones_R));

    fprintf('----------------------------------------------\n');


    for k = 1:length(ubicaciones_R)

        if ~isnan(ubicaciones_Q(k)) && ...
                ubicaciones_Q(k) >= 1 && ...
                ubicaciones_Q(k) <= length(tiempo)


            fprintf( ...
                'QRS %d: Q = %.3f s, R = %.3f s | Q-R = %.1f ms\n', ...
                k, ...
                tiempo(ubicaciones_Q(k)), ...
                tiempo(ubicaciones_R(k)), ...
                (ubicaciones_R(k)-ubicaciones_Q(k))/fs*1000);


        else


            fprintf( ...
                'QRS %d: Q no detectada, R = %.3f s\n', ...
                k, ...
                tiempo(ubicaciones_R(k)));


        end

    end


    %% ========================================================
    % GRAFICA DE TODA LA SEÑAL
    % =========================================================

    figure( ...
        'Name', ...
        ['ECG completo - ' study_id ...
         ' - ' nombre_canal], ...
        'NumberTitle', ...
        'off', ...
        'Color', ...
        'white');


    plot( ...
        tiempo, ...
        senal, ...
        'k', ...
        'LineWidth', ...
        1);


    hold on;


    % ---------------------------------------------------------
    % R detectados
    % ---------------------------------------------------------

    plot( ...
        tiempo(ubicaciones_R), ...
        senal(ubicaciones_R), ...
        'ro', ...
        'MarkerFaceColor', ...
        'r', ...
        'MarkerSize', ...
        6);


    % ---------------------------------------------------------
    % Q detectadas
    % ---------------------------------------------------------

    Q_validas = ...
        ubicaciones_Q(~isnan(ubicaciones_Q));


    if ~isempty(Q_validas)

        plot( ...
            tiempo(Q_validas), ...
            senal(Q_validas), ...
            'go', ...
            'MarkerFaceColor', ...
            'g', ...
            'MarkerSize', ...
            6);

    end


    xlabel('Tiempo (s)');

    ylabel('Amplitud (mV)');


    title( ...
        ['ECG completo - QRS, Q y R detectados - ' ...
         study_id ' - ' nombre_canal]);


    if ~isempty(Q_validas)

        legend( ...
            'ECG', ...
            'R detectado', ...
            'Q detectada');

    else

        legend( ...
            'ECG', ...
            'R detectado');

    end


    grid on;

    hold off;


    %% ========================================================
    % GRAFICAS AMPLIADAS DE CADA QRS
    % =========================================================

    fprintf( ...
        '\nGenerando ventanas ampliadas...\n');


    cantidad_mostrar = ...
        min(10, length(ubicaciones_R));


    for k = 1:cantidad_mostrar


        % -----------------------------------------------------
        % Ventana de visualizacion
        % -----------------------------------------------------

        inicio = ...
            ubicaciones_R(k) - round(0.400 * fs);

        fin = ...
            ubicaciones_R(k) + round(0.200 * fs);


        inicio = max(1, inicio);

        fin = min( ...
            length(senal), ...
            fin);


        % -----------------------------------------------------
        % Crear figura
        % -----------------------------------------------------

        figure( ...
            'Name', ...
            ['QRS ' num2str(k) ...
             ' - ECG ' study_id ...
             ' - ' nombre_canal], ...
            'NumberTitle', ...
            'off', ...
            'Color', ...
            'white');


        plot( ...
            tiempo(inicio:fin), ...
            senal(inicio:fin), ...
            'k', ...
            'LineWidth', ...
            1);


        hold on;


        % -----------------------------------------------------
        % R
        % -----------------------------------------------------

        R = ubicaciones_R(k);


        plot( ...
            tiempo(R), ...
            senal(R), ...
            'ro', ...
            'MarkerSize', ...
            8, ...
            'LineWidth', ...
            2, ...
            'MarkerFaceColor', ...
            'r');


        % -----------------------------------------------------
        % Q
        % -----------------------------------------------------

        Q = ubicaciones_Q(k);


        if ~isnan(Q) && ...
                Q >= 1 && ...
                Q <= length(senal)


            plot( ...
                tiempo(Q), ...
                senal(Q), ...
                'go', ...
                'MarkerSize', ...
                8, ...
                'LineWidth', ...
                2, ...
                'MarkerFaceColor', ...
                'g');

        end


        % -----------------------------------------------------
        % Etiquetas
        % -----------------------------------------------------

        xlabel('Tiempo (s)');

        ylabel('Amplitud (mV)');


        title( ...
            ['QRS ' num2str(k) ...
             ' - Q y R detectados']);


        if ~isnan(Q)

            legend( ...
                'ECG', ...
                'R detectado', ...
                'Q detectada');

        else

            legend( ...
                'ECG', ...
                'R detectado');

        end


        grid on;

        hold off;


        % -----------------------------------------------------
        % Informacion
        % -----------------------------------------------------

        if ~isnan(Q)


            fprintf( ...
                'QRS %d: Q = %.3f s | R = %.3f s | Q-R = %.1f ms\n', ...
                k, ...
                tiempo(Q), ...
                tiempo(R), ...
                (R-Q)/fs*1000);


        else


            fprintf( ...
                'QRS %d: Q no detectada | R = %.3f s\n', ...
                k, ...
                tiempo(R));


        end

    end


    fprintf( ...
        '\nSe mostraron %d complejos QRS.\n', ...
        cantidad_mostrar);


    %% ========================================================
    % INFORMACION FINAL
    % =========================================================

    fprintf( ...
        '\nDerivacion analizada: %s\n', ...
        nombre_canal);


    fprintf( ...
        'Cantidad de QRS detectados: %d\n', ...
        length(ubicaciones_R));


    cantidad_Q = ...
        sum(~isnan(ubicaciones_Q));


    fprintf( ...
        'Cantidad de ondas Q detectadas: %d de %d\n', ...
        cantidad_Q, ...
        length(ubicaciones_R));


    if length(ubicaciones_R) > 1

        RR = ...
            diff(ubicaciones_R) / fs;


        fprintf( ...
            'Frecuencia cardiaca promedio: %.1f lpm\n', ...
            60 / mean(RR));

    end

end

end
