function [detalle, escala] = wavelet_manual(senal, fs, nivel)
% WAVELET_MANUAL
% Implementacion simple de una DWT sin Wavelet Toolbox.
%
% Entrada:
%   senal  : señal ECG
%   fs     : frecuencia de muestreo
%   nivel  : nivel de descomposición
%
% Salida:
%   detalle: coeficiente de detalle reconstruido a la frecuencia original
%   escala : escala utilizada
%
% Para detección de onda P se recomienda nivel = 3.

    senal = double(senal(:));

    % Filtros Haar
    % -------------------------------------------------------------
    % Filtro pasa-bajos
    h = [1 1] / sqrt(2);

    % Filtro pasa-altos
    g = [-1 1] / sqrt(2);

    aproximacion = senal;

    % Descomposición
    for k = 1:nivel

        % Convolución
        conv_baja = conv(aproximacion, h, 'same');
        conv_alta = conv(aproximacion, g, 'same');

        % Submuestreo
        aproximacion = conv_baja(1:2:end);

        % Guardamos el detalle del nivel solicitado
        if k == nivel
            detalle_nivel = conv_alta(1:2:end);
        end

    end

    % -------------------------------------------------------------
    % Reconstrucción aproximada del detalle a la longitud original
    %
    % Interpolamos el detalle para volver a tener fs original.
    % -------------------------------------------------------------

    indices_originales = 1:length(senal);

    indices_detalle = linspace(1, length(senal), length(detalle_nivel));

    detalle = interp1( ...
        indices_detalle, ...
        detalle_nivel, ...
        indices_originales, ...
        'linear', ...
        'extrap');

    detalle = detalle(:);

    escala = 2^nivel;
end