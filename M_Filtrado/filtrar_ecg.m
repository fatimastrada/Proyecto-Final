function [ecg_butterworth, ecg_fir301, ecg_fir1001] = ...
    filtrar_ecg(ecg, fs, filtering)

% ============================================================
% FILTRADO ECG
%
% Objetivo:
%   - reducir ruido de alta frecuencia
%   - preservar al máximo la morfología y amplitud de la onda P
%   - comparar diferentes filtros
%   - evitar desplazamiento de fase mediante filtfilt
%
% SALIDAS:
%   ecg_butterworth
%   ecg_fir301
%   ecg_fir1001
% ============================================================


% ============================================================
% PARÁMETROS
% ============================================================

fc_high = 30;       % Frecuencia de corte del pasa-bajos
orden = 6;          % Orden del filtro Butterworth


% ============================================================
% SEÑAL INICIAL
% ============================================================

ecg = double(ecg);


% ============================================================
% FILTRO 1 - BUTTERWORTH
% ============================================================

[b, a] = butter( ...
    orden, ...
    fc_high/(fs/2), ...
    'low');

ecg_butterworth = filtfilt( ...
    b, ...
    a, ...
    ecg);


% ============================================================
% FILTRO 2 - FIR EQUIRIPPLE 301 COEFICIENTES
% ============================================================

N301 = 300;

f = [0 fc_high fc_high+5 fs/2] / (fs/2);
a_f = [1 1 0 0];

b_fir301 = firpm(N301, f, a_f);

ecg_fir301 = filtfilt( ...
    b_fir301, ...
    1, ...
    ecg);


% ============================================================
% FILTRO 3 - FIR EQUIRIPPLE 1001 COEFICIENTES
% ============================================================

N1001 = 1000;

b_fir1001 = firpm(N1001, f, a_f);

ecg_fir1001 = filtfilt( ...
    b_fir1001, ...
    1, ...
    ecg);


% ============================================================
% FIN
% ============================================================

end
