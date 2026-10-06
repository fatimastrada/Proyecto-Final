function [ecg_butterworth, ecg_fir301, ecg_fir1001] = ...
    filtrar_ecg(ecg, fs)

% ============================================================
% FILTRO BUTTERWORTH
% ============================================================

fc = 30;

orden_butter = 6;

ecg = double(ecg);


[b_butter, a_butter] = butter( ...
    orden_butter, ...
    fc/(fs/2), ...
    'low');


ecg_butterworth = filtfilt( ...
    b_butter, ...
    a_butter, ...
    ecg);


% ============================================================
% FIR EQUIRIPPLE - 301 COEFICIENTES
% ============================================================

orden_fir301 = 300;

F = [0 30 40 fs/2];

A = [1 1 0 0];

W = [1 1];


b_fir301 = firpm( ...
    orden_fir301, ...
    F/(fs/2), ...
    A, ...
    W);


ecg_fir301 = filtfilt( ...
    b_fir301, ...
    1, ...
    ecg);


% ============================================================
% FIR - 1001 COEFICIENTES
%
% Se utiliza fir1 para evitar problemas de convergencia
% de firpm con órdenes muy elevados.
% ============================================================

orden_fir1001 = 1000;


b_fir1001 = fir1( ...
    orden_fir1001, ...
    30/(fs/2), ...
    'low', ...
    hamming(orden_fir1001 + 1));


ecg_fir1001 = filtfilt( ...
    b_fir1001, ...
    1, ...
    ecg);


end

