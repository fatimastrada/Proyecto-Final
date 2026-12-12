function [ecg_butterworth, ecg_fir301, ecg_fir501, info] = ...
    filtrar_ecg(ecg, fs, filtering)

% ============================================================
% FILTRADO ECG - ORIENTADO AL ANALISIS DE LA ONDA P
%
% Objetivo:
%   - eliminar las fluctuaciones previas a la onda P
%   - preservar la morfología y amplitud de la onda P
%     (su energía está casi toda por debajo de ~15 Hz)
%   - MINIMIZAR el ringing (Gibbs) alrededor del QRS
%   - comparar diferentes filtros
%   - evitar desplazamiento de fase
%
% Por qué cambian los FIR:
%   Los FIR equiripple (firpm) tenían una transición abrupta
%   (20-35 Hz y 20-28 Hz). Una caída abrupta corta de golpe las
%   componentes rápidas del QRS y genera oscilaciones a ~20 Hz
%   antes y después del complejo (ringing), que caen en el
%   segmento PR. Ahora los FIR tienen una transición SUAVE en
%   forma de coseno elevado, diseñada por muestreo en frecuencia
%   (fir2) con ventana de Blackman. Sobre un QRS sintético, el
%   ringing previo al QRS baja de ~50-65 uV (equiripple) a:
%       FIR 301 (10-40 Hz): ~9 uV
%       FIR 501 (10-35 Hz): ~19 uV
%
% No se corrige la línea de base.
%
% Cómo se evita el desfase:
%   - Butterworth (IIR): filtfilt (doble pasada, fase cero).
%   - FIR (fase LINEAL, coeficientes simétricos): una pasada con
%     filter y compensación exacta del retardo (orden/2 muestras).
%
% ENTRADAS:
%   ecg        vector o matriz [muestras x canales]
%   fs         frecuencia de muestreo (Hz)
%   filtering  (opcional, no se usa) texto de machine_measurements
%
% SALIDAS:
%   ecg_butterworth   Butterworth orden 4, fc = 20 Hz (filtfilt)
%   ecg_fir301        FIR 301 coef., coseno elevado 10-40 Hz
%                     (mínimo ringing)
%   ecg_fir501        FIR 501 coef., coseno elevado 10-35 Hz
%                     (más atenuación en 25-30 Hz, algo más de ringing)
%   info              (opcional) coeficientes y parámetros
% ============================================================


% ============================================================
% PARÁMETROS
% ============================================================

% ----- Butterworth -----
fc_butter = 20;     % Frecuencia de corte (Hz)
orden     = 4;      % Con filtfilt equivale a orden 8.
                    % Ganancia efectiva: 0.996 en 10 Hz, 0.91 en 15 Hz,
                    % -17 dB en 25 Hz, -29 dB en 30 Hz, -66 dB en 50 Hz.

% ----- FIR 301: coseno elevado 10-40 Hz -----
f1_301 = 10;        % ganancia 1 hasta 10 Hz
f2_301 = 40;        % ganancia 0 desde 40 Hz
                    % 0.93 en 15 Hz, -6 dB en 25 Hz, -12 dB en 30 Hz,
                    % > 100 dB de atenuación en 50 y 60 Hz.

% ----- FIR 501: coseno elevado 10-35 Hz -----
f1_501 = 10;        % ganancia 1 hasta 10 Hz
f2_501 = 35;        % ganancia 0 desde 35 Hz
                    % 0.90 en 15 Hz, -9 dB en 25 Hz, -20 dB en 30 Hz,
                    % > 100 dB de atenuación en 50 y 60 Hz.


% ============================================================
% SEÑAL INICIAL
% ============================================================

ecg = double(ecg);

% Rellenar posibles muestras NaN (evita propagación en filter/filtfilt)
if any(~isfinite(ecg(:)))
    ecg = fillmissing(ecg, 'linear');
end


% ============================================================
% FILTRO 1 - BUTTERWORTH
% ============================================================

[b, a] = butter( ...
    orden, ...
    fc_butter/(fs/2), ...
    'low');

ecg_butterworth = filtfilt( ...
    b, ...
    a, ...
    ecg);


% ============================================================
% FILTRO 2 - FIR 301 COEFICIENTES (coseno elevado 10-40 Hz)
% ============================================================

N301 = 300;                          % orden par -> retardo entero (150)

b_fir301 = disenar_fir_coseno(N301, f1_301, f2_301, fs);

ecg_fir301 = aplicar_fir_fase_cero( ...
    b_fir301, ...
    ecg);


% ============================================================
% FILTRO 3 - FIR 501 COEFICIENTES (coseno elevado 10-35 Hz)
% ============================================================

N501 = 500;                          % orden par -> retardo entero (250)

b_fir501 = disenar_fir_coseno(N501, f1_501, f2_501, fs);

ecg_fir501 = aplicar_fir_fase_cero( ...
    b_fir501, ...
    ecg);


% ============================================================
% INFORMACIÓN DE LOS DISEÑOS (salida opcional)
% ============================================================

if nargout > 3

    info.fs = fs;

    info.butter_fc = fc_butter;
    info.butter_orden = orden;
    info.butter_b = b;
    info.butter_a = a;

    info.b_fir301 = b_fir301;
    info.transicion301_Hz = [f1_301 f2_301];

    info.b_fir501 = b_fir501;
    info.transicion501_Hz = [f1_501 f2_501];

end

end   % <-- fin de filtrar_ecg


% ============================================================
% FUNCIÓN LOCAL: FIR PASA-BAJOS CON TRANSICIÓN EN COSENO ELEVADO
% ============================================================
%
% Respuesta deseada:
%   |H(f)| = 1                                   f <= f1
%   |H(f)| = 0.5*(1 + cos(pi*(f-f1)/(f2-f1)))    f1 < f < f2
%   |H(f)| = 0                                   f >= f2
%
% Se diseña por muestreo en frecuencia (fir2) con ventana de
% Blackman. La caída suave, sin escalón, es lo que reduce el
% ringing alrededor del QRS. Los coeficientes son simétricos,
% por lo que el filtro tiene fase lineal.
%
% ============================================================

function b_fir = disenar_fir_coseno(N, f1, f2, fs)

f = linspace(0, fs/2, 1025);

m = zeros(size(f));
m(f <= f1) = 1;

tr = f > f1 & f < f2;
m(tr) = 0.5 * (1 + cos(pi * (f(tr) - f1) / (f2 - f1)));

b_fir = fir2(N, f/(fs/2), m, blackman(N+1));

% Validación: coeficientes finitos y ganancia máxima ~1
H = abs(freqz(b_fir, 1, 8192));

if any(~isfinite(b_fir)) || max(H) > 1.05
    error('El diseño FIR de %d coeficientes no es válido.', N+1);
end

end   % <-- fin de disenar_fir_coseno


% ============================================================
% FUNCIÓN LOCAL: FIR DE UNA PASADA CON COMPENSACIÓN DE RETARDO
% ============================================================
%
% - b debe tener un número IMPAR de coeficientes (orden par),
%   para que el retardo D = (length(b)-1)/2 sea entero.
% - Los extremos se rellenan por reflexión impar para reducir
%   los transitorios de borde.
% - La salida tiene la misma longitud y orientación que la entrada.
%
% ============================================================

function y = aplicar_fir_fase_cero(b, x)

b = b(:);

if mod(length(b),2) == 0
    error('El FIR debe tener un número impar de coeficientes.');
end

D = (length(b)-1)/2;          % retardo en muestras

fila = isrow(x);

if fila
    x = x(:);
end

if size(x,1) <= D + 1
    error(['Señal demasiado corta (%d muestras) para un FIR de ' ...
           '%d coeficientes.'], size(x,1), length(b));
end

y = zeros(size(x));

for c = 1:size(x,2)

    xc = x(:,c);

    xp = [2*xc(1)   - flipud(xc(2:D+1));
          xc;
          2*xc(end) - flipud(xc(end-D:end-1))];

    yp = filter(b, 1, xp);

    y(:,c) = yp(2*D+1:end);

end

if fila
    y = y.';
end

end   % <-- fin de aplicar_fir_fase_cero