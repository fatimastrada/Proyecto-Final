function [ptf_mms, ptf_uVms, prof, dur, a, b, sin_pos] = ptf_v1(s, fs, umbral)
% PTF_V1  Porcion terminal negativa de la onda P en V1.
%   s       onda P en V1 respecto de la isoelectrica (mV)- Es un vector de valores en mV, de la muestra del inicio de la P a la del fin.
%   umbral  profundidad minima (mV) para considerar que existe porcion negativa
%
% La porcion terminal es el tramo continuo por debajo de 0 que contiene el
% minimo posterior al pico positivo. El umbral solo decide si existe; los
% bordes se miden en los cruces por cero (duracion clasica de la PTFV1).
% Si la P en V1 no tiene componente positivo (sin_pos = 1), se mide el
% tramo negativo que contiene el minimo de toda la P: documentar este caso.
%
% Salidas: PTF en mm*s y en uV*ms, profundidad (mV), duracion (ms),
%          indices de inicio y fin dentro de s, y sin_pos.
    ptf_mms = 0; ptf_uVms = 0; prof = 0; dur = 0; a = []; b = [];
    [mx, imx] = max(s); % busca el pico positivo
    sin_pos = double(mx <= umbral); % Si el pico más alto no llega a 0,02 mV, la P no tiene fase positiva, es toda negativa--> sin_pos = 1.
    if sin_pos, ini = 1; else, ini = imx; end
    [mn, i2] = min(s(ini:end)); % busca el punto más bajo
    imn = ini - 1 + i2;
    if mn >= -umbral, return, end % Si el mínimo no baja de −0,02 mV, se considera que no hay porción negativa --> PTFV1 = 0
    a = imn; while a > ini && s(a-1) < 0, a = a - 1; end % bordes de los cruces por cero
    b = imn; while b < numel(s) && s(b+1) < 0, b = b + 1; end % bordes de los cruces por cero
    % Parte del mínimo y camina hacia atrás mientras la señal siga siendo negativa. Se frena justo donde cruza el cero, 
    % y ese es a, el inicio de la fase negativa.
    % Después camina hacia adelante desde el mínimo hasta que la señal deja de ser negativa (o se termina la P). Ese es b, el fin.
    dur  = (b - a + 1) / fs * 1000;           % ms
    prof = -mn;                               % mV
    ptf_mms  = (prof * 10) * (dur / 1000);    % 1 mm = 0,1 mV
    ptf_uVms = (prof * 1000) * dur;
end