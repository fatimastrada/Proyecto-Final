%% VALIDACION RAPIDA DEL DETECTOR DE ONDA P EN LA QT DATABASE (local)
% ==========================================================
% No usa el cluster ni el servidor: descarga a la PC solo unos pocos
% registros de la QT Database (PhysioNet) con ritmo sinusal, ~0.7 MB cada
% uno (unos 10 MB en total), y los guarda en CARPETA_QTDB. Si ya estan
% descargados, no los vuelve a bajar.
%
% La QT Database tiene la onda P y el QRS anotados A MANO latido a latido
% (archivo .q1c), en las mismas 2 derivaciones del registro. Es la base
% donde se evaluo el delineador wavelet de Martinez et al. (2004).
%
% Para cada registro y cada filtro (Butterworth, FIR 301, FIR 501):
%   1) lee la señal (.dat formato 212 + .hea) y las anotaciones (.q1c)
%   2) filtra las 2 derivaciones con filtrar_ecg
%   3) detecta QRS y P en ventanas de 10 s (como los ECG de MIMIC) con el
%      MISMO detector y los MISMOS parametros que prueba_d.m
%   4) empareja cada latido anotado con el detectado (R a < 150 ms)
%
% Metricas latido a latido:
%   - P: sensibilidad (Se) y valor predictivo positivo (P+)
%        VP = P anotada y detectada con pico a menos de TOL_PICO_MS
%   - Error (detectado - anotado), media +- desvio, de inicio P, pico P,
%     fin P e inicio QRS, y % de latidos dentro de +-20 ms
%   - Derivacion 1, derivacion 2 y las 2 combinadas
%
% Requiere filtrar_ecg.m en el path (addpath de la carpeta Filtrado).
% ==========================================================

clear; clc; close all;

addpath('C:\Users\Fatim\Desktop\Facultad\Tesis\codig_tesis\Filtrado');

CARPETA_QTDB = 'C:\Users\Fatim\Desktop\Facultad\Tesis\qtdb';
BASE_URL     = 'https://physionet.org/files/qtdb/1.0.0/';

% Registros con ritmo sinusal (MIT-BIH Arrhythmia y Normal Sinus Rhythm).
% Para ir mas rapido, achicar la lista; para mas estadistica, agregar.
REGISTROS = {'sel100','sel103','sel117','sel123', ...
             'sel16265','sel16272','sel16273','sel16420','sel16483', ...
             'sel16539','sel16773','sel16786','sel16795','sel17453'};

TOL_QRS_MS  = 150;    % emparejamiento latido anotado - latido detectado
TOL_PICO_MS = 100;    % P detectada = VP si su pico esta a menos de esto
TOL_MS      = 20;     % para el "% dentro de tolerancia"
VENTANA_S   = 10;     % la deteccion se hace en ventanas de 10 s

ARCHIVO_SALIDA = 'validacion_qtdb_local.csv';

%% ==========================================================
% PARAMETROS DEL DETECTOR (copiados de prueba_d.m)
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
p.ubic_min_lat       = 3;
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
% DESCARGA (solo lo que falta)
% ==========================================================

if ~exist(CARPETA_QTDB, 'dir'), mkdir(CARPETA_QTDB); end
opc = weboptions('Timeout', 60);

fprintf('Verificando registros en %s ...\n', CARPETA_QTDB);
disponibles = {};
for i_r = 1:numel(REGISTROS)
    id = REGISTROS{i_r};
    ok_id = true;
    for ext = {'.hea', '.dat', '.q1c'}
        destino = fullfile(CARPETA_QTDB, [id ext{1}]);
        if exist(destino, 'file'), continue, end
        try
            websave(destino, [BASE_URL id ext{1}], opc);
        catch ME
            fprintf('  %s%s no se pudo descargar: %s\n', id, ext{1}, ME.message);
            if exist(destino, 'file'), delete(destino); end
            ok_id = false;
            break
        end
    end
    if ok_id, disponibles{end+1} = id; end %#ok<SAGROW>
end
fprintf('Registros disponibles: %d de %d\n\n', numel(disponibles), numel(REGISTROS));
if isempty(disponibles)
    error(['No hay registros. Descargalos a mano desde %s (archivos .hea, ' ...
           '.dat y .q1c) y guardalos en %s'], BASE_URL, CARPETA_QTDB);
end

%% ==========================================================
% PROCESAR
% ==========================================================

nombres_filtro = {'Butterworth', 'FIR 301', 'FIR 501'};
modos = {'Derivacion 1', 'Derivacion 2', '2 derivaciones'};
filas = {};
qrs_tot = zeros(1,3); qrs_ok = zeros(1,3);

for i_r = 1:numel(disponibles)
    id = disponibles{i_r};
    try
        [X, fs, nom_der] = leer_registro_212(fullfile(CARPETA_QTDB, id));
        ref = leer_q1c(fullfile(CARPETA_QTDB, [id '.q1c']), fs);
        n_lat = numel(ref.qrs);
        if n_lat == 0, error('sin latidos anotados'); end

        % Tramo anotado (+-5 s)
        a = max(1, min(ref.qrs) - 5*fs);
        b = min(size(X,1), max(ref.qrs) + 5*fs);
        X = X(a:b, :);
        desplazar = @(v) v - a + 1;
        ref.qrs = desplazar(ref.qrs);  ref.qrs_on = desplazar(ref.qrs_on);
        ref.p_on = desplazar(ref.p_on); ref.p_pico = desplazar(ref.p_pico);
        ref.p_off = desplazar(ref.p_off);

        [f1, f2, f3] = filtrar_ecg(X, fs, '');
        Xf_todos = {f1, f2, f3};

        for f = 1:3
            Xf = Xf_todos{f};
            n_der = size(Xf, 2);
            det = cell(1, n_der);
            for k_d = 1:n_der
                det{k_d} = detectar_por_ventanas(Xf(:,k_d), fs, p, ref, ...
                                                 VENTANA_S, TOL_QRS_MS);
            end
            qrs_tot(f) = qrs_tot(f) + n_lat;
            qrs_ok(f)  = qrs_ok(f)  + nnz(det{1}.qrs);

            % Combinacion: inicio mas temprano / fin mas tardio
            J = @(c) cell2mat(cellfun(@(z) z.(c), det, 'UniformOutput', false));
            C.ok  = any(J('ok'), 2);
            C.on  = min(J('on'),  [], 2);
            C.off = max(J('off'), [], 2);
            C.qon = min(J('qon'), [], 2);
            C.pico = det{1}.pico;
            sinp = isnan(C.pico);
            C.pico(sinp) = det{n_der}.pico(sinp);

            conj = {det{1}, det{n_der}, C};
            for m = 1:numel(modos)
                S = conj{m};
                for k = 1:n_lat
                    filas(end+1,:) = {id, nombres_filtro{f}, modos{m}, k, ...
                        ~isnan(ref.p_pico(k)), ...
                        ~isnan(ref.p_on(k)) && ~isnan(ref.p_off(k)), S.ok(k), ...
                        (S.on(k)   - ref.p_on(k))   / fs*1000, ...
                        (S.pico(k) - ref.p_pico(k)) / fs*1000, ...
                        (S.off(k)  - ref.p_off(k))  / fs*1000, ...
                        (S.qon(k)  - ref.qrs_on(k)) / fs*1000}; %#ok<SAGROW>
                end
            end
        end
        fprintf('[%2d/%d] %-9s | %s / %s | %3d latidos anotados | P anotada en %3d\n', ...
            i_r, numel(disponibles), id, nom_der{1}, nom_der{end}, n_lat, ...
            nnz(~isnan(ref.p_pico)));
    catch ME
        fprintf('[%2d/%d] %-9s omitido: %s (en %s, linea %d)\n', i_r, numel(disponibles), ...
            id, ME.message, ME.stack(1).name, ME.stack(1).line);
    end
end

if isempty(filas), error('No se pudo procesar ningun registro.'); end

T = cell2table(filas, 'VariableNames', {'Registro','Filtro','Modo','Latido', ...
    'P_anotada','Bordes_anotados','P_detectada','Err_Pon_ms','Err_Ppico_ms','Err_Poff_ms','Err_QRSon_ms'});
writetable(T, ARCHIVO_SALIDA);

%% ==========================================================
% METRICAS
% ==========================================================

fprintf('\n==================================================\n');
fprintf('VALIDACION EN LA QT DATABASE (anotacion manual, latido a latido)\n');
fprintf('Latidos evaluados: Butterworth %d | FIR 301 %d | FIR 501 %d (deben ser iguales)\n', qrs_tot);
fprintf('Registros: %d | Latidos anotados: %d | P anotadas: %d\n', ...
    numel(unique(T.Registro)), qrs_tot(1), ...
    nnz(T.P_anotada & strcmp(T.Filtro,'Butterworth') & strcmp(T.Modo,modos{1})));
fprintf('==================================================\n');

ms = @(v) sprintf('%+5.1f +- %4.1f', mean(v,'omitnan'), std(v,'omitnan'));
pct = @(v) 100*mean(abs(v(~isnan(v))) <= TOL_MS);

% DETECCION (latido a latido): P encontrada con el pico a < TOL_PICO_MS
%   del pico marcado por el cardiologo.
% UBICACION (latido a latido): P bien ubicada si ademas el INICIO y el FIN
%   caen a +-TOL_MS de las marcas del cardiologo (mismo criterio que
%   prueba_d.m). Solo latidos con inicio y fin de P anotados.
%   Sensibilidad = P bien ubicadas / P anotadas
%   Precision    = P bien ubicadas / P detectadas (mal ubicadas y P
%                  detectadas donde no hay P cuentan en contra)
res = {};
for f = 1:3
    for m = 1:numel(modos)
        t = T(strcmp(T.Filtro, nombres_filtro{f}) & strcmp(T.Modo, modos{m}), :);
        cerca = abs(t.Err_Ppico_ms) <= TOL_PICO_MS;
        VP = nnz(t.P_anotada & t.P_detectada & cerca);
        FN = nnz(t.P_anotada & ~(t.P_detectada & cerca));
        FP = nnz(t.P_detectada & ~(t.P_anotada & cerca));
        v  = t.P_anotada & t.P_detectada & cerca;

        base  = t.P_anotada & t.Bordes_anotados;
        ok_ub = base & t.P_detectada & cerca & ...
                abs(t.Err_Pon_ms) <= TOL_MS & abs(t.Err_Poff_ms) <= TOL_MS;
        detP  = t.P_detectada & (base | ~t.P_anotada);
        mal   = detP & base & ~ok_ub;
        FPx   = detP & ~t.P_anotada;
        Se_ub = 100*nnz(ok_ub)/max(nnz(base),1);
        Pr_ub = 100*nnz(ok_ub)/max(nnz(ok_ub) + nnz(mal) + nnz(FPx), 1);

        res(end+1,:) = {nombres_filtro{f}, modos{m}, ...
            100*VP/max(VP+FN,1), 100*VP/max(VP+FP,1), Se_ub, Pr_ub, ...
            ms(t.Err_Pon_ms(v)), ms(t.Err_Ppico_ms(v)), ms(t.Err_Poff_ms(v)), ...
            ms(t.Err_QRSon_ms), pct(t.Err_Pon_ms(v)), pct(t.Err_Poff_ms(v))}; %#ok<SAGROW>
    end
end
resumen = cell2table(res, 'VariableNames', {'Filtro','Modo','Se_deteccion_pct', ...
    'Prec_deteccion_pct','Se_ubicacion_pct','Prec_ubicacion_pct', ...
    'Err_Pon_ms','Err_Ppico_ms','Err_Poff_ms','Err_QRSon_ms', ...
    'Pon_dentro_20ms_pct','Poff_dentro_20ms_pct'});
writetable(resumen, strrep(ARCHIVO_SALIDA, '.csv', '_resumen.csv'));

% ---- Tabla 1: sensibilidad y precision ----
fprintf('\nSENSIBILIDAD Y PRECISION (latido a latido, contra el cardiologo)\n');
fprintf('Ubicacion correcta = inicio y fin de P a +-%g ms de la marca\n\n', TOL_MS);
fprintf('%-12s %-15s |  DETECCION DE P          |  UBICACION DE P\n', '', '');
fprintf('%-12s %-15s |  Sensib.     Precision   |  Sensib.     Precision\n', 'Filtro', 'Derivacion');
fprintf('%s\n', repmat('-', 1, 78));
for r_ = 1:size(res,1)
    fprintf('%-12s %-15s |  %6.1f %%    %6.1f %%    |  %6.1f %%    %6.1f %%\n', ...
        res{r_,1}, res{r_,2}, res{r_,3}, res{r_,4}, res{r_,5}, res{r_,6});
    if mod(r_, numel(modos)) == 0 && r_ < size(res,1), fprintf('\n'); end
end

% ---- Tabla 2: error en ms (como en la literatura) ----
fprintf('\nERROR DE UBICACION (detectado - cardiologo, media +- desvio, ms)\n\n');
fprintf('%-12s %-15s | %-15s | %-15s | %-15s\n', 'Filtro', 'Derivacion', ...
    'Inicio P', 'Pico P', 'Fin P');
fprintf('%s\n', repmat('-', 1, 82));
for r_ = 1:size(res,1)
    fprintf('%-12s %-15s | %-15s | %-15s | %-15s\n', res{r_,1}, res{r_,2}, ...
        res{r_,7}, res{r_,8}, res{r_,9});
    if mod(r_, numel(modos)) == 0 && r_ < size(res,1), fprintf('\n'); end
end

fprintf('\nQRS detectados (derivacion 1): Butterworth %.1f %% | FIR 301 %.1f %% | FIR 501 %.1f %%\n', ...
    100*qrs_ok./max(qrs_tot,1));
fprintf(['\nReferencia, Martinez et al. (2004), QT Database (verificar en el articulo):\n' ...
         '  P inicio: Se 98.9 %% | P+ 91.0 %% | error  2.0 +- 14.8 ms\n' ...
         '  P pico  :                       | error  3.6 +- 13.2 ms\n' ...
         '  P fin   : Se 98.8 %% | P+ 91.1 %% | error  1.9 +- 12.8 ms\n' ...
         'Tolerancia CSE (2 desvios aceptables): P inicio 10.2 ms | P fin 12.7 ms\n']);
fprintf(['Nota: casi todos los latidos anotados tienen P, por lo que la precision\n' ...
         'es aproximada (hay pocas oportunidades de falso positivo).\n' ...
         '"2 derivaciones" = inicio mas temprano y fin mas tardio de las dos (el\n' ...
         'cardiologo marco mirando ambas derivaciones a la vez).\n']);
fprintf('Detalle por latido: %s\n', ARCHIVO_SALIDA);


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function D = detectar_por_ventanas(x, fs, p, ref, ventana_s, tol_qrs_ms)
% Detecta en ventanas de ventana_s (paso ventana_s - 1 s) y conserva de
% cada ventana solo los latidos de su parte central, para evitar bordes.
% Devuelve, para cada latido anotado, la P y el inicio de QRS detectados.
    N  = numel(x);
    Lw = round(ventana_s*fs); paso = Lw - round(1*fs); m = round(0.5*fs);
    R = []; Pon = []; Ppk = []; Poff = []; Qon = [];
    ini = 1;
    while true
        fin = min(N, ini + Lw - 1);
        r = detectar_onda_P(x(ini:fin), fs, p);
        lo = ternario(ini == 1, 1, m);
        hi = ternario(fin == N, fin - ini + 1, fin - ini + 1 - m);
        if fin < N, hi = min(hi, paso + m); end
        keep = r.R >= lo & r.R <= hi;
        R    = [R;    r.R(keep)        + ini - 1]; %#ok<AGROW>
        Pon  = [Pon;  r.inicio_P(keep) + ini - 1]; %#ok<AGROW>
        Ppk  = [Ppk;  r.pico_P(keep)   + ini - 1]; %#ok<AGROW>
        Poff = [Poff; r.fin_P(keep)    + ini - 1]; %#ok<AGROW>
        Qon  = [Qon;  r.qrs_on(keep)   + ini - 1]; %#ok<AGROW>
        if fin >= N, break, end
        ini = ini + paso;
    end
    n = numel(ref.qrs);
    D.qrs = false(n,1); D.ok = false(n,1);
    D.on = nan(n,1); D.pico = nan(n,1); D.off = nan(n,1); D.qon = nan(n,1);
    for k = 1:n
        if isempty(R), break, end
        [d, j] = min(abs(R - ref.qrs(k)));
        if d > tol_qrs_ms/1000*fs, continue, end
        D.qrs(k) = true;
        D.qon(k) = Qon(j);
        if ~isnan(Pon(j))
            D.ok(k) = true;
            D.on(k) = Pon(j); D.pico(k) = Ppk(j); D.off(k) = Poff(j);
        end
    end
end


function [X, fs, nombres] = leer_registro_212(base)
% Lee un registro WFDB de formato 212 (2 señales) y lo devuelve en mV.
    txt = strtrim(splitlines(fileread([base '.hea'])));
    txt = txt(~cellfun(@isempty, txt) & ~startsWith(txt, '#'));
    c0  = strsplit(txt{1});
    nsig = str2double(c0{2});
    fs   = str2double(strtok(c0{3}, '/'));
    if nsig ~= 2, error('se esperaban 2 señales (hay %d)', nsig); end
    gan = zeros(1,nsig); base_ad = zeros(1,nsig); nombres = cell(1,nsig);
    for s = 1:nsig
        c = strsplit(txt{1+s});
        if ~strcmp(c{2}, '212'), error('formato %s no soportado', c{2}); end
        % ganancia: "200", "200(0)" o "200(0)/mV"
        g = strtok(c{3}, '/');
        k_par = strfind(g, '(');
        if numel(c) >= 5, base_ad(s) = str2double(c{5}); end
        if ~isempty(k_par)
            base_ad(s) = str2double(g(k_par+1:end-1));
            g = g(1:k_par-1);
        end
        gan(s) = str2double(g);
        if isnan(gan(s)) || gan(s) == 0, gan(s) = 200; end
        if isnan(base_ad(s)), base_ad(s) = 0; end
        if numel(c) >= 9, nombres{s} = strjoin(c(9:end), ' '); else, nombres{s} = sprintf('ECG%d', s); end
    end
    fid = fopen([base '.dat'], 'r');
    b = fread(fid, inf, 'uint8=>double'); fclose(fid);
    b = reshape(b(1:3*floor(numel(b)/3)), 3, []);
    s1 = b(1,:) + 256*mod(b(2,:), 16);
    s2 = b(3,:) + 256*floor(b(2,:)/16);
    s1(s1 >= 2048) = s1(s1 >= 2048) - 4096;
    s2(s2 >= 2048) = s2(s2 >= 2048) - 4096;
    X = [(s1(:) - base_ad(1))/gan(1), (s2(:) - base_ad(2))/gan(2)];
end


function ref = leer_q1c(archivo, fs) %#ok<INUSD>
% Lee anotaciones WFDB (formato MIT) y arma, para cada latido anotado:
% R, inicio de QRS, inicio / pico / fin de P (indices de muestra, 1-based).
% Codigos: latidos 1-13 etc., p = 24, t = 27, '(' = 39, ')' = 40.
    fid = fopen(archivo, 'r');
    b = fread(fid, inf, 'uint8=>double'); fclose(fid);
    t = 0; i = 1; n = numel(b);
    tm = zeros(0,1); cod = zeros(0,1);
    while i + 1 <= n
        w = b(i) + 256*b(i+1); i = i + 2;
        c = floor(w/1024); dt = mod(w, 1024);
        if c == 0 && dt == 0, break, end
        switch c
            case 59                          % SKIP: entero de 32 bits
                hi = b(i) + 256*b(i+1); lo = b(i+2) + 256*b(i+3); i = i + 4;
                v = hi*65536 + lo; if v >= 2^31, v = v - 2^32; end
                t = t + v;
            case {60, 61, 62}                % NUM, SUB, CHN: se ignoran
            case 63                          % AUX: texto, se saltea
                i = i + dt + mod(dt, 2);
            otherwise
                t = t + dt;
                tm(end+1,1) = t + 1; cod(end+1,1) = c; %#ok<AGROW>
        end
    end
    es_latido = ismember(cod, [1:13 16 25 30 31 32 34 35 37 38 41]);
    jb = find(es_latido);
    nb = numel(jb);
    ref.qrs = tm(jb); ref.qrs_on = nan(nb,1);
    ref.p_on = nan(nb,1); ref.p_pico = nan(nb,1); ref.p_off = nan(nb,1);
    for k = 1:nb
        j = jb(k);
        if j > 1 && cod(j-1) == 39, ref.qrs_on(k) = tm(j-1); end
        j0 = 1; if k > 1, j0 = jb(k-1) + 1; end
        jp = find(cod(j0:j-1) == 24, 1, 'last');
        if isempty(jp), continue, end
        jp = j0 + jp - 1;
        ref.p_pico(k) = tm(jp);
        if jp > 1 && cod(jp-1) == 39, ref.p_on(k)  = tm(jp-1); end
        if jp < numel(cod) && cod(jp+1) == 40, ref.p_off(k) = tm(jp+1); end
    end
end


function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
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