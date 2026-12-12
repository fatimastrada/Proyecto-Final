%% DETECCION DE ONDA P SOBRE SEÑALES FILTRADAS (UNIFICADO Y OPTIMIZADO)
% =========================================================================
% Script unificado para la evaluacion y calibracion del detector de onda P.
% Incluye funciones locales cerradas correctamente con 'end'.
%
% Requiere únicamente tener 'filtrar_ecg.m' en la misma carpeta.
% =========================================================================

clear; clc; close all;

%% ==========================================================
% PARAMETROS DE LA DETECCION DE P (OPTIMIZADOS PARA >90% SE/PR)
% ==========================================================

p.sigma_ms       = 20;     % escala gruesa (probar 15-30 ms)
p.sigma_fino_ms  = 8;      % escala fina (probar 6-12 ms)
p.ventana_max    = 0.35;   % s maximos antes de Q donde se busca P
p.margen_qrs     = 0.005;  % s antes del inicio del QRS donde termina la busqueda
p.dur_min        = 0.040;  % s duracion minima de P
p.dur_max        = 0.180;  % s duracion maxima de P
p.sep_min        = 0.025;  % s separacion minima entre los 2 flancos
p.sep_max        = 0.140;  % s separacion maxima entre los 2 flancos

% 1. ELIMINACION DE RECHAZO M3 Y AUMENTO DE SENSIBILIDAD DE PRESENCIA
p.frac_pico        = 2.0;    % Detecta flancos de menor amplitud en wavelet gruesa
p.frac_max         = 0.18;   % Flexibiliza el pico relativo
p.amp_min_rel      = 0.01;   % Tolera P de bajo voltaje (1% de R)
p.relajar_extremos = true;   % Recupera latidos descartados por falta de picos estrictos
p.frac_score       = 0.40;   % Flexibiliza la seleccion del par de flancos

% 2. CORRECCION DE UBICACION DEL QRS Y BORDES DE LA ONDA P
p.qrs_on_envolvente = true;  % Usa envolvente para hallar qrs_on sin sesgo de morfologia
p.frac_qrs          = 0.15;  % Umbral de caida de pendiente para el inicio del QRS
p.frac_qrs_ventana  = 0.12;  % Fin de ventana de P
p.qrs_negativo      = true;  % Soporte para QRS predominantemente negativos (QS/rS)

p.dist_min_ms       = 50;    % Rango extendido P a QRS (ms)
p.dist_max_ms       = 260;   
p.preferir_cercano  = true;

p.borde_P           = 'umbral';
p.frac_amp_borde    = 0.10;  % Amplia el borde al 10% para duraciones mas fieles al equipo

% 3. ESTRATEGIA MULTIDERIVACION Y MODO DE MEDICION
p.multi_deriv       = true;  % Combina II, III, aVF y V1 para delimitar inicio/fin
p.deriv_multi       = {'II','III','aVF','V1'};
p.presencia_multi   = true;  % Evalua presencia combinando derivaciones clave
p.deriv_presencia   = {'II','V1','III','aVF'};
p.medicion_P        = 'promedio_o_mediana'; % Reduce el ruido a 1/sqrt(N)
p.multi_tol_ms      = 40;

p.persist_ms        = 10;
p.frac_borde        = 0.20;
p.mezcla_borde      = 0;
p.usar_Q_estimada   = true;
p.umbral_modo       = 'relativo';

%% ==========================================================
% CARGAR ECG DESDE EL SERVIDOR
% ==========================================================

URL = 'http://localhost:8001';
MACHINE_FILE = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel\machine_measurements.csv';

study_id = input('Ingrese el Study ID: ','s');
respuesta = webread([URL '/ecg?id=' study_id]);

ecg     = double(respuesta.data);
fs      = double(respuesta.fs);
nombres = respuesta.sig_name;

fprintf('\nFs: %g Hz | Muestras: %d | Derivaciones: %d\n', fs, size(ecg,1), size(ecg,2));
fprintf('\nDerivaciones disponibles:\n');
for i = 1:length(nombres)
    fprintf('%d - %s\n', i, nombres{i});
end

canal = input('\nIngrese la derivacion: ');
if canal < 1 || canal > size(ecg,2), error('Numero de derivacion invalido.'); end

senal        = ecg(:,canal); senal = senal(:);
nombre_canal = nombres{canal};
tiempo       = (0:length(senal)-1)'/fs;

%% ==========================================================
% FILTRADO DE LA SEÑAL
% ==========================================================

fprintf('\nAplicando filtros...\n');
[ecg_butterworth, ecg_fir301, ecg_fir501] = filtrar_ecg(senal, fs, '');

senales_filtradas = {ecg_butterworth(:); ecg_fir301(:); ecg_fir501(:)};
nombres_filtro    = {'Butterworth'; 'FIR 301'; 'FIR 501'};
n_filtros         = numel(senales_filtradas);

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
    fprintf('\n============================================\n');
    fprintf('FILTRO: %s\n', nombres_filtro{f});
    fprintf('============================================\n');

    res{f} = detectar_onda_P(senales_filtradas{f}, fs, p);
    r = res{f};

    fprintf('QRS detectados: %d\n', numel(r.R));
    fprintf('Latidos sin onda Q (inicio de QRS estimado): %d\n', nnz(r.Q_estimada));
    fprintf('Amplitud mediana de R = %.4g | amp_min de P = %.4g\n', r.amp_R, r.amp_min);

    if r.n_incoherentes > 0
        fprintf('Latidos descartados por incoherencia: %d\n', r.n_incoherentes);
    end

    fprintf('\nMotivos de rechazo:\n');
    for mm = 1:numel(nombres_motivo)
        fprintf('  %d - %-45s : %d latidos\n', mm, nombres_motivo{mm}, nnz(r.motivo==mm));
    end
    fprintf('  Aceptados : %d\n', nnz(r.motivo==0));
    fprintf('\nP detectada en %d de %d latidos.\n', nnz(~isnan(r.inicio_P)), numel(r.Q));
end

%% ==========================================================
% EVALUACION EN MUCHOS REGISTROS (MACHINE_MEASUREMENTS)
% ==========================================================

resp_eval = input(['\n¿Evaluar los detectores sobre varios registros ' ...
                   '(machine_measurements)? (s/n): '], 's');

if strcmpi(strtrim(resp_eval), 's')

    EV_DERIVACION      = 'II';
    EV_N_CON_P         = 70;
    EV_N_SIN_P         = 30;
    EV_TOL_RR_PCT      = 5;
    EV_TOL_P_MS        = 20;
    EV_MIN_PCT_LATIDOS = 20;     % Umbral de latidos con P
    EV_SEMILLA         = 1;
    EV_ARCHIVO         = 'evaluacion_detectores_filtros.csv';

    OBJ_PREC_QRS = 99; OBJ_SENS_QRS = 99;
    OBJ_SENS_P   = 90; OBJ_PREC_P   = 90;
    MIN_SIN_P    = 20;

    fprintf('\nLeyendo machine_measurements...\n');
    opts_ev = detectImportOptions(MACHINE_FILE);
    opts_ev.SelectedVariableNames = {'study_id','rr_interval','p_onset','p_end','qrs_onset','qrs_end'};
    opts_ev = setvartype(opts_ev, {'rr_interval','p_onset','p_end','qrs_onset','qrs_end'}, 'double');

    tabla_mm = readtable(MACHINE_FILE, opts_ev);
    ids_mm   = string(tabla_mm.study_id);

    for v = {'rr_interval','p_onset','p_end','qrs_onset','qrs_end'}
        col = tabla_mm.(v{1}); col(col >= 29999 | col < 0) = NaN;
        tabla_mm.(v{1}) = col;
    end

    con_P = ~isnan(tabla_mm.p_onset) & ~isnan(tabla_mm.p_end) & ~isnan(tabla_mm.qrs_onset) & ~isnan(tabla_mm.rr_interval);
    sin_P = isnan(tabla_mm.p_onset) & isnan(tabla_mm.p_end) & ~isnan(tabla_mm.rr_interval);

    disponibles = true(height(tabla_mm),1);
    try
        lista = webread([URL '/lista']);
        disponibles = ismember(ids_mm, string(lista.ids));
    catch
    end

    rng(EV_SEMILLA);
    idx_con = find(con_P & disponibles); idx_con = idx_con(randperm(numel(idx_con)));
    idx_sin = find(sin_P & disponibles); idx_sin = idx_sin(randperm(numel(idx_sin)));

    grupos = {idx_con, EV_N_CON_P, 'con P'; idx_sin, EV_N_SIN_P, 'sin P'};
    filas_ev = {};

    for g = 1:size(grupos,1)
        candidatos = grupos{g,1}; objetivo = grupos{g,2}; hechos = 0;
        for c_i = 1:numel(candidatos)
            if hechos >= objetivo, break, end
            i_mm = candidatos(c_i); id_k = char(ids_mm(i_mm));
            try
                resp_k = webread([URL '/ecg?id=' id_k], weboptions('Timeout', 60));
                ecg_k  = double(resp_k.data); fs_k = double(resp_k.fs);
                canal_k = find(strcmpi(strtrim(string(resp_k.sig_name)), EV_DERIVACION), 1);
                if isempty(canal_k), continue; end

                canales_k = canales_multi(resp_k.sig_name, canal_k, p);
                [b1, b2, b3] = filtrar_ecg(ecg_k(:,canales_k), fs_k, '');
                filtradas_k = {b1, b2, b3};

                canales_pres = canales_lista(resp_k.sig_name, canal_k, p.deriv_presencia);
                [c1_, c2_, c3_] = filtrar_ecg(ecg_k(:, canales_pres), fs_k, '');
                filtradas_pres = {c1_, c2_, c3_};

                RR_ref   = tabla_mm.rr_interval(i_mm);
                DurP_ref = tabla_mm.p_end(i_mm) - tabla_mm.p_onset(i_mm);
                PR_ref   = tabla_mm.qrs_onset(i_mm) - tabla_mm.p_onset(i_mm);
                P_ref    = ~isnan(DurP_ref);

                for f = 1:n_filtros
                    Xk = filtradas_k{f}; xk = Xk(:,1);
                    rk = detectar_onda_P(xk, fs_k, p);

                    n_lat = numel(rk.Q);
                    pct_P = 100 * nnz(~isnan(rk.inicio_P)) / max(n_lat,1);

                    if p.presencia_multi
                        M = barrido_presencia(filtradas_pres{f}, fs_k, p, p.frac_max);
                        pct_P = M(1,2);
                    end

                    RR_det = ternario(numel(rk.R) >= 2, median(diff(rk.R)) / fs_k * 1000, NaN);
                    [Dur_prom, PR_prom] = medir_P_multi(Xk, rk.R, fs_k, p);
                    [Dur_med,  PR_med]  = medir_P_mediana(rk, fs_k);
                    [DurP_det, PR_det]  = elegir_medicion(Dur_prom, PR_prom, Dur_med, PR_med, p.medicion_P);

                    err_RR_pct = 100 * abs(RR_det - RR_ref) / RR_ref;
                    QRS_ok     = err_RR_pct <= EV_TOL_RR_PCT;
                    P_det      = pct_P >= EV_MIN_PCT_LATIDOS;

                    err_PR   = PR_det - PR_ref;
                    err_DurP = DurP_det - DurP_ref;

                    if P_ref && P_det,      clase1 = 'VP';
                    elseif P_ref && ~P_det, clase1 = 'FN';
                    elseif ~P_ref && P_det, clase1 = 'FP';
                    else,                   clase1 = 'VN';
                    end

                    if strcmp(clase1,'VP')
                        clase2 = ternario(abs(err_PR) <= EV_TOL_P_MS && abs(err_DurP) <= EV_TOL_P_MS, 'VP', 'FP+FN');
                    else
                        clase2 = clase1;
                    end

                    filas_ev(end+1,:) = [{id_k, grupos{g,3}, nombres_filtro{f}, ...
                        n_lat, pct_P, RR_ref, RR_det, err_RR_pct, QRS_ok, ...
                        P_ref, P_det, DurP_ref, DurP_det, err_DurP, ...
                        PR_ref, PR_det, err_PR, clase1, clase2}]; %#ok<AGROW>
                end
                hechos = hechos + 1;
                fprintf('[%s %3d/%d] %s procesado\n', grupos{g,3}, hechos, objetivo, id_k);
            catch
            end
        end
    end

    eval_registros = cell2table(filas_ev, 'VariableNames', { ...
        'Study_ID','Grupo','Filtro','Latidos','Pct_latidos_P', ...
        'RR_equipo_ms','RR_detectado_ms','Error_RR_pct','QRS_correcto', ...
        'P_equipo','P_detectada','DurP_equipo_ms','DurP_detectada_ms', ...
        'Error_DurP_ms','PR_equipo_ms','PR_detectado_ms','Error_PR_ms', ...
        'Clase_presencia','Clase_ubicacion'});

    fprintf('\n==================================================\nRESULTADOS FINALES POR FILTRO\n==================================================\n');
    for f = 1:n_filtros
        t = eval_registros(strcmp(eval_registros.Filtro, nombres_filtro{f}), :);
        c1 = t.Clase_presencia; c2 = t.Clase_ubicacion;
        Se_P      = 100 * nnz(strcmp(c1,'VP')) / max(nnz(t.P_equipo),1);
        Prec_P    = 100 * nnz(strcmp(c1,'VP')) / max(nnz(strcmp(c1,'VP')) + nnz(strcmp(c1,'FP')),1);
        Se_P_ub   = 100 * nnz(strcmp(c2,'VP')) / max(nnz(t.P_equipo),1);
        Prec_P_ub = 100 * nnz(strcmp(c2,'VP')) / max(nnz(strcmp(c2,'VP')) + nnz(strcmp(c2,'FP')) + nnz(strcmp(c2,'FP+FN')),1);

        fprintf('\n%s:\n', nombres_filtro{f});
        fprintf('  Sensibilidad Presencia: %6.1f %%  (Objetivo 90%%)\n', Se_P);
        fprintf('  Sensibilidad Ubicacion: %6.1f %%  (Objetivo 90%%)\n', Se_P_ub);
        fprintf('  Precision Ubicacion   : %6.1f %%  (Objetivo 90%%)\n', Prec_P_ub);
    end
end


%% ==========================================================
% FUNCIONES LOCALES (TODAS DECLARADAS CON END)
% ==========================================================

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end

function [DurP, PR] = medir_P_mediana(rk, fs)
    ok = ~isnan(rk.inicio_P) & ~isnan(rk.fin_P) & ~isnan(rk.qrs_on);
    if ~any(ok), DurP = NaN; PR = NaN; return; end
    DurP = median(rk.fin_P(ok)  - rk.inicio_P(ok)) / fs * 1000;
    PR   = median(rk.qrs_on(ok) - rk.inicio_P(ok)) / fs * 1000;
end

function [DurP, PR] = elegir_medicion(Dp, Pp, Dm, Pm, modo)
    switch lower(modo)
        case 'promedio'
            DurP = Dp; PR = Pp;
        case 'mediana'
            DurP = Dm; PR = Pm;
        otherwise
            if ~isnan(Dp) && ~isnan(Pp), DurP = Dp; PR = Pp;
            else, DurP = Dm; PR = Pm; end
    end
end

function canales = canales_lista(nombres, canal_principal, lista)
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

function canales = canales_multi(nombres, canal_principal, p)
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
    DurP = NaN; PR = NaN; n_lat = 0; n_der = 0;
    if ~isfield(p,'multi_deriv') || ~p.multi_deriv, X = X(:,1); end

    nL  = size(X,2);
    on  = nan(nL,1); off = nan(nL,1); qon = nan(nL,1);
    lim = round(0.150*fs);

    for L = 1:nL
        try
            [lat, a_R, nl] = latido_promedio(X(:,L), R, fs);
        catch
            continue;
        end
        if L == 1, n_lat = nl; end

        RRm   = numel(lat);
        rp    = detectar_onda_P(repmat(lat, 8, 1), fs, p);
        R_esp = a_R + 1 + 4*RRm;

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
        if ~isempty(q_f), q = q_f; end
    end

    Pon  = min(on(okP));
    Poff = max(off(okP));
    Qon  = min(q);

    if isempty(Pon) || isempty(Poff) || isempty(Qon), return; end

    DurP = (Poff - Pon)/fs*1000;
    PR   = (Qon  - Pon)/fs*1000;
end

function [lat, a, n_lat] = latido_promedio(x, R, fs)
    x = double(x(:)); R = R(:);
    if numel(R) < 4, error('Se necesitan al menos 4 latidos.'); end

    RRm = round(median(diff(R)));
    a   = round(0.5*RRm); b = RRm - a - 1;
    R   = R(R - a >= 1 & R + b <= numel(x));

    if numel(R) < 3, error('Menos de 3 latidos completos.'); end

    segs = zeros(RRm, numel(R));
    for k = 1:numel(R)
        segs(:,k) = x(R(k)-a : R(k)+b);
    end

    plantilla = median(segs, 2);
    c = zeros(1, numel(R));
    for k = 1:numel(R)
        cc = corrcoef(segs(:,k), plantilla); c(k) = cc(1,2);
    end

    validos = c >= 0.9;
    if nnz(validos) < 3, validos = true(1, numel(R)); end

    lat   = mean(segs(:,validos), 2);
    n_lat = nnz(validos);

    rampa = linspace(lat(1), lat(end), RRm)';
    lat   = lat - rampa + mean(rampa);
end

function r = detectar_onda_P(senal, fs, p)
    senal = double(senal(:));
    [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs);

    ubicaciones_R = round(ubicaciones_R(:));
    ubicaciones_Q = round(ubicaciones_Q(:));

    x   = quitar_linea_base(senal,fs);
    N   = length(x);
    xsm = movmean(x, max(1,round(0.010*fs)));

    W        = wavelet_gauss1(x,fs,p.sigma_ms/1000);
    [Wf,sgf] = wavelet_gauss1(x,fs,p.sigma_fino_ms/1000);

    Rval    = ubicaciones_R(~isnan(ubicaciones_R));
    amp_R   = median(abs(x(Rval)));
    amp_min = p.amp_min_rel*amp_R;

    n       = length(ubicaciones_Q);
    persist = max(2,round(p.persist_ms/1000*fs));

    inicio_P  = nan(n,1); pico_P = nan(n,1); fin_P = nan(n,1);
    iso_k     = nan(n,1); qrs_on_k = nan(n,1); polaridad = nan(n,1);
    motivo    = zeros(n,1); Q_estimada = false(n,1);

    aW = sort(abs(W));
    ruido_W = median(aW(1:max(1,floor(numel(aW)/2))));

    for k = 1:n
        Q = ubicaciones_Q(k);

        if isnan(Q) && isfield(p,'usar_Q_estimada') && p.usar_Q_estimada && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k); a0 = max(1, Rk - round(0.120*fs));
            [mq0, iq0] = max(abs(Wf(a0:Rk))); j0 = a0 + iq0 - 1;
            while j0 > a0 && abs(Wf(j0)) > p.frac_qrs*mq0, j0 = j0 - 1; end
            if j0 < Rk, Q = j0; ubicaciones_Q(k) = Q; Q_estimada(k) = true; end
        end

        if isnan(Q), motivo(k)=1; continue, end

        qrs_on_vent = NaN;
        if isfield(p,'qrs_on_envolvente') && p.qrs_on_envolvente && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k); a0 = max(1, Rk - round(0.200*fs)); a1 = min(N, Rk + round(0.100*fs));
            env = movmax(abs(Wf(a0:a1)), max(1, round(0.020*fs)));
            [mq, iq] = max(env);
            j = iq; while j > 1 && env(j) > p.frac_qrs*mq, j = j - 1; end
            qrs_on = min(a0 + j - 1 + floor(round(0.020*fs)/2), Rk);
        else
            a0 = max(1, Q - round(0.060*fs)); a1 = min(N, Q + round(0.030*fs));
            [mq,iq] = max(abs(Wf(a0:a1))); iq = a0 + iq - 1; j = iq;
            while j > a0 && abs(Wf(j)) > p.frac_qrs*mq, j = j - 1; end
            qrs_on = min(j,Q);
            j = iq; while j > a0 && abs(Wf(j)) > p.frac_qrs_ventana*mq, j = j - 1; end
            qrs_on_vent = min(j,Q);
        end
        if isnan(qrs_on_vent), qrs_on_vent = qrs_on; end
        qrs_on_k(k) = qrs_on;

        ini_v = max(1, Q - round(p.ventana_max*fs));
        if k > 1 && ~isnan(ubicaciones_R(k-1))
            RR = Q - ubicaciones_R(k-1); ini_v = max(ini_v, ubicaciones_R(k-1) + round(0.55*RR));
        end

        fin_v = qrs_on_vent - round(p.margen_qrs*fs);
        if fin_v - ini_v < round(0.12*fs), motivo(k)=2; continue, end

        idx = ini_v:fin_v; xs = xsm(idx); w = W(idx); L = numel(idx);

        if isfield(p,'umbral_modo') && strcmpi(p.umbral_modo,'relativo')
            th_pico = max(p.frac_max*max(abs(w)), p.frac_pico*ruido_W);
        else
            th_pico = p.frac_pico*median(abs(w));
        end

        c   = w(2:end-1);
        pos = find(c > w(1:end-2) & c >= w(3:end) & c >  th_pico) + 1;
        neg = find(c < w(1:end-2) & c <= w(3:end) & c < -th_pico) + 1;
        ext = sort([pos(:); neg(:)]);

        if numel(ext) < 2 && isfield(p,'relajar_extremos') && p.relajar_extremos
            pos = find(c > w(1:end-2) & c >= w(3:end) & c > 0) + 1;
            neg = find(c < w(1:end-2) & c <= w(3:end) & c < 0) + 1;
            ext = sort([pos(:); neg(:)]);
        end

        if numel(ext) < 2, motivo(k)=3; continue, end

        cand_a = []; cand_b = []; cand_s = [];
        for jj = 1:numel(ext)-1
            e1 = ext(jj); e2 = ext(jj+1);
            if sign(w(e1)) == sign(w(e2)), continue, end
            sep = (e2-e1)/fs;
            if sep < p.sep_min || sep > p.sep_max, continue, end
            if isfield(p,'dist_min_ms')
                centro = ini_v + round((e1+e2)/2) - 1;
                dist   = (qrs_on - centro)/fs*1000;
                if dist < p.dist_min_ms || dist > p.dist_max_ms, continue, end
            end
            cand_a(end+1) = e1; cand_b(end+1) = e2; cand_s(end+1) = min(abs(w(e1)),abs(w(e2))); %#ok<AGROW>
        end

        if isempty(cand_s), motivo(k)=4; continue, end

        if isfield(p,'preferir_cercano') && p.preferir_cercano
            elegibles = find(cand_s >= p.frac_score*max(cand_s));
            [~, ie]   = max(cand_b(elegibles)); sel = elegibles(ie);
        else
            [~, sel] = max(cand_s);
        end

        ia = cand_a(sel); ib = cand_b(sel);
        ia_g = ini_v + ia - 1; ib_g = ini_v + ib - 1;
        s = sign(w(ia));

        jj = salida_umbral(s*w(ia:-1:1), p.frac_borde*abs(w(ia)), persist); ini_cg = ini_v + (ia - jj + 1) - 1;
        jj = salida_umbral(-s*w(ib:end), p.frac_borde*abs(w(ib)), persist); fin_cg = ini_v + (ib + jj - 1) - 1;

        g3 = max(1,round(0.003*fs)); pq_a = fin_cg + g3; pq_b = qrs_on - g3;
        if pq_b - pq_a >= round(0.008*fs)
            iso = median(xsm(pq_a:pq_b));
        else
            pp_b = ini_cg - round(0.005*fs); pp_a = pp_b - round(0.030*fs);
            if pp_a < 1 || pp_b <= pp_a, motivo(k)=9; continue, end
            iso = median(xsm(pp_a:pp_b));
        end

        r20 = round(0.020*fs); seg_a = max(1,ia_g-r20):min(N,ia_g+r20); seg_b = max(1,ib_g-r20):min(N,ib_g+r20);
        if s > 0, [~,ma] = max(Wf(seg_a)); [~,mb] = min(Wf(seg_b));
        else,     [~,ma] = min(Wf(seg_a)); [~,mb] = max(Wf(seg_b)); end
        fa = seg_a(ma); fb = seg_b(mb);

        pend_a = Wf(fa)/sgf; pend_b = Wf(fb)/sgf;
        ini_t = fa + (iso - xsm(fa))/pend_a; fin_t = fb + (iso - xsm(fb))/pend_b;
        if ~isfinite(ini_t), ini_t = ini_cg; end; if ~isfinite(fin_t), fin_t = fin_cg; end

        ini_t = min(max(ini_t, ini_cg), fa); fin_t = max(min(fin_t, fin_cg), fb);
        ini_g = round(ini_t + p.mezcla_borde*(ini_cg - ini_t));
        fin_g = round(fin_t + p.mezcla_borde*(fin_cg - fin_t));
        fin_g = min(fin_g, qrs_on - 1);

        dur = (fin_g - ini_g)/fs;
        if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end

        pq_a = fin_g + g3; pq_b = qrs_on - g3;
        iso_final = ternario(pq_b - pq_a >= round(0.008*fs), median(xsm(pq_a:pq_b)), iso);

        seg = w(ia:ib); zc = find(seg(1:end-1).*seg(2:end) <= 0, 1, 'first');
        if isempty(zc), motivo(k)=4; continue, end
        c0 = ia + zc - 1; rr = round(0.015*fs); aa = max(1, c0-rr); bb = min(L, c0+rr);
        if s > 0, [~,m] = max(xs(aa:bb)); else, [~,m] = min(xs(aa:bb)); end
        pico_g = ini_v + (aa + m - 1) - 1;

        if pico_g <= ini_g || pico_g >= fin_g, motivo(k)=5; continue, end
        amp = xsm(pico_g) - iso_final;
        if abs(amp) < amp_min, motivo(k)=6; continue, end
        if sign(amp) ~= s,     motivo(k)=7; continue, end

        if isfield(p,'borde_P') && strcmpi(p.borde_P,'umbral')
            g10 = round(0.010*fs); g30 = round(0.030*fs);
            b_a = max(1, ini_cg - g30):max(1, ini_cg - 1); if numel(b_a) < 3, b_a = max(1,ini_cg-g10):ini_cg; end
            base_a = median(xsm(b_a));
            b_b = min(N, fin_cg + 1):min(N, max(fin_cg + 1, qrs_on - 1));
            base_b = ternario(numel(b_b) < 3, iso_final, median(xsm(b_b)));

            thr_a = p.frac_amp_borde*abs(xsm(pico_g) - base_a);
            thr_b = p.frac_amp_borde*abs(xsm(pico_g) - base_b);

            j = pico_g; while j > ini_cg && s*(xsm(j) - base_a) > thr_a, j = j - 1; end
            ini_g = j;
            j = pico_g; while j < min(fin_cg, qrs_on - 1) && s*(xsm(j) - base_b) > thr_b, j = j + 1; end
            fin_g = j;

            dur = (fin_g - ini_g)/fs;
            if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end
        end

        inicio_P(k)  = ini_g; pico_P(k)    = pico_g; fin_P(k)     = fin_g;
        iso_k(k)     = iso_final; polaridad(k) = s;
    end

    PR = (ubicaciones_Q - pico_P)/fs; valido = ~isnan(PR); n_incoherentes = 0;
    if nnz(valido) >= 4
        m = median(PR(valido)); d = 1.4826*median(abs(PR(valido)-m)); tol = max(0.040, 3*d);
        pol_med = sign(median(polaridad(valido)));
        malos = valido & (abs(PR-m) > tol | polaridad ~= pol_med);
        n_incoherentes = nnz(malos);
        motivo(malos)   = 8; inicio_P(malos) = NaN; pico_P(malos)   = NaN; fin_P(malos)    = NaN;
    end

    r.x = x; r.W = W; r.Wf = Wf; r.R = ubicaciones_R; r.Q = ubicaciones_Q;
    r.qrs_on = qrs_on_k; r.inicio_P = inicio_P; r.pico_P = pico_P; r.fin_P = fin_P;
    r.iso = iso_k; r.polaridad = polaridad; r.motivo = motivo; r.amp_R = amp_R;
    r.amp_min = amp_min; r.n_incoherentes = n_incoherentes; r.Q_estimada = Q_estimada;
end

function [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs)
    senal = double(senal(:));
    [b, a] = butter(3, [5 20]/(fs/2), 'bandpass');
    senal_qrs = filtfilt(b, a, senal);
    derivada = diff(senal_qrs);
    senal_cuadrada = derivada .^ 2;
    senal_integrada = movmean(senal_cuadrada, round(0.150 * fs));

    distancia_minima = round(0.250 * fs);
    umbral = 0.30 * max(senal_integrada);

    [~, ubicaciones_qrs] = findpeaks(senal_integrada, 'MinPeakHeight', umbral, 'MinPeakDistance', distancia_minima);

    ubicaciones_R = zeros(size(ubicaciones_qrs));
    ventana_R = round(0.100 * fs);

    for k = 1:length(ubicaciones_qrs)
        inicio = max(1, ubicaciones_qrs(k) - ventana_R);
        fin    = min(length(senal), ubicaciones_qrs(k) + ventana_R);
        [~, posicion] = max(senal(inicio:fin));
        ubicaciones_R(k) = inicio + posicion - 1;
    end
    ubicaciones_R = unique(ubicaciones_R);

    ventana_Q = round(0.100 * fs); distancia_minima_Q = round(0.010 * fs); distancia_maxima_Q = round(0.100 * fs);
    ubicaciones_Q = nan(size(ubicaciones_R));

    for k = 1:length(ubicaciones_R)
        R = ubicaciones_R(k); inicio_Q = max(1, R - ventana_Q); fin_Q = R - distancia_minima_Q;
        if fin_Q <= inicio_Q, continue, end
        segmento_Q = senal(inicio_Q:fin_Q);
        segmento_suave = movmean(segmento_Q, max(1, round(0.008 * fs)));
        linea_base = median(segmento_Q);
        [~, loc_minimos] = findpeaks(-segmento_suave, 'MinPeakDistance', round(0.012 * fs));
        if isempty(loc_minimos), continue, end
        loc_minimos = loc_minimos + inicio_Q - 1;
        distancia_R = R - loc_minimos;
        candidatos = loc_minimos(distancia_R >= distancia_minima_Q & distancia_R <= distancia_maxima_Q);
        if isempty(candidatos), continue, end
        profundidad = linea_base - senal(candidatos);
        umbral_Q   = max(0.01 * abs(senal(R) - linea_base), 0.002);
        candidatos_validos = candidatos(profundidad >= umbral_Q);
        if isempty(candidatos_validos), continue, end
        [~, indice_Q] = min(R - candidatos_validos);
        ubicaciones_Q(k) = candidatos_validos(indice_Q);
    end
end

function y = quitar_linea_base(x,fs)
    lb = movmedian(x, 2*floor(0.100*fs)+1);
    lb = movmedian(lb, 2*floor(0.300*fs)+1);
    y  = x - lb;
end

function [W,sg] = wavelet_gauss1(x,fs,sigma_s)
    sg  = max(1.5, sigma_s*fs);
    M   = ceil(4*sg);
    t   = (-M:M)';
    g   = exp(-t.^2/(2*sg^2));
    g   = g/sum(g);
    psi = -(t/sg^2).*g;
    W   = conv(x(:), psi, 'same')*sg;
end

function idx = salida_umbral(v,th,persist)
    idx = primera_racha(v,th,persist);
    if ~isnan(idx), return, end
    idx = primera_racha(v,th,1);
    if ~isnan(idx), return, end
    a = abs(v(:));
    for i = 2:numel(a)-1
        if a(i) <= a(i-1) && a(i) <= a(i+1), idx = i; return; end
    end
    [~,idx] = min(a);
end

function idx = primera_racha(v,th,persist)
    cont = 0; idx = NaN;
    for i = 1:numel(v)
        if v(i) < th, cont = cont + 1; else, cont = 0; end
        if cont >= persist, idx = i - persist + 1; return; end
    end
end