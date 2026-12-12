function f = medir_registro(X, nombres, fs, d, U)
% MEDIR_REGISTRO  Parametros de la onda P de un registro.
%   X        senales filtradas (muestras x derivaciones), mV
%   nombres  nombres de las derivaciones (string)
%   fs       frecuencia de muestreo (Hz)
%   d        salida de delinear_P (R, qrs_on, inicio_P, fin_P, P_det, pct_P,
%            y opcionalmente ON_deriv / OFF_deriv para la dispersion)
%   U        umbrales (umbrales_P.m)
%
% Cada derivacion se mide dentro de los limites combinados de delinear_P,
% respecto de la linea isoelectrica del segmento PQ (ver segmento.m y U.linea_base). Los valores
% del registro son la mediana de los latidos con P. Los indicadores quedan en
% NaN cuando falta el dato que los define (no en 0).

    f = campos_vacios();
    nb = numel(d.R);
    f.n_latidos     = nb;
    f.P_detectada   = double(d.P_det);
    f.pct_latidos_P = d.pct_P;
    RR = diff(d.R(:)) / fs * 1000;
    f.RR_ms  = median(RR, 'omitnan');
    f.FC_lpm = 60000 / f.RR_ms;

    conP = ~isnan(d.inicio_P(:)) & ~isnan(d.fin_P(:)) & ~isnan(d.qrs_on(:));
    f.n_latidos_P = sum(conP);

    % senales sin linea de base (igual que el detector)
    xb = struct();
    for nm = {'I','II','III','aVF','V1'}
        c = find(strcmpi(nombres, nm{1}), 1);
        if isempty(c) || any(isnan(X(:, c)))
            xb.(nm{1}) = [];
        else
            xb.(nm{1}) = quitar_linea_base(X(:, c), fs);
        end
    end

    % QRS predominantemente negativo en II (mismo criterio que qrs_negativo del detector)
    if ~isempty(xb.II)
        neg = nan(nb, 1); Nx = numel(xb.II);
        for k = 1:nb
            Rk = round(d.R(k)); if isnan(Rk), continue, end
            a = max(1, Rk - round(0.120*fs)); b = min(Nx, Rk + round(0.100*fs));
            neg(k) = -min(xb.II(a:b)) > 1.5*max(xb.II(a:b));
        end
        f.QRS_II_negativo = mean(neg, 'omitnan');
    end

    % extrasistoles supraventriculares (aunque falte la P en algunos latidos)
    [f.n_prematuros, f.n_ESV] = extrasistoles(xb.II, d, conP, fs, U);
    f.ESV_presente = indicador(f.n_ESV > 0, f.n_ESV);

    if ~d.P_det || f.n_latidos_P == 0, return, end

    N  = size(X, 1);
    kk = find(conP);
    nk = numel(kk);
    M  = nan(nk, 17);   % mediciones por latido
    % 1 dur  2 PR  3 ampII  4 voltI  5 areaII_int  6 PWPT_II  7 PWPT_V1
    % 8 PTF_mms  9 PTF_uVms  10 profV1  11 durNegV1  12 areaNet_I  13 areaNet_aVF
    % 14 bif_II  15 bif_III  16 bif_aVF  17 V1 sin componente positivo
    mell = nan(nk, 2);  % muesca en II: [tiene, separacion_ms]
    for j = 1:nk
        k  = kk(j);
        on = max(1, round(d.inicio_P(k)));
        of = min(N, round(d.fin_P(k)));
        q  = min(N, round(d.qrs_on(k)));
        if of - on < 3, continue, end
        M(j, 1) = (d.fin_P(k) - d.inicio_P(k)) / fs * 1000;
        M(j, 2) = (d.qrs_on(k) - d.inicio_P(k)) / fs * 1000;

        sII = segmento(xb.II, on, of, q, fs, U.linea_base);
        if ~isempty(sII)
            [M(j, 3), ip] = max(sII);
            M(j, 6)  = (ip - 1) / fs * 1000;           % PWPT en II: al pico positivo
            M(j, 5)  = trapz(abs(sII)) / fs * 1000;
            M(j, 14) = es_bifasica(sII, fs, U);
            [npk, sep] = picos_P(sII, fs, U);
            mell(j, :) = [double(npk >= 2 && sep >= U.muesca_sep_ms), sep];
        end
        sI = segmento(xb.I, on, of, q, fs, U.linea_base);
        if ~isempty(sI)
            M(j, 4)  = max(sI);
            M(j, 12) = trapz(sI) / fs * 1000;
        end
        sV1 = segmento(xb.V1, on, of, q, fs, U.linea_base);
        if ~isempty(sV1)
            [~, iv] = max(abs(sV1));
            M(j, 7) = (iv - 1) / fs * 1000;             % PWPT en V1: a la mayor deflexion
            [M(j, 8), M(j, 9), M(j, 10), M(j, 11), ~, ~, M(j, 17)] = ...
                ptf_v1(sV1, fs, U.ptf_umbral_mV);
        end
        sIII = segmento(xb.III, on, of, q, fs, U.linea_base);
        if ~isempty(sIII), M(j, 15) = es_bifasica(sIII, fs, U); end
        saVF = segmento(xb.aVF, on, of, q, fs, U.linea_base);
        if ~isempty(saVF)
            M(j, 13) = trapz(saVF) / fs * 1000;
            M(j, 16) = es_bifasica(saVF, fs, U);
        end
    end

    med = median(M, 1, 'omitnan');
    f.dur_P_ms      = med(1);
    f.PR_ms         = med(2);
    f.amp_II_mV     = med(3);
    f.volt_I_mV     = med(4);
    f.area_II_int_msmV = med(5);
    f.area_II_msmV  = 0.5 * med(1) * med(3);          % aproximacion triangular
    f.PWPT_II_ms    = med(6);
    f.PWPT_V1_ms    = med(7);
    f.PTFV1_mms     = med(8);
    f.PTFV1_uVms    = med(9);
    f.prof_terminal_V1_mV = med(10);
    f.dur_terminal_V1_ms  = med(11);
    f.frac_V1_sin_pos     = mean(M(:, 17), 'omitnan');
    % P negativa en V1 (decision por registro): si en >= la mitad de los
    % latidos la P en V1 no tiene componente positivo, no hay porcion terminal
    % que medir (probable electrodo V1 alto): la PTFV1 queda no evaluable (NaN).
    % Si no, se miden todos los latidos, aun los de fase positiva muy chica.
    f.P_V1_negativa = indicador(f.frac_V1_sin_pos >= U.frac_latidos, f.frac_V1_sin_pos);
    if f.P_V1_negativa == 1 && strcmp(U.ptf_sin_pos, 'excluir')
        f.PTFV1_mms = NaN; f.PTFV1_uVms = NaN;
        f.prof_terminal_V1_mV = NaN; f.dur_terminal_V1_ms = NaN;
    end
    f.eje_P_calc    = atan2d(med(13), med(12));       % I = eje x, aVF = eje y
    f.frac_bif_II   = mean(M(:, 14), 'omitnan');
    f.frac_bif_III  = mean(M(:, 15), 'omitnan');
    f.frac_bif_aVF  = mean(M(:, 16), 'omitnan');
    f.frac_mellada_II = mean(mell(:, 1), 'omitnan');
    f.sep_picos_II_ms = median(mell(mell(:, 1) == 1, 2), 'omitnan');

    % dispersion con las marcas por derivacion de delinear_P
    if isfield(d, 'ON_deriv')
        durL = (d.OFF_deriv(conP, :) - d.ON_deriv(conP, :)) / fs * 1000;
        nval = sum(~isnan(durL), 1);
        f.frac_II_delineable = nval(1) / sum(conP);   % la columna 1 es siempre II
        % derivaciones con P delineada en cada latido (mediana del registro):
        % con menos de U.min_deriv_delin, la delineacion combinada depende de
        % una o dos derivaciones y es menos confiable
        nlat = sum(~isnan(durL), 2);
        f.n_deriv_delin = median(nlat);
        f.delin_baja_conf = indicador(f.n_deriv_delin < U.min_deriv_delin, f.n_deriv_delin);
        mL = median(durL, 1, 'omitnan');
        % solo derivaciones con P delineable en >= 50 % de los latidos (minimo 3)
        mL = mL(nval >= max(3, ceil(U.frac_latidos * sum(conP))));
        f.n_deriv_dispersion = numel(mL);
        if numel(mL) >= U.min_deriv_disp
            f.dispersion_ms = max(mL) - min(mL);
        end
    end

    % ---------------- bifasismo en inferiores y BIA ----------------
    fr = [f.frac_bif_II, f.frac_bif_III, f.frac_bif_aVF];
    if any(fr(~isnan(fr)) < U.frac_latidos)
        bifInf = 0;                    % alguna inferior conocida no es bifasica
    elseif any(isnan(fr))
        bifInf = NaN;                  % falta alguna derivacion: no se puede decidir
    else
        bifInf = 1;
    end
    f.bifasica_inferiores = bifInf;

    dur = f.dur_P_ms;
    if isnan(dur)
        f.BIA_avanzado = NaN; f.BIA_parcial = NaN;
    elseif dur < U.dur_bia_ms
        f.BIA_avanzado = 0;   f.BIA_parcial = 0;
    elseif isnan(bifInf)
        f.BIA_avanzado = NaN; f.BIA_parcial = NaN;
    else
        f.BIA_avanzado = bifInf; f.BIA_parcial = 1 - bifInf;
    end

    % ---------------- indicadores ----------------
    f.P_corta        = indicador(dur <= U.dur_corta_ms, dur);
    f.P_corta_105    = indicador(dur <= U.dur_corta2_ms, dur);
    f.dur_mayor_130  = indicador(dur > U.dur_larga_ms, dur);
    f.dur_mayor_140  = indicador(dur > U.dur_muy_larga_ms, dur);
    f.cat_duracion   = categoria_duracion(dur);
    f.volt_I_bajo    = indicador(f.volt_I_mV <= U.volt_I_bajo_mV, f.volt_I_mV);
    f.PTFV1_anormal_Morris = indicador(f.PTFV1_mms > U.ptf_morris_mms, f.PTFV1_mms);
    f.PTFV1_anormal_ARIC   = indicador(f.PTFV1_uVms > U.ptf_aric_uVms, f.PTFV1_uVms);
    f.DTNPV1         = indicador(f.prof_terminal_V1_mV >= U.dtnp_mV, f.prof_terminal_V1_mV);
    f.PTFV1_prof_dur = indicador(f.prof_terminal_V1_mV >= U.dtnp_mV && ...
                                 f.dur_terminal_V1_ms >= U.ptf_dur_ms, ...
                                 f.prof_terminal_V1_mV, f.dur_terminal_V1_ms);
    f.PWPT_II_prolongado = indicador(f.PWPT_II_ms > U.pwpt_II_ms, f.PWPT_II_ms);
    f.area_II_anormal    = indicador(f.area_II_msmV >= U.area_II_msmV, f.area_II_msmV);
    if f.BIA_avanzado == 1
        f.eje_anormal = 1;             % eje indeterminado por BIA avanzado
    else
        f.eje_anormal = indicador(f.eje_P_calc < U.eje_min || f.eje_P_calc > U.eje_max, ...
                                  f.eje_P_calc);
    end
    f.dispersion_alta = indicador(f.dispersion_ms >= U.disp_ms, f.dispersion_ms);
    f.P_mellada  = indicador(f.frac_mellada_II >= U.frac_latidos, f.frac_mellada_II);
    f.P_pulmonar = indicador(f.amp_II_mV >= U.pulmonar_mV, f.amp_II_mV);

    % ---------------- puntaje MVP ----------------
    % Morfologia: normal 0, BIA parcial 1, BIA avanzado 2.
    if f.BIA_avanzado == 1,     m = 2;
    elseif f.BIA_parcial == 1,  m = 1;
    elseif isnan(f.BIA_avanzado), m = NaN;
    else,                        m = 0;
    end
    % Voltaje en I: >0,20 mV 0, 0,10-0,20 mV 1, <0,10 mV 2.
    vI = f.volt_I_mV;
    if isnan(vI),                    v = NaN;
    elseif vI > U.mvp_volt_mV(2),    v = 0;
    elseif vI >= U.mvp_volt_mV(1),   v = 1;
    else,                            v = 2;
    end
    % Duracion: <120 ms 0, 120-140 ms 1, >140 ms 2.
    if isnan(dur),                   du = NaN;
    elseif dur < U.mvp_dur_ms(1),    du = 0;
    elseif dur <= U.mvp_dur_ms(2),   du = 1;
    else,                            du = 2;
    end
    f.MVP_morfologia = m; f.MVP_voltaje = v; f.MVP_duracion = du;
    f.MVP_puntaje = m + v + du;
    if isnan(f.MVP_puntaje),        f.MVP_riesgo = "";
    elseif f.MVP_puntaje <= 2,      f.MVP_riesgo = "bajo";
    elseif f.MVP_puntaje <= 4,      f.MVP_riesgo = "intermedio";
    else,                           f.MVP_riesgo = "alto";
    end
end

%% ======================= FUNCIONES LOCALES =======================
function f = campos_vacios()
% Todos los registros deben tener los mismos campos y en el mismo orden.
    nombresNum = {'n_latidos','n_latidos_P','pct_latidos_P','P_detectada','RR_ms','FC_lpm', ...
        'dur_P_ms','PR_ms','amp_II_mV','volt_I_mV','area_II_msmV','area_II_int_msmV', ...
        'PWPT_II_ms','PWPT_V1_ms','PTFV1_mms','PTFV1_uVms','prof_terminal_V1_mV', ...
        'dur_terminal_V1_ms','frac_V1_sin_pos','eje_P_calc','dispersion_ms','n_deriv_dispersion', ...
        'frac_bif_II','frac_bif_III','frac_bif_aVF','frac_mellada_II','sep_picos_II_ms', ...
        'n_prematuros','n_ESV','ESV_presente','bifasica_inferiores','BIA_parcial','BIA_avanzado', ...
        'P_corta','P_corta_105','dur_mayor_130','dur_mayor_140','volt_I_bajo', ...
        'PTFV1_anormal_Morris','PTFV1_anormal_ARIC','DTNPV1','PTFV1_prof_dur', ...
        'PWPT_II_prolongado','area_II_anormal','eje_anormal','dispersion_alta','P_mellada', ...
        'P_pulmonar','MVP_morfologia','MVP_voltaje','MVP_duracion','MVP_puntaje', ...
        'P_V1_negativa','frac_II_delineable','QRS_II_negativo','n_deriv_delin','delin_baja_conf'};
    f = struct();
    for k = 1:numel(nombresNum), f.(nombresNum{k}) = NaN; end
    f.cat_duracion = "";
    f.MVP_riesgo = "";
end

function v = indicador(cond, varargin)
% 1/0 segun la condicion, o NaN si alguno de los valores que la definen es NaN.
    if any(cellfun(@(z) any(isnan(z(:))), varargin))
        v = NaN;
    else
        v = double(cond);
    end
end

function b = es_bifasica(s, fs, U)
% P bifasica (+/-): fase positiva seguida de una fase negativa CONTINUA que
% llega al final de la P (a <= U.bif_fin_ms del fin).
    b = 0;
    [ap, ip] = max(s);
    if ap < U.bif_amp_mV || ip >= numel(s), return, end
    [mn, i2] = min(s(ip:end));
    imn = ip - 1 + i2;
    if mn > -U.bif_amp_mV, return, end
    a = imn; while a > ip && s(a-1) < 0, a = a - 1; end
    z = imn; while z < numel(s) && s(z+1) < 0, z = z + 1; end
    durNeg  = (z - a + 1) / fs * 1000;
    finTerm = (numel(s) - z) / fs * 1000;
    b = double(durNeg >= U.bif_dur_neg_ms && finTerm <= U.bif_fin_ms);
end

function [npk, sep] = picos_P(s, fs, U)
% Cantidad de picos positivos de la P y separacion entre el primero y el ultimo.
    npk = 0; sep = NaN;
    sm = movmean(s, max(1, round(0.010*fs)));
    ap = max(sm);
    if ap < U.bif_amp_mV || numel(sm) < 3, return, end
    [~, lc] = findpeaks(sm, 'MinPeakProminence', max(U.muesca_prom_mV, U.muesca_prom_rel*ap), ...
                        'MinPeakHeight', 0.5*ap);
    npk = numel(lc);
    if npk >= 2, sep = (lc(end) - lc(1)) / fs * 1000; end
end

function [nPrem, nESV] = extrasistoles(xII, d, conP, fs, U)
% Extrasistole supraventricular: latido prematuro (RR < 80 % del mediano)
% con QRS igual al habitual (si es distinto, se considera ventricular y no
% se cuenta) y P distinta a la plantilla o ausente. Sin II queda en NaN.
% En un ECG de 10 s solo se informa presencia/cantidad, no carga por hora.
    nPrem = 0; nESV = 0;
    if isempty(xII), nPrem = NaN; nESV = NaN; return, end
    R  = round(d.R(:)); nb = numel(R);
    if nb < 3, return, end
    Nx = numel(xII);
    RR = diff(R);
    medRR = median(RR, 'omitnan');

    % plantilla de la P
    tplP = [];
    if sum(conP) >= 3
        L = round(median(d.fin_P(conP) - d.inicio_P(conP)));
        seg = [];
        for k = find(conP)'
            a = round(d.inicio_P(k)); b = a + L;
            if a >= 1 && b <= Nx, seg = [seg, xII(a:b)]; end %#ok<AGROW>
        end
        if size(seg, 2) >= 3, tplP = median(seg, 2); end
    end

    % plantilla del QRS
    qa = round(U.esv_qrs_antes_ms / 1000 * fs);
    qb = round(U.esv_qrs_despues_ms / 1000 * fs);
    okR = find(~isnan(R) & R - qa >= 1 & R + qb <= Nx);
    tplQ = [];
    if numel(okR) >= 3
        Q = zeros(qa + qb + 1, numel(okR));
        for i = 1:numel(okR), r = R(okR(i)); Q(:, i) = xII(r-qa:r+qb); end
        tplQ = median(Q, 2);
    end

    for k = 2:nb
        if isnan(RR(k-1)) || RR(k-1) >= U.esv_rr_rel * medRR, continue, end
        nPrem = nPrem + 1;
        % QRS distinto al habitual: probable extrasistole ventricular
        if ~isempty(tplQ) && ~isnan(R(k)) && R(k) - qa >= 1 && R(k) + qb <= Nx
            c = corrcoef(xII(R(k)-qa:R(k)+qb), tplQ);
            if c(1, 2) < U.esv_corr_qrs, continue, end
        end
        distinta = true;
        if conP(k) && ~isempty(tplP)
            a = round(d.inicio_P(k)); b = a + numel(tplP) - 1;
            if a >= 1 && b <= Nx
                c = corrcoef(xII(a:b), tplP);
                distinta = c(1, 2) < U.esv_corr;
            end
        end
        nESV = nESV + double(distinta);
    end
end

function c = categoria_duracion(dur)
% Categorias de Zhou et al.: <=90, 91-100, 101-120 (referencia), 121-140, >=141 ms.
    if isnan(dur),     c = "";
    elseif dur <= 90,  c = "<=90";
    elseif dur <= 100, c = "91-100";
    elseif dur <= 120, c = "101-120";
    elseif dur <= 140, c = "121-140";
    else,              c = ">=141";
    end
end