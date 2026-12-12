function d = delinear_P(X, nombres, fs, p, CFG, min_pct)
% DELINEAR_P  Deteccion y delineacion de la onda P (version final, ajustada).
%
%   d = delinear_P(X, nombres, fs, p, CFG, min_pct)
%
%   X        señal YA filtrada con el FIR 501 (muestras x derivaciones)
%   nombres  nombres de las derivaciones (sig_name)
%   fs       frecuencia de muestreo (Hz)
%   p        parametros del detector validado
%   CFG      configuracion de la delineacion elegida en el ajuste
%            (mejora_P_configuracion.mat, de mejorar_ubicacion_P.m)
%   min_pct  % minimo de latidos con P para la presencia (por defecto 30)
%
%   Pasos:
%   1) Deteccion de QRS y de onda P con el detector validado (wavelet). La
%      decision de presencia por registro usa este detector (II, V1, III y
%      aVF), sin cambios.
%   2) Delineacion: el mismo detector con el umbral de limites de CFG en las
%      7 derivaciones (II, I, III, aVF, aVL, V1, V2); se omiten las que
%      tienen datos faltantes.
%   3) Combinacion de las derivaciones en cada latido (CFG.comb).
%   4) Regularizacion entre latidos (CFG.reg).
%   5) Correccion del sesgo estimado en el ajuste (CFG.c_on, CFG.c_off).
%
%   Salida d (por latido de la derivacion II; indices de muestra, pueden ser
%   fraccionarios por la correccion de sesgo; NaN = latido sin P):
%     d.R, d.qrs_on            pico R e inicio del QRS
%     d.inicio_P, d.fin_P      limites de la onda P (delineacion final)
%     d.pico_P, d.iso_II       pico de la P y linea isoelectrica en II
%     d.P_det, d.pct_P, d.iqr_rp   presencia de P en el registro
%     d.r_II                   salida del detector en II (wavelets, etc.)
%     d.derivaciones           derivaciones usadas en la delineacion
%     d.correccion_ms          correccion de sesgo aplicada [inicio fin]
%     d.ON_deriv, d.OFF_deriv  inicio y fin de P de cada derivacion (latido x derivacion),
%                              sin combinar; columnas en el orden de d.deriv_marcas

    if nargin < 6 || isempty(min_pct), min_pct = 30; end
    if ~isfield(p, 'deriv_medicion'), p.deriv_medicion = {'II','I','III','aVF','aVL','V1','V2'}; end
    if ~isfield(p, 'multi_tol_ms'),   p.multi_tol_ms = 40; end

    nombres = strtrim(string(nombres));
    X = double(X);
    [chs, noms] = canales_nombres(nombres, unique([p.deriv_medicion, p.deriv_presencia], 'stable'));
    if isempty(noms) || ~any(strcmp(noms, 'II')), error('sin derivacion II'); end
    ok = ~any(isnan(X(:, chs)), 1);
    ok(strcmp(noms, 'II')) = true;
    chs = chs(ok); noms = noms(ok);
    Xu = X(:, chs); Xu(isnan(Xu)) = 0;

    pC = p; pC.frac_amp_borde_ini = CFG.fr_ini; pC.frac_amp_borde_fin = CFG.fr_fin;
    misma = abs(CFG.fr_ini - p.frac_amp_borde) < 1e-9 && abs(CFG.fr_fin - p.frac_amp_borde) < 1e-9;

    detV = containers.Map();      % detector validado (presencia)
    detC = containers.Map();      % detector con el umbral de CFG (delineacion)
    for L = 1:numel(chs)
        usaV = misma || ismember(noms{L}, p.deriv_presencia);
        if usaV, rV = detectar_onda_P(Xu(:, L), fs, p); detV(noms{L}) = rV; end
        if misma
            detC(noms{L}) = rV;
        else
            detC(noms{L}) = detectar_onda_P(Xu(:, L), fs, pC);
        end
    end

    % 1) Presencia (regla validada)
    r1 = detV('II');
    [d.pct_P, d.iqr_rp] = presencia_desde_det(r1, lista_det(detV, p.deriv_presencia(2:end)), fs, p);
    d.P_det = regla_presencia(d.pct_P, d.iqr_rp, p, min_pct);

    % 2-4) Delineacion, combinacion y regularizacion
    rD = detC('II');
    [ON, OFF, QON] = matriz_marcas(rD, lista_det(detC, p.deriv_medicion(2:end)), fs);
    [Pon, Poff, Qon] = combinar(ON, OFF, QON, CFG.comb, fs, p);
    [Pon, Poff] = regularizar(Pon, Poff, Qon, CFG.reg, fs, 20);

    % Marcas por derivacion (sin combinar ni regularizar) para la dispersion.
    % Se descartan las de duracion fuera de [dur_min, dur_max] del detector.
    invalida = isnan(ON) | isnan(OFF) | (OFF - ON) < p.dur_min*fs | (OFF - ON) > p.dur_max*fs;
    d.ON_deriv  = ON;  d.ON_deriv(invalida)  = NaN;
    d.OFF_deriv = OFF; d.OFF_deriv(invalida) = NaN;
    nomM = ['II', p.deriv_medicion(2:end)];
    d.deriv_marcas = nomM(cellfun(@(s) strcmp(s, 'II') || isKey(detC, s), nomM));

    % 5) Correccion de sesgo (estimada en el ajuste)
    c = [0 0];
    if isfield(CFG, 'sesgo') && CFG.sesgo, c = [CFG.c_on CFG.c_off]; end
    d.inicio_P = Pon  - c(1)/1000*fs;
    d.fin_P    = Poff - c(2)/1000*fs;

    d.R      = rD.R(:);
    d.qrs_on = Qon;
    d.pico_P = rD.pico_P(:);
    d.pico_P(isnan(d.inicio_P)) = NaN;
    d.iso_II = rD.iso(:);
    d.r_II   = rD;
    d.derivaciones  = noms;
    d.correccion_ms = c;
end


%% ================= funciones =================

function P_si = regla_presencia(pct_P, iqr_rp, p, min_pct)
    P_si = (pct_P >= min_pct && (isinf(p.presencia_max_iqr_RP_ms) || ...
            (~isnan(iqr_rp) && iqr_rp <= p.presencia_max_iqr_RP_ms))) || ...
           (pct_P >= p.presencia_pct_alto && ~isnan(iqr_rp) && ...
            iqr_rp <= p.presencia_max_iqr_alto_ms);
    P_si = logical(P_si);
end


function [ON, OFF, QON] = matriz_marcas(r1, rlist, fs)
% Inicios y fines de P e inicios del QRS de cada derivacion, alineados a
% los latidos de II (latido x derivacion; II en la primera columna).
    nb = numel(r1.R); nL = 1 + numel(rlist);
    ON = nan(nb, nL); OFF = nan(nb, nL); QON = nan(nb, nL);
    ON(:,1) = r1.inicio_P(:); OFF(:,1) = r1.fin_P(:); QON(:,1) = r1.qrs_on(:);
    tolR = round(0.100*fs);
    for L = 2:nL
        rL = rlist{L-1};
        if isempty(rL.R), continue, end
        for k = 1:nb
            [dd, j] = min(abs(rL.R - r1.R(k)));
            if dd <= tolR
                ON(k,L) = rL.inicio_P(j); OFF(k,L) = rL.fin_P(j); QON(k,L) = rL.qrs_on(j);
            end
        end
    end
end



function [Pon, Poff, Qon] = combinar(ON, OFF, QON, modo, fs, p)
% Combina las marcas de las derivaciones de cada latido.
    nb = size(ON, 1);
    Pon = nan(nb,1); Poff = nan(nb,1); Qon = nan(nb,1);
    tolP = round(p.multi_tol_ms/1000*fs); tolQ = round(0.020*fs);
    dmin = p.dur_min*fs; dmax = p.dur_max*fs;
    for k = 1:nb
        if strcmp(modo, 'II')
            Qon(k) = QON(k, 1);
            a = ON(k, 1); b = OFF(k, 1);
            if ~isnan(a) && ~isnan(b) && ~isnan(Qon(k)) && b - a >= dmin && b - a <= dmax && Qon(k) > a
                Pon(k) = a; Poff(k) = b;
            end
            continue
        end
        q = QON(k, ~isnan(QON(k,:)));
        if isempty(q), continue, end
        if numel(q) >= 3
            q_f = q(abs(q - median(q)) <= tolQ);
            if ~isempty(q_f), q = q_f; end
        end
        Qon(k) = min(q);
        on = ON(k,:); off = OFF(k,:);
        ok = ~isnan(on) & ~isnan(off) & (off - on) >= dmin & (off - on) <= dmax;
        if ~any(ok), continue, end
        if nnz(ok) >= 3
            ok = ok & abs(on - median(on(ok))) <= tolP & abs(off - median(off(ok))) <= tolP;
            if ~any(ok), continue, end
        end
        o = sort(on(ok), 'ascend'); f = sort(off(ok), 'descend');
        switch modo
            case 'extremo'
                a = o(1); b = f(1);
            case 'segundo'
                if numel(o) >= 3, a = o(2); b = f(2); else, a = o(1); b = f(1); end
            case 'mediana'
                a = median(on(ok)); b = median(off(ok));
        end
        if Qon(k) <= a || b <= a, continue, end
        Pon(k) = a; Poff(k) = b;
    end
end



function [Pon, Poff] = regularizar(Pon, Poff, Qon, modo, fs, recorte_ms)
% Lleva la ubicacion de la P de los latidos hacia la mediana del registro
% (distancias al inicio del QRS). No agrega P en latidos sin deteccion.
    d = ~isnan(Pon) & ~isnan(Poff) & ~isnan(Qon);
    if strcmp(modo, 'ninguna') || nnz(d) < 3, return, end
    don = Qon - Pon; doff = Qon - Poff;
    mon = median(don(d)); moff = median(doff(d));
    switch modo
        case 'mediana'
            s_on = d; s_off = d;
        case 'recorte'
            lim = recorte_ms/1000*fs;
            s_on = d & abs(don - mon) > lim;
            s_off = d & abs(doff - moff) > lim;
    end
    Pon(s_on)   = Qon(s_on)  - mon;
    Poff(s_off) = Qon(s_off) - moff;
end



function [chs, noms] = canales_nombres(nombres, lista)
% Indices de las derivaciones de 'lista' presentes en el registro.
    chs = []; noms = {};
    for k = 1:numel(lista)
        c = find(strcmpi(nombres, lista{k}), 1);
        if ~isempty(c)
            chs(end+1) = c;        %#ok<AGROW>
            noms{end+1} = lista{k}; %#ok<AGROW>
        end
    end
end





function rl = lista_det(det, lista)
% Detecciones de las derivaciones de 'lista' disponibles, en ese orden.
    rl = {};
    for k = 1:numel(lista)
        if isKey(det, lista{k}), rl{end+1} = det(lista{k}); end %#ok<AGROW>
    end
end





function [pct, iqr_rp] = presencia_desde_det(r1, rlist, fs, p)
% Misma regla que presencia_P / barrido_presencia de la evaluacion,
% usando detecciones ya calculadas (II en r1; V1, III, aVF en rlist).
    pct = NaN; iqr_rp = NaN;
    n = numel(r1.Q);
    if n == 0, return, end
    tieneP = ~isnan(r1.inicio_P(:));
    rp = (r1.R(:) - r1.inicio_P(:)) / fs * 1000;
    if p.presencia_multi
        tol = round(0.100*fs);
        for L = 1:numel(rlist)
            rL = rlist{L};
            okL = find(~isnan(rL.inicio_P));
            if isempty(okL), continue, end
            for k = find(~tieneP)'
                [d, j] = min(abs(rL.R(okL) - r1.R(k)));
                if d <= tol
                    tieneP(k) = true;
                    rp(k) = (rL.R(okL(j)) - rL.inicio_P(okL(j))) / fs * 1000;
                end
            end
        end
    end
    pct    = 100*nnz(tieneP)/n;
    iqr_rp = iqr_ms(rp(tieneP));
end





function q = cuantil_simple(v, pr)
    v = sort(v(~isnan(v(:))));
    if isempty(v), q = NaN; return, end
    if numel(v) == 1, q = v; return, end
    pos = 1 + pr*(numel(v) - 1);
    q = interp1(1:numel(v), v, pos);
end






function v = iqr_ms(x)
    x = x(~isnan(x));
    if numel(x) < 3, v = NaN; return, end
    v = cuantil_simple(x, 0.75) - cuantil_simple(x, 0.25);
end






function r = detectar_onda_P(senal, fs, p)
% Deteccion de onda P (version 4, dos escalas + metodo de la tangente)
% sobre una señal ya filtrada. Identica a la de la evaluacion original.

    senal = double(senal(:));

    [ubicaciones_R, ubicaciones_Q] = detectar_QRS_local(senal, fs);
    ubicaciones_R = round(ubicaciones_R(:));
    ubicaciones_Q = round(ubicaciones_Q(:));

    x   = quitar_linea_base(senal,fs);
    N   = length(x);
    xsm = movmean(x, max(1,round(0.010*fs)));

    W         = wavelet_gauss1(x,fs,p.sigma_ms/1000);
    [Wf,sgf]  = wavelet_gauss1(x,fs,p.sigma_fino_ms/1000);

    Rval    = ubicaciones_R(~isnan(ubicaciones_R));
    amp_R   = median(abs(x(Rval)));
    amp_min = p.amp_min_rel*amp_R;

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

    aW = sort(abs(W));
    ruido_W = median(aW(1:max(1,floor(numel(aW)/2))));

    for k = 1:n

        Q = ubicaciones_Q(k);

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

        qrs_on_vent = NaN;
        if isfield(p,'qrs_on_envolvente') && p.qrs_on_envolvente ...
                && ~isnan(ubicaciones_R(k))
            Rk = ubicaciones_R(k);
            a0 = max(1, Rk - round(0.200*fs));
            a1 = min(N, Rk + round(0.100*fs));
            env = movmax(abs(Wf(a0:a1)), max(1, round(0.020*fs)));
            [mq, iq] = max(env);
            j = iq;
            while j > 1 && env(j) > p.frac_qrs*mq
                j = j - 1;
            end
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
            j = iq;
            while j > a0 && abs(Wf(j)) > p.frac_qrs_ventana*mq
                j = j - 1;
            end
            qrs_on_vent = min(j,Q);
        end
        if isnan(qrs_on_vent)
            qrs_on_vent = qrs_on;
        end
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

        if isfield(p,'umbral_modo') && strcmpi(p.umbral_modo,'relativo')
            % Termino relativo sin los ultimos excluir_qrs_umbral_ms de la ventana:
            % la wavelet gruesa arrastra la pendiente del QRS hacia atras y, si se
            % incluye, el umbral queda por encima de los extremos de la P.
            % 0 = comportamiento original (version evaluada).
            w_ref = w;
            if isfield(p,'excluir_qrs_umbral_ms') && p.excluir_qrs_umbral_ms > 0
                excl  = round(p.excluir_qrs_umbral_ms/1000*fs);
                w_ref = w(1:max(1, numel(w) - excl));
            end
            th_pico = max(p.frac_max*max(abs(w_ref)), p.frac_pico*ruido_W);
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
            e1 = ext(jj);
            e2 = ext(jj+1);
            if sign(w(e1)) == sign(w(e2)), continue, end
            sep = (e2-e1)/fs;
            if sep < p.sep_min || sep > p.sep_max, continue, end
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
            elegibles = find(cand_s >= p.frac_score*max(cand_s));
            [~, ie]   = max(cand_b(elegibles));
            sel       = elegibles(ie);
        else
            [~, sel] = max(cand_s);
        end

        ia = cand_a(sel);
        ib = cand_b(sel);
        ia_g = ini_v + ia - 1;
        ib_g = ini_v + ib - 1;
        s = sign(w(ia));

        jj = salida_umbral(s*w(ia:-1:1), p.frac_borde*abs(w(ia)), persist);
        ini_cg = ini_v + (ia - jj + 1) - 1;
        jj = salida_umbral(-s*w(ib:end), p.frac_borde*abs(w(ib)), persist);
        fin_cg = ini_v + (ib + jj - 1) - 1;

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
        pend_a = Wf(fa)/sgf;
        pend_b = Wf(fb)/sgf;

        ini_t = fa + (iso - xsm(fa))/pend_a;
        fin_t = fb + (iso - xsm(fb))/pend_b;
        if ~isfinite(ini_t), ini_t = ini_cg; end
        if ~isfinite(fin_t), fin_t = fin_cg; end
        ini_t = min(max(ini_t, ini_cg), fa);
        fin_t = max(min(fin_t, fin_cg), fb);

        ini_g = round(ini_t + p.mezcla_borde*(ini_cg - ini_t));
        fin_g = round(fin_t + p.mezcla_borde*(fin_cg - fin_t));
        fin_g = min(fin_g, qrs_on - 1);

        dur = (fin_g - ini_g)/fs;
        if dur < p.dur_min || dur > p.dur_max, motivo(k)=5; continue, end

        pq_a = fin_g + g3;
        pq_b = qrs_on - g3;
        if pq_b - pq_a >= round(0.008*fs)
            iso_final = median(xsm(pq_a:pq_b));
        else
            iso_final = iso;
        end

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

        if isfield(p,'borde_P') && strcmpi(p.borde_P,'umbral')
            g10 = round(0.010*fs); g30 = round(0.030*fs);
            b_a = max(1, ini_cg - g30):max(1, ini_cg - 1);
            if numel(b_a) < 3, b_a = max(1,ini_cg-g10):ini_cg; end
            base_a = median(xsm(b_a));
            b_b = min(N, fin_cg + 1):min(N, max(fin_cg + 1, qrs_on - 1));
            if numel(b_b) < 3, base_b = iso_final; else, base_b = median(xsm(b_b)); end
            fr_ini = p.frac_amp_borde; fr_fin = p.frac_amp_borde;   % umbral de limites
            if isfield(p, 'frac_amp_borde_ini'), fr_ini = p.frac_amp_borde_ini; end
            if isfield(p, 'frac_amp_borde_fin'), fr_fin = p.frac_amp_borde_fin; end
            thr_a = fr_ini*abs(xsm(pico_g) - base_a);
            thr_b = fr_fin*abs(xsm(pico_g) - base_b);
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

        inicio_P(k)  = ini_g;
        pico_P(k)    = pico_g;
        fin_P(k)     = fin_g;
        iso_k(k)     = iso_final;
        polaridad(k) = s;
    end

    % Validacion entre latidos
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
% Mismo algoritmo que detectar_QRS (pasa-banda 5-20 Hz, derivada, cuadrado,
% integracion de 150 ms, R = maximo cercano, Q = minimo previo mas cercano).
    senal = double(senal(:));

    [b, a] = butter(3, [5 20]/(fs/2), 'bandpass');
    senal_qrs = filtfilt(b, a, senal);

    derivada        = diff(senal_qrs);
    senal_cuadrada  = derivada .^ 2;
    senal_integrada = movmean(senal_cuadrada, round(0.150 * fs));

    distancia_minima = round(0.250 * fs);
    umbral = 0.30 * max(senal_integrada);

    [~, ubicaciones_qrs] = findpeaks(senal_integrada, ...
        'MinPeakHeight', umbral, 'MinPeakDistance', distancia_minima);

    ubicaciones_R = zeros(size(ubicaciones_qrs));
    ventana_R = round(0.100 * fs);
    for k = 1:length(ubicaciones_qrs)
        inicio = max(1, ubicaciones_qrs(k) - ventana_R);
        fin    = min(length(senal), ubicaciones_qrs(k) + ventana_R);
        [~, posicion] = max(senal(inicio:fin));
        ubicaciones_R(k) = inicio + posicion - 1;
    end
    ubicaciones_R = unique(ubicaciones_R);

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
        % latido pegado al comienzo de la senal: tramo demasiado corto para buscar la Q
        if numel(segmento_suave) <= round(0.012 * fs) + 1, continue, end
        linea_base = median(segmento_Q);

        [~, loc_minimos] = findpeaks(-segmento_suave, 'MinPeakDistance', round(0.012 * fs));
        if isempty(loc_minimos), continue, end
        loc_minimos = loc_minimos + inicio_Q - 1;

        distancia_R = R - loc_minimos;
        candidatos = loc_minimos(distancia_R >= distancia_minima_Q & ...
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