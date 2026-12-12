%% diagnostico_umbral_II.m
% Por que el detector descarta la P en II con motivo 3 (< 2 extremos de la
% wavelet por encima del umbral), en los registros de la prueba.
%
% En detectar_onda_P el umbral de los extremos es:
%   th = max( frac_max * max|W| en la ventana ,  frac_pico * ruido_W )
%        ---------- termino relativo ----------   --- termino de ruido ---
% Para cada latido con motivo 3 se calcula cada termino, donde esta el
% maximo de |W| de la ventana respecto del inicio de la P, y cuanto mide la
% P en la wavelet (el menor de sus dos extremos, que es el que tiene que
% superar el umbral). No modifica nada.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_SEL     = fullfile(DIR_SENALES, 'Seleccion_final_365dias');
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
ARCH_CSV    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P', 'caracteristicas_onda_P_v2_21.csv');
MIN_PCT_LATIDOS = 30;
%% =============================================================

p = parametros_detector();
load(ARCH_CONFIG, 'CFG');
T = readtable(ARCH_CSV);
grp = string(T.grupo);

L = [];   % una fila por latido con motivo 3:
          % [study_id, thRel, thRuido, P_en_W, pos_max_ms]
for i = 1:height(T)
    sid = T.study_id(i);
    S = load(fullfile(DIR_SEL, char(grp(i)), sprintf('%d.mat', sid)));
    X = double(S.ecg_fir501); fs = double(S.fs);
    nombres = strtrim(string(S.sig_name));
    d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);
    r = d.r_II;
    W = r.W(:); N = numel(W);
    aW = sort(abs(W));
    ruido = median(aW(1:max(1, floor(numel(aW)/2))));

    for k = 1:numel(r.Q)
        if r.motivo(k) ~= 3 || isnan(r.Q(k)) || isnan(d.inicio_P(k)), continue, end
        % ventana igual que en detectar_onda_P (fin aproximado con qrs_on)
        iv = max(1, r.Q(k) - round(p.ventana_max*fs));
        if k > 1 && ~isnan(r.R(k-1))
            iv = max(iv, r.R(k-1) + round(0.55*(r.Q(k) - r.R(k-1))));
        end
        fv = round(r.qrs_on(k)) - round(p.margen_qrs*fs);
        if isnan(fv) || fv - iv < 3, continue, end
        w = W(iv:fv);
        [mx, imx] = max(abs(w));
        thRel   = p.frac_max * mx;
        thRuido = p.frac_pico * ruido;
        % la P en la wavelet: el menor de sus dos extremos (subida y bajada)
        a = max(1, round(d.inicio_P(k))); b = min(N, round(d.fin_P(k)));
        wP = W(a:b);
        P_en_W = min(max(wP), -min(wP));
        pos = (iv + imx - 1 - d.inicio_P(k)) / fs * 1000;
        L(end+1, :) = [sid, thRel, thRuido, P_en_W, pos]; %#ok<AGROW>
    end
    fprintf('.');
end
fprintf('\n');

if isempty(L), fprintf('No hay latidos con motivo 3.\n'); return, end
thRel = L(:, 2); thRuido = L(:, 3); PW = L(:, 4); pos = L(:, 5);
th = max(thRel, thRuido);
manda_rel = thRel >= thRuido;

%% ---------------- por registro ----------------
fprintf('\n%10s %5s | %9s %9s | %8s %10s\n', 'study_id', 'n', '% rel.', 'P/umbral', ...
        'pos max', '% max<P');
for sid = unique(L(:, 1))'
    j = L(:, 1) == sid;
    fprintf('%10d %5d | %8.0f%% %9.2f | %+6.0f ms %9.0f%%\n', sid, sum(j), ...
            100*mean(manda_rel(j)), median(PW(j) ./ th(j)), median(pos(j)), 100*mean(pos(j) < 0));
end
fprintf(['(%% rel. = latidos donde manda el termino relativo; P/umbral = cuanto mide la P\n' ...
         ' en la wavelet respecto del umbral (< 1 = no lo supera); pos max = donde esta el maximo\n' ...
         ' de |W| de la ventana respecto del inicio de la P; %% max<P = maximo antes de la P)\n']);

%% ---------------- global ----------------
fprintf('\nLatidos con motivo 3 analizados: %d\n', size(L, 1));
fprintf('  Manda el termino relativo (0,25 x max|W| de la ventana): %.0f %%\n', 100*mean(manda_rel));
fprintf('  Manda el termino de ruido (3 x ruido_W):                 %.0f %%\n', 100*mean(~manda_rel));
fprintf('  La P no supera el umbral (P/umbral < 1):                 %.0f %%\n', 100*mean(PW < th));
fprintf('  El maximo de |W| de la ventana esta antes de la P:       %.0f %%\n', 100*mean(pos < 0));
fprintf('  P/umbral, mediana (IQR): %.2f (%.2f-%.2f)\n', median(PW./th), ...
        prctile(PW./th, 25), prctile(PW./th, 75));
fprintf('  Posicion del maximo, mediana (IQR): %+.0f ms (%+.0f a %+.0f)\n', median(pos), ...
        prctile(pos, 25), prctile(pos, 75));