%% morfologia_ortogonal.m
% Morfologia ORTOGONAL de la onda P (documento Onda_P_FA_ACV): se pasan las
% 12 derivaciones a las derivaciones ortogonales X, Y, Z con la matriz de
% regresion de Kors et al. (1990) y se clasifica la P de cada latido:
%   Tipo 1: X positiva, Y positiva, Z monofasica (conduccion por Bachmann normal)
%   Tipo 2: X positiva, Y positiva, Z bifasica
%   Tipo 3: X positiva, Y bifasica (+/-), Z bifasica (bloqueo interauricular)
%   Atipica: cualquier otra combinacion
% La polaridad de Z depende de la convencion de signo de la derivacion; por
% eso para Z solo se usa si es monofasica o bifasica (no el orden de las fases).
%
% NO vuelve a delinear: usa el inicio y el fin de la P ya calculados
% (marcas_onda_P_*.mat de calcular_caracteristicas_P.m y de los controles),
% asi que es mucho mas rapido que recalcular todo.
%
% Salida: Conjunto_final\ortogonal_por_ecg.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR   = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
RUTA_CONJ = fullfile(DIR_TESIS, 'Conjunto_final', 'conjunto_particiones.csv');
RUTA_OUT  = fullfile(DIR_TESIS, 'Conjunto_final', 'ortogonal_por_ecg.csv');
ARCH_MARCAS = {fullfile(DIR_CAR, 'marcas_onda_P_v8_24157.mat'), ...
               fullfile(DIR_CAR, 'marcas_onda_P_v6_3066.mat'), ...
               fullfile(DIR_CAR, 'marcas_onda_P_controles_v6_5802.mat')};
FRAC_LATIDOS = 0.5;   % la morfologia del registro es la de la mayoria de los latidos
% Matriz de Kors (filas X, Y, Z; columnas I, II, V1..V6). VERIFICAR los
% coeficientes con la publicacion original antes de citarla en la tesis.
DERIV = {'I','II','V1','V2','V3','V4','V5','V6'};
KORS  = [ 0.38 -0.07 -0.13  0.05 -0.01  0.14  0.06  0.54
         -0.07  0.93  0.06 -0.02 -0.05  0.06 -0.17  0.13
          0.11 -0.23 -0.43 -0.06 -0.14 -0.20 -0.11  0.31];
%% =============================================================

C = readtable(RUTA_CONJ, 'TextType', 'string');

% marcas de todos los registros (inicio y fin de P, inicio del QRS)
M = containers.Map('KeyType', 'double', 'ValueType', 'any');
for a = 1:numel(ARCH_MARCAS)
    if ~isfile(ARCH_MARCAS{a}), fprintf('No existe %s\n', ARCH_MARCAS{a}); continue, end
    S = load(ARCH_MARCAS{a}, 'marcas');
    for k = 1:numel(S.marcas), M(double(S.marcas{k}.study_id)) = S.marcas{k}; end
    fprintf('Marcas leidas de %s: %d\n', ARCH_MARCAS{a}, numel(S.marcas));
end

n = height(C);
tipo = nan(n,1); fY = nan(n,1); fZ = nan(n,1); fX = nan(n,1); nl = zeros(n,1);
t0 = tic;
for i = 1:n
    sid = C.study_id(i);
    if ~isKey(M, sid), continue, end
    mk = M(sid);
    try
        S = load(char(C.ruta(i)));
        X = double(S.ecg_fir501); fs = double(S.fs); nom = strtrim(string(S.sig_name));
        c = cellfun(@(d) find(strcmpi(nom, d), 1), DERIV, 'UniformOutput', false);
        if any(cellfun(@isempty, c)), continue, end
        c = cell2mat(c);
        if any(isnan(X(:, c)), 'all'), continue, end
        XB = zeros(size(X,1), numel(c));
        for j = 1:numel(c), XB(:, j) = quitar_linea_base(X(:, c(j)), fs); end
        cod = nan(numel(mk.inicio_P), 3);
        for k = 1:numel(mk.inicio_P)
            on = mk.inicio_P(k); of = mk.fin_P(k); q = mk.qrs_on(k);
            if any(isnan([on of q])), continue, end
            seg = [];
            for j = 1:numel(c)
                s = segmento(XB(:, j), on, of, q, fs);
                if isempty(s), seg = []; break, end
                seg(:, j) = s; %#ok<AGROW>
            end
            if isempty(seg), continue, end
            xyz = seg * KORS';                       % muestras x [X Y Z]
            for e = 1:3, cod(k, e) = polaridad(xyz(:, e)); end
        end
        ok = all(~isnan(cod), 2); nl(i) = sum(ok);
        if nl(i) == 0, continue, end
        cod = cod(ok, :);
        fX(i) = mean(cod(:,1) == 1);                 % X positiva
        fY(i) = mean(cod(:,2) == 3);                 % Y bifasica +/-
        fZ(i) = mean(cod(:,3) >= 3);                 % Z bifasica (cualquier orden)
        % tipo por latido y tipo del registro (el mas frecuente)
        tl = zeros(size(cod,1), 1);
        tl(cod(:,1) == 1 & cod(:,2) == 1 & cod(:,3) <= 2) = 1;
        tl(cod(:,1) == 1 & cod(:,2) == 1 & cod(:,3) >= 3) = 2;
        tl(cod(:,1) == 1 & cod(:,2) == 3 & cod(:,3) >= 3) = 3;
        tipo(i) = mode(tl);                          % 0 = atipica
    catch ME
        fprintf('  error %d: %s\n', sid, ME.message);
    end
    if mod(i, 500) == 0
        fprintf('%d / %d (%.1f min)\n', i, n, toc(t0)/60);
    end
end

R = table(C.study_id, tipo, fX, fY, fZ, nl, 'VariableNames', ...
    {'study_id','ort_tipo','ort_frac_X_pos','ort_frac_Y_bif','ort_frac_Z_bif','ort_latidos'});
writetable(R, RUTA_OUT);
fprintf('\nTipo de morfologia ortogonal por grupo (%% de los ECG con morfologia evaluable):\n');
fprintf('%-12s %8s %8s %8s %8s %8s\n', 'Grupo', 'n', 'Tipo 1', 'Tipo 2', 'Tipo 3', 'Atipica');
for g = ["ACV", "FA", "FA,ACV", "Sin evento"]
    t = tipo(C.grupo == g); t = t(~isnan(t));
    fprintf('%-12s %8d %7.1f%% %7.1f%% %7.1f%% %7.1f%%\n', g, numel(t), 100*mean(t == 1), ...
            100*mean(t == 2), 100*mean(t == 3), 100*mean(t == 0));
end
fprintf('Guardado en %s\n', RUTA_OUT);


function c = polaridad(s)
% 1 = positiva | 2 = negativa | 3 = bifasica +/- | 4 = bifasica -/+
    thr = max(0.01, 0.15 * max(abs(s)));
    [mx, imx] = max(s); [mn, imn] = min(s);
    pos = mx > thr; neg = mn < -thr;
    if pos && neg
        if imx < imn, c = 3; else, c = 4; end
    elseif pos, c = 1;
    elseif neg, c = 2;
    else, c = NaN;
    end
end