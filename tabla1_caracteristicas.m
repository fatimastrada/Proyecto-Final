%% tabla1_caracteristicas.m
% TABLA 1 de la tesis (etapas 4.1 a 4.3): caracteristicas de los pacientes y
% de la onda P en cada grupo (ACV, FA, FA,ACV, Sin evento), comparando cada
% grupo de casos contra Sin evento.
%
% Unidad de analisis: el PACIENTE. Un paciente puede tener varios ECG; si se
% comparara ECG por ECG, los ECG de un mismo paciente no serian independientes
% y los p saldrian demasiado chicos. Por eso, para cada paciente:
%   - variable continua -> mediana de sus ECG
%   - variable si/no    -> 1 si la tiene en la mitad o mas de sus ECG
% Solo se usan los ECG con fecha consistente; para las variables de la onda P,
% solo los ECG con onda P detectada.
%
% Pruebas (sin toolboxes):
%   continuas: Mann-Whitney U (aproximacion normal, con correccion por empates)
%              -> se informa mediana [percentil 25 - percentil 75]
%   si/no:     Chi cuadrado de 2x2 -> se informa n (%) de pacientes
% Se informa tambien el % de pacientes sin dato (no evaluable) en cada variable.
%
% Salida: Resultados\Tabla1_caracteristicas.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_CAR    = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
DIR_SALIDA = fullfile(DIR_TESIS, 'Resultados');
GRUPOS     = ["ACV", "FA", "FA,ACV", "Sin evento"];
REF        = "Sin evento";

% variable | etiqueta para la tabla | 'c' continua o 'b' si/no | 'P' si es de la onda P
VARS = {
  'edad_ecg',             'Edad al ECG (anios)',                'c', ''
  'sexo_masculino',       'Sexo masculino',                     'b', ''
  'FC_lpm',               'Frecuencia cardiaca (lpm)',          'c', 'P'
  'dur_P_ms',             'Duracion de la P, script (ms)',      'c', 'P'
  'equipo_dur_P_ms',      'Duracion de la P, equipo (ms)',      'c', 'P'
  'PR_ms',                'Intervalo PR (ms)',                  'c', 'P'
  'amp_II_mV',            'Amplitud de la P en II (mV)',        'c', 'P'
  'volt_I_mV',            'Voltaje de la P en I (mV)',          'c', 'P'
  'area_II_msmV',         'Area de la P en II (ms*mV)',         'c', 'P'
  'PWPT_II_ms',           'Tiempo al pico de la P en II (ms)',  'c', 'P'
  'PTFV1_uVms',           'PTFV1 (uV*ms)',                      'c', 'P'
  'eje_P_calc',           'Eje de la P (grados)',               'c', 'P'
  'dispersion_ms',        'Dispersion de la P (ms)',            'c', 'P'
  'MVP_puntaje',          'Puntaje MVP',                        'c', 'P'
  'P_corta',              'P corta',                            'b', 'P'
  'dur_mayor_130',        'P > 130 ms',                         'b', 'P'
  'BIA_parcial',          'Bloqueo interauricular parcial',     'b', 'P'
  'BIA_avanzado',         'Bloqueo interauricular avanzado',    'b', 'P'
  'bifasica_inferiores',  'P bifasica en inferiores',           'b', 'P'
  'P_mellada',            'P mellada (bimodal)',                'b', 'P'
  'volt_I_bajo',          'Voltaje bajo en I (<= 0,10 mV)',     'b', 'P'
  'PTFV1_anormal_ARIC',   'PTFV1 anormal (ARIC)',               'b', 'P'
  'DTNPV1',               'DTNPV1',                             'b', 'P'
  'PWPT_II_prolongado',   'Tiempo al pico en II prolongado',    'b', 'P'
  'area_II_anormal',      'Area de la P en II aumentada',       'b', 'P'
  'eje_anormal',          'Eje de la P anormal',                'b', 'P'
  'dispersion_alta',      'Dispersion de la P alta',            'b', 'P'
  'P_pulmonar',           'P pulmonar',                         'b', 'P'
  'ESV_presente',         'Extrasistoles supraventriculares',   'b', 'P'
};
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
a = dir(fullfile(DIR_CAR, 'caracteristicas_onda_P_v8_*.csv'));
if isempty(a), error('No encontre caracteristicas_onda_P_v8_*.csv en %s', DIR_CAR); end
[~, k] = max([a.bytes]);
T = readtable(fullfile(a(k).folder, a(k).name), 'TextType', 'string');
fprintf('Caracteristicas: %s (%d ECG)\n', a(k).name, height(T));
if ismember('fecha_inconsistente', T.Properties.VariableNames)
    T = T(T.fecha_inconsistente ~= 1, :);
end
T = T(ismember(T.grupo, GRUPOS), :);
T.sexo_masculino = double(T.gender == "M");

% ---------- cantidad de ECG y pacientes por grupo ----------
fprintf('\n%-12s %10s %10s %16s %18s\n', 'Grupo', 'ECG', 'Pacientes', 'ECG con P det.', 'ECG por paciente');
for g = GRUPOS
    m = T.grupo == g; u = unique(T.subject_id(m));
    nE = accumarray(findgroups(T.subject_id(m)), 1);
    fprintf('%-12s %10d %10d %10d (%4.1f%%) %9.0f [%g-%g]\n', g, sum(m), numel(u), ...
        sum(m & T.P_detectada == 1), 100*mean(T.P_detectada(m) == 1), median(nE), min(nE), max(nE));
end

% ---------- un valor por paciente ----------
[gid, subj, grp] = findgroups(T.subject_id, T.grupo);
P = table(subj, grp, 'VariableNames', {'subject_id', 'grupo'});
okP = T.P_detectada == 1;
for v = 1:size(VARS, 1)
    nom = VARS{v,1};
    if ~ismember(nom, T.Properties.VariableNames)
        fprintf('  (no esta la columna %s: se omite)\n', nom); continue
    end
    x = double(T.(nom));
    if strcmp(VARS{v,4}, 'P'), x(~okP) = NaN; end
    if nom == "PTFV1_uVms", x(x < 0) = NaN; end
    m = splitapply(@(z) mediana(z), x, gid);
    if VARS{v,3} == 'b', b = double(m >= 0.5); b(isnan(m)) = NaN; m = b; end
    P.(nom) = m;
end

% ---------- tabla ----------
casos = GRUPOS(GRUPOS ~= REF);
filas = {};
fprintf('\nPacientes por grupo: ');
for g = GRUPOS, fprintf('%s %d | ', g, sum(P.grupo == g)); end
fprintf('\n\n%-36s', 'Variable');
for g = GRUPOS, fprintf('%22s', g); end
for g = casos, fprintf('%12s', "p " + g); end
fprintf('%10s\n', 'sin dato');
for v = 1:size(VARS, 1)
    nom = VARS{v,1};
    if ~ismember(nom, P.Properties.VariableNames), continue, end
    tipo = VARS{v,3};
    if tipo == 'c', etq = VARS{v,2} + ", mediana [P25-P75]"; else, etq = VARS{v,2} + ", n (%)"; end
    celdas = strings(1, numel(GRUPOS));
    for j = 1:numel(GRUPOS)
        x = P.(nom)(P.grupo == GRUPOS(j));
        celdas(j) = resumen(x, tipo);
    end
    pv = nan(1, numel(casos));
    xr = P.(nom)(P.grupo == REF);
    for j = 1:numel(casos)
        xc = P.(nom)(P.grupo == casos(j));
        if tipo == 'c', pv(j) = mann_whitney(xc, xr); else, pv(j) = chi2_2x2(xc, xr); end
    end
    falta = 100 * mean(isnan(P.(nom)));
    fprintf('%-36s', VARS{v,2});
    fprintf('%22s', celdas);
    for j = 1:numel(casos), fprintf('%12s', texto_p(pv(j))); end
    fprintf('%9.1f%%\n', falta);
    ptxt = cellfun(@char, arrayfun(@texto_p, pv, 'UniformOutput', false), 'UniformOutput', false);
    filas(end+1, :) = [{char(etq)}, cellstr(celdas), ptxt, {sprintf('%.1f', falta)}]; %#ok<AGROW>
end

nomCol = [{'Variable'}, cellstr(matlab.lang.makeValidName(GRUPOS)), ...
          cellstr("p_" + matlab.lang.makeValidName(casos) + "_vs_Sin_evento"), {'sin_dato_pct'}];
Tab = cell2table(filas, 'VariableNames', nomCol);
writetable(Tab, fullfile(DIR_SALIDA, 'Tabla1_caracteristicas.csv'));
nTest = size(filas, 1) * numel(casos);
fprintf('\nUnidad: paciente. Continuas: mediana [P25-P75], Mann-Whitney U. Si/no: n (%%), Chi cuadrado.\n');
fprintf('Cada grupo de casos se compara contra Sin evento. Se hicieron %d pruebas: con Bonferroni,\n', nTest);
fprintf('el umbral de significacion seria p < %.5f.\n', 0.05 / nTest);
fprintf('Guardado en %s\n', fullfile(DIR_SALIDA, 'Tabla1_caracteristicas.csv'));


%% ======================= FUNCIONES =======================
function m = mediana(z)
    z = z(~isnan(z));
    if isempty(z), m = NaN; else, m = median(z); end
end

function s = resumen(x, tipo)
    x = x(~isnan(x));
    if isempty(x), s = "-"; return, end
    if tipo == 'c'
        q = cuantiles(x, [0.25 0.5 0.75]);
        if max(abs(q)) < 10, f = '%.2f'; else, f = '%.0f'; end
        s = string(sprintf([f ' [' f '-' f ']'], q(2), q(1), q(3)));
    else
        s = string(sprintf('%d (%.1f%%)', sum(x == 1), 100 * mean(x == 1)));
    end
end

function q = cuantiles(x, p)
% percentiles por interpolacion lineal (igual criterio que prctile)
    x = sort(x(:)); n = numel(x);
    q = zeros(size(p));
    for k = 1:numel(p)
        pos = p(k) * (n - 1) + 1; i = floor(pos); f = pos - i;
        if i >= n, q(k) = x(n); else, q(k) = x(i) + f * (x(i+1) - x(i)); end
    end
end

function p = mann_whitney(x, y)
% Mann-Whitney U de dos colas, aproximacion normal con correccion por empates
    x = x(~isnan(x)); y = y(~isnan(y)); n1 = numel(x); n2 = numel(y);
    if n1 < 2 || n2 < 2, p = NaN; return, end
    v = [x(:); y(:)]; N = n1 + n2;
    r = rangos(v);
    U = sum(r(1:n1)) - n1 * (n1 + 1) / 2;
    [~, ~, ic] = unique(v); t = accumarray(ic, 1);
    sig = sqrt(n1 * n2 / 12 * ((N + 1) - sum(t.^3 - t) / (N * (N - 1))));
    if sig == 0, p = 1; return, end
    z = (U - n1 * n2 / 2) / sig;
    p = erfc(abs(z) / sqrt(2));
end

function r = rangos(v)
% rangos con empates promediados
    [s, i] = sort(v); n = numel(v); r = zeros(n, 1);
    k = 1;
    while k <= n
        j = k;
        while j < n && s(j+1) == s(k), j = j + 1; end
        r(i(k:j)) = (k + j) / 2;
        k = j + 1;
    end
end

function p = chi2_2x2(a, b)
% Chi cuadrado de 2x2 (grupo x tiene/no tiene), 1 grado de libertad
    a = a(~isnan(a)); b = b(~isnan(b));
    O = [sum(a == 1) sum(a == 0); sum(b == 1) sum(b == 0)];
    if any(sum(O, 1) == 0) || any(sum(O, 2) == 0), p = NaN; return, end
    E = sum(O, 2) * sum(O, 1) / sum(O(:));
    x2 = sum((O(:) - E(:)).^2 ./ E(:));
    p = erfc(sqrt(x2 / 2));
end

function s = texto_p(p)
    if isnan(p), s = "-";
    elseif p < 0.001, s = "<0.001";
    else, s = string(sprintf('%.3f', p));
    end
end