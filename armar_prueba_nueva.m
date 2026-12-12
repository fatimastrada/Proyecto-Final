%% armar_prueba_nueva.m
% Arma una particion de PRUEBA NUEVA para el score de FA, con pacientes de
% MIMIC-IV-ECG que NUNCA se usaron (salida de pacientes_no_usados.m).
%   Casos  : pacientes de los grupos FA y FA,ACV, con ECG en RITMO SINUSAL
%            tomados al menos DIST_MIN_DIAS antes del PRIMER registro de FA
%            (o de ACV, si fue antes). Entran todos sus ECG elegibles y limpios.
%   Control: pacientes sin evento (nunca FA ni ACV, >= 365 dias de seguimiento),
%            K_CONTROLES por caso, emparejados por sexo y edad (+- TOL_EDAD anios),
%            un ECG sinusal por paciente (igual que los controles originales).
%
% Se corre DOS veces, como seleccionar_controles.m:
%   1) Primera corrida: sortea un POOL de casos y controles (mas de los
%      necesarios, porque parte se pierde por la medicacion) y guarda
%      Prueba_nueva\pool_prueba_nueva.csv (columna study_id).
%      -> Pasar ese archivo por seleccion_ecg_sin_medicacion_controles.m
%         (cambiando solo sus rutas, ver abajo) y guardar los ECG limpios en
%         Prueba_nueva\pool_prueba_nueva_limpios.csv.
%   2) Segunda corrida (con el archivo de limpios presente): elige N_FA y
%      N_FA_ACV pacientes casos, K_CONTROLES controles limpios por caso y
%      guarda Prueba_nueva\lista_prueba_nueva.csv con la ruta de descarga.
%      -> Despues: descargar_filtrar_prueba_nueva.m
%
% Cambios en seleccion_ecg_sin_medicacion_controles.m para el paso intermedio
% (todo lo demas igual, para usar EXACTAMENTE el mismo criterio):
%   DIR_CONTROLES       = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Prueba_nueva';
%   ARCHIVO_ECG_SINUSAL = fullfile(DIR_CONTROLES, 'pool_prueba_nueva.csv');
%   SALIDA_LIMPIOS      = fullfile(DIR_CONTROLES, 'pool_prueba_nueva_limpios.csv');
%   SALIDA_ECG          = fullfile(DIR_CONTROLES, 'prueba_nueva_medicacion_por_ecg.csv');
%   SALIDA_DETALLE      = fullfile(DIR_CONTROLES, 'prueba_nueva_medicacion_detalle.csv');
%
% Entradas: Conjunto_final\ecg_no_usados.csv (pacientes_no_usados.m),
%           Excel\patients.csv, Excel\record_list.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
RUTA_NO    = fullfile(DIR_TESIS, 'Conjunto_final', 'ecg_no_usados.csv');
RUTA_PAT   = fullfile(DIR_TESIS, 'Excel', 'patients.csv');
RUTA_REC   = fullfile(DIR_TESIS, 'Excel', 'record_list.csv');
DIR_SAL    = fullfile(DIR_TESIS, 'Prueba_nueva');

DIST_MIN_DIAS = 30;    % ECG de casos al menos 30 dias antes del evento (no "detectar" una FA en curso)
N_FA          = 600;   % pacientes del grupo FA en la prueba nueva
N_FA_ACV      = 100;   % pacientes del grupo FA,ACV
POOL_FACTOR   = 2.5;   % pool = 2,5 veces lo necesario (margen para la medicacion)
K_CONTROLES   = 2;     % controles por caso (igual que en el conjunto original)
POOL_K        = 4;     % controles candidatos por caso en el pool
TOL_EDAD      = 2;     % anios de tolerancia en el emparejamiento (igual que el original)
MAX_ECG_CASO  = Inf;   % ECG por caso (Inf = todos, como en el conjunto original)
SEMILLA       = 2027;  % distinta de las anteriores
%% =============================================================

if ~exist(DIR_SAL, 'dir'), mkdir(DIR_SAL); end
ARCH_POOL    = fullfile(DIR_SAL, 'pool_prueba_nueva.csv');
ARCH_LIMPIOS = fullfile(DIR_SAL, 'pool_prueba_nueva_limpios.csv');
ARCH_FINAL   = fullfile(DIR_SAL, 'lista_prueba_nueva.csv');

%% ======================= PARTE 1: POOL =======================
if ~isfile(ARCH_POOL)
    rng(SEMILLA);
    N = readtable(RUTA_NO, 'TextType', 'string');
    if ~isdatetime(N.ecg_time), N.ecg_time = datetime(N.ecg_time); end
    pat = readtable(RUTA_PAT);
    pat = pat(:, {'subject_id', 'gender', 'anchor_age', 'anchor_year'});
    N = innerjoin(N, pat, 'Keys', 'subject_id');
    N.gender = string(N.gender);
    N.edad_ecg = N.anchor_age + (year(N.ecg_time) - N.anchor_year);

    % casos: solo FA y FA,ACV, con ECG sinusal >= DIST_MIN_DIAS antes del evento
    Cs = N(ismember(N.grupo, ["FA", "FA,ACV"]) & N.dias_al_evento >= DIST_MIN_DIAS, :);
    S  = N(N.grupo == "Sin evento", :);
    fprintf('Casos disponibles: %d pacientes FA, %d FA,ACV | sin evento: %d pacientes\n', ...
        numel(unique(Cs.subject_id(Cs.grupo == "FA"))), ...
        numel(unique(Cs.subject_id(Cs.grupo == "FA,ACV"))), numel(unique(S.subject_id)));

    % sorteo de pacientes casos para el pool
    pool_casos = [];
    for g = ["FA", "FA,ACV"]
        n = (g == "FA") * N_FA + (g == "FA,ACV") * N_FA_ACV;
        p = unique(Cs.subject_id(Cs.grupo == g));
        p = p(randperm(numel(p), min(numel(p), ceil(POOL_FACTOR * n))));
        pool_casos = [pool_casos; p]; %#ok<AGROW>
    end
    Cs = Cs(ismember(Cs.subject_id, pool_casos), :);

    % controles candidatos: un ECG al azar por paciente sin evento
    S = S(randperm(height(S)), :);
    [~, iu] = unique(S.subject_id, 'stable');
    P = S(iu, :);
    usado = false(height(P), 1);
    filas = cell(numel(pool_casos), 1);
    faltan = 0;
    for i = 1:numel(pool_casos)
        c = Cs(Cs.subject_id == pool_casos(i), :);
        [~, j] = max(c.ecg_time);                 % edad y sexo en su ECG mas reciente
        cand = find(~usado & P.gender == c.gender(j) & abs(P.edad_ecg - c.edad_ecg(j)) <= TOL_EDAD);
        if numel(cand) > POOL_K, cand = cand(randperm(numel(cand), POOL_K)); end
        if numel(cand) < POOL_K, faltan = faltan + 1; end
        usado(cand) = true;
        T = P(cand, :);
        T.caso_subject_id = repmat(pool_casos(i), height(T), 1);
        filas{i} = T;
    end
    Ctrl = vertcat(filas{:});
    Cs.caso_subject_id = Cs.subject_id;

    cols = {'study_id', 'subject_id', 'grupo', 'ecg_time', 'dias_al_evento', ...
            'gender', 'edad_ecg', 'caso_subject_id'};
    pool = [Cs(:, cols); Ctrl(:, cols)];
    writetable(pool, ARCH_POOL);
    fprintf('\nPool guardado: %d ECG de %d casos y %d controles (%d casos con menos de %d controles)\n', ...
        height(pool), numel(pool_casos), height(Ctrl), faltan, POOL_K);
    fprintf(['SIGUIENTE PASO: pasar %s por seleccion_ecg_sin_medicacion_controles.m\n' ...
             '(cambiar solo sus rutas, ver el encabezado de este script) y volver a correr este script.\n'], ARCH_POOL);
    return
end

%% ======================= PARTE 2: LISTA FINAL =======================
if ~isfile(ARCH_LIMPIOS)
    error('Falta %s (resultado de la exclusion por medicacion).', ARCH_LIMPIOS);
end
rng(SEMILLA + 1);
pool = readtable(ARCH_POOL, 'TextType', 'string');
L = readtable(ARCH_LIMPIOS, 'VariableNamingRule', 'preserve');
col = find(strcmpi(L.Properties.VariableNames, 'study_id'), 1); if isempty(col), col = 1; end
limpios = L{:, col}; if ~isnumeric(limpios), limpios = str2double(string(limpios)); end
pool.limpio = ismember(pool.study_id, limpios);
fprintf('ECG del pool limpios de medicacion: %d de %d (%.0f %%)\n', ...
        sum(pool.limpio), height(pool), 100 * mean(pool.limpio));
pool = pool(pool.limpio, :);

% casos con al menos un ECG limpio
Cs = pool(ismember(pool.grupo, ["FA", "FA,ACV"]), :);
Ct = pool(pool.grupo == "Sin evento", :);
elegidos = [];
for g = ["FA", "FA,ACV"]
    n = (g == "FA") * N_FA + (g == "FA,ACV") * N_FA_ACV;
    p = unique(Cs.subject_id(Cs.grupo == g));
    % solo casos con K_CONTROLES controles limpios disponibles
    nctrl = arrayfun(@(s) sum(Ct.caso_subject_id == s), p);
    p = p(nctrl >= K_CONTROLES);
    if numel(p) < n
        fprintf('ATENCION: grupo %s: solo %d pacientes con ECG limpio y %d controles (se pedian %d)\n', ...
                g, numel(p), K_CONTROLES, n);
    end
    p = p(randperm(numel(p), min(n, numel(p))));
    elegidos = [elegidos; p]; %#ok<AGROW>
end

filas = cell(numel(elegidos), 1);
for i = 1:numel(elegidos)
    c = Cs(Cs.subject_id == elegidos(i), :);
    if height(c) > MAX_ECG_CASO, c = c(randperm(height(c), MAX_ECG_CASO), :); end
    k = Ct(Ct.caso_subject_id == elegidos(i), :);
    k = k(randperm(height(k), K_CONTROLES), :);
    filas{i} = [c; k];
end
F = vertcat(filas{:});
F = removevars(F, 'limpio');

% ruta de descarga (record_list.csv de MIMIC-IV-ECG)
o = detectImportOptions(RUTA_REC);
o.SelectedVariableNames = {'study_id', 'path'};
o = setvartype(o, 'path', 'string');
R = readtable(RUTA_REC, o);
[esta, pos] = ismember(F.study_id, R.study_id);
F.path = strings(height(F), 1); F.path(esta) = R.path(pos(esta));
if any(~esta), fprintf('ATENCION: %d ECG sin ruta en record_list (se descartan)\n', sum(~esta)); end
F = F(esta, :);
writetable(F, ARCH_FINAL);

fprintf('\nLISTA FINAL (%s):\n', ARCH_FINAL);
for g = ["FA", "FA,ACV", "Sin evento"]
    fprintf('  %-11s %5d pacientes  %6d ECG\n', g, numel(unique(F.subject_id(F.grupo == g))), sum(F.grupo == g));
end
fprintf('SIGUIENTE PASO: descargar_filtrar_prueba_nueva.m\n');