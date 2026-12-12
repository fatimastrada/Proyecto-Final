%% seleccionar_controles.m
% Seleccion del grupo control: pacientes de MIMIC-IV-ECG con ECG en ritmo
% sinusal que NUNCA tuvieron FA ni ACV registrados y que tienen al menos
% SEG_MIN_DIAS de seguimiento documentado despues del ECG (otro ECG o una
% internacion posterior). Se emparejan por sexo y edad con los casos.
%
% Se corre DOS veces:
%   1) Primera corrida: arma los candidatos y un "pool" emparejado de
%      POOL_K controles por caso (mas de los necesarios, porque parte se va a
%      perder en la exclusion por medicacion). Guarda pool_controles.csv.
%      -> Pasar pool_controles.csv por el MISMO script de exclusion por
%         medicacion de las cohortes y guardar los study_id que quedan limpios
%         en Controles\pool_controles_limpios.csv (columna study_id).
%   2) Segunda corrida (con pool_controles_limpios.csv presente): asigna
%      K_CONTROLES controles limpios por caso y guarda lista_controles_final.csv,
%      con la ruta de cada registro para descargarlo y filtrarlo.
%
% Archivos (en Tesis\Excel): machine_measurements.csv, admissions.csv,
% drgcodes.csv, patients.csv; opcionales: diagnoses_icd.csv, record_list.csv.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_EXCEL  = fullfile(DIR_TESIS, 'Excel');
RUTA_MM    = fullfile(DIR_EXCEL, 'machine_measurements.csv');
RUTA_ADM   = fullfile(DIR_EXCEL, 'admissions.csv');
RUTA_DRG   = fullfile(DIR_EXCEL, 'drgcodes.csv');
RUTA_PAT   = fullfile(DIR_EXCEL, 'patients.csv');
RUTA_DX    = fullfile(DIR_EXCEL, 'diagnoses_icd.csv');   % opcional
RUTA_REC   = fullfile(DIR_EXCEL, 'record_list.csv');     % opcional (rutas de descarga)
RUTA_CASOS = fullfile(DIR_TESIS, 'Caracteristicas_onda_P', 'caracteristicas_onda_P_v6_3066.csv');
DIR_SALIDA = fullfile(DIR_TESIS, 'Controles');

SEG_MIN_DIAS = 365;   % seguimiento minimo sin evento despues del ECG (igual que la distancia minima de los casos)
K_CONTROLES  = 2;     % controles por caso en la lista final
POOL_K       = 4;     % controles por caso en el pool (margen para la exclusion por medicacion)
TOL_EDAD     = 2;     % anios de tolerancia en el emparejamiento
SEMILLA      = 3;

% Criterios de ECG: usar los MISMOS textos que en la seleccion de las cohortes
PAT_SINUSAL   = "sinus rhythm";                                   % el ECG debe estar informado en ritmo sinusal
PAT_EXCL_ECG  = ["atrial fibrillation", "atrial flutter", "paced", "pacemaker"];
PAT_EXCL_SUJ  = ["atrial fibrillation", "atrial flutter"];       % si algun ECG del paciente lo dice, no es control
% Grupos diagnosticos de ACV: REEMPLAZAR por las palabras clave usadas para la cohorte ACV
DRG_ACV = ["STROKE", "INTRACRANIAL HEMORRHAGE", "CEREBRAL INFARCTION", ...
           "CEREBROVASCULAR", "TRANSIENT ISCHEMI"];
% Codigos CIE (diagnoses_icd) que excluyen a un control: FA/aleteo y ACV/AIT
ICD10_EXCL = ["I48", "I60", "I61", "I62", "I63", "I64", "I69", "G45"];
ICD9_EXCL  = ["42731", "42732", "430", "431", "432", "433", "434", "435", "436", "437", "438"];
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
ARCH_CAND    = fullfile(DIR_SALIDA, 'candidatos_control_ecg.mat');
ARCH_POOL    = fullfile(DIR_SALIDA, 'pool_controles.csv');
ARCH_LIMPIOS = fullfile(DIR_SALIDA, 'pool_controles_limpios.csv');
ARCH_FINAL   = fullfile(DIR_SALIDA, 'lista_controles_final.csv');

%% ---------------- casos (para emparejar y para excluir) ----------------
C = readtable(RUTA_CASOS);
if ~ismember('edad_ecg', C.Properties.VariableNames)
    error('El CSV de casos no tiene edad_ecg: correr antes calcular_caracteristicas_P con patients.csv.');
end
if ismember('fecha_inconsistente', C.Properties.VariableNames)
    C = C(C.fecha_inconsistente == 0, :);
else
    t = a_fecha(C.ecg_time);
    C = C(abs(year(t) - C.anchor_year) <= 14, :);
end
C.gender = string(C.gender);
fprintf('Casos para emparejar: %d\n', height(C));

%% ======================= PARTE 1: CANDIDATOS =======================
if isfile(ARCH_CAND)
    load(ARCH_CAND, 'E');
    fprintf('Candidatos leidos de %s (%d ECG)\n', ARCH_CAND, height(E));
else
    % --- machine_measurements: informes y fechas de todos los ECG ---
    fprintf('Leyendo machine_measurements (puede tardar)...\n');
    o = detectImportOptions(RUTA_MM);
    repCols = o.VariableNames(startsWith(o.VariableNames, 'report_'));
    o.SelectedVariableNames = [{'subject_id', 'study_id', 'ecg_time'}, repCols];
    o = setvartype(o, [{'ecg_time'}, repCols], 'string');
    mm = readtable(RUTA_MM, o);
    R = mm{:, repCols}; R(ismissing(R)) = "";
    rep = lower(join(R, " ", 2));
    mm.ecg_time = a_fecha(mm.ecg_time);
    clear R

    % pacientes con algun ECG de FA o aleteo
    excSuj = false(height(mm), 1);
    for k = 1:numel(PAT_EXCL_SUJ), excSuj = excSuj | contains(rep, PAT_EXCL_SUJ(k)); end
    subjExcl = unique(mm.subject_id(excSuj));
    fprintf('  Pacientes con algun ECG de FA/aleteo: %d\n', numel(subjExcl));

    % --- ACV por grupo diagnostico ---
    o = detectImportOptions(RUTA_DRG);
    o.SelectedVariableNames = {'subject_id', 'description'};
    o = setvartype(o, 'description', 'string');
    drg = readtable(RUTA_DRG, o);
    esACV = false(height(drg), 1);
    for k = 1:numel(DRG_ACV), esACV = esACV | contains(upper(drg.description), DRG_ACV(k)); end
    subjACV = unique(drg.subject_id(esACV));
    fprintf('  Pacientes con internacion por ACV (drgcodes): %d\n', numel(subjACV));
    subjExcl = union(subjExcl, subjACV);

    % --- diagnosticos CIE (opcional) ---
    if isfile(RUTA_DX)
        o = detectImportOptions(RUTA_DX);
        o.SelectedVariableNames = {'subject_id', 'icd_code', 'icd_version'};
        o = setvartype(o, 'icd_code', 'string');
        dx = readtable(RUTA_DX, o);
        cod = strtrim(upper(dx.icd_code));
        malo = (dx.icd_version == 10 & startsWith(cod, ICD10_EXCL)) | ...
               (dx.icd_version == 9  & startsWith(cod, ICD9_EXCL));
        subjDX = unique(dx.subject_id(malo));
        fprintf('  Pacientes con diagnostico CIE de FA/aleteo o ACV/AIT: %d\n', numel(subjDX));
        subjExcl = union(subjExcl, subjDX);
        clear dx cod malo
    else
        fprintf('  ATENCION: sin diagnoses_icd.csv; la exclusion usa solo ECG y drgcodes.\n');
    end
    subjExcl = union(subjExcl, unique(C.subject_id));   % ningun caso puede ser control

    % --- ultimo contacto documentado de cada paciente (ECG o alta) ---
    [gS, sid] = findgroups(mm.subject_id);
    ultECG = splitapply(@max, mm.ecg_time, gS);
    o = detectImportOptions(RUTA_ADM);
    o.SelectedVariableNames = {'subject_id', 'dischtime'};
    o = setvartype(o, 'dischtime', 'string');
    adm = readtable(RUTA_ADM, o);
    adm.dischtime = a_fecha(adm.dischtime);
    adm = adm(~isnat(adm.dischtime), :);
    [gA, sidA] = findgroups(adm.subject_id);
    ultAdm = splitapply(@max, adm.dischtime, gA);
    [esta, pos] = ismember(sid, sidA);
    ultimo = ultECG;
    ultimo(esta) = max(ultECG(esta), ultAdm(pos(esta)));

    % --- ECG candidatos ---
    sinus = contains(rep, PAT_SINUSAL);
    for k = 1:numel(PAT_EXCL_ECG), sinus = sinus & ~contains(rep, PAT_EXCL_ECG(k)); end
    ok = sinus & ~ismember(mm.subject_id, subjExcl) & ~isnat(mm.ecg_time);
    E = mm(ok, {'subject_id', 'study_id', 'ecg_time'});
    [~, p2] = ismember(E.subject_id, sid);
    E.seguimiento_dias = days(ultimo(p2) - E.ecg_time);
    E = E(E.seguimiento_dias >= SEG_MIN_DIAS, :);
    fprintf('  ECG sinusales de pacientes sin evento y con >= %d dias de seguimiento: %d\n', ...
            SEG_MIN_DIAS, height(E));

    % --- edad y sexo; misma exclusion de fechas inconsistentes que los casos ---
    pat = readtable(RUTA_PAT);
    pat = pat(:, {'subject_id', 'gender', 'anchor_age', 'anchor_year'});
    E = innerjoin(E, pat, 'Keys', 'subject_id');
    E.gender = string(E.gender);
    dif = year(E.ecg_time) - E.anchor_year;
    E.edad_ecg = E.anchor_age + dif;
    E = E(abs(dif) <= 14 & E.edad_ecg >= 18, :);
    fprintf('  Tras excluir fechas inconsistentes y menores de 18: %d ECG de %d pacientes\n', ...
            height(E), numel(unique(E.subject_id)));
    save(ARCH_CAND, 'E');
    clear mm rep
end

%% ======================= PARTE 2: POOL EMPAREJADO =======================
if ~isfile(ARCH_POOL)
    rng(SEMILLA);
    % un ECG por paciente, elegido al azar entre los elegibles
    E = E(randperm(height(E)), :);
    [~, iu] = unique(E.subject_id, 'stable');
    P = E(iu, :);
    fprintf('Pacientes candidatos a control: %d\n', height(P));

    usado = false(height(P), 1);
    filas = {};
    ordenC = randperm(height(C));
    faltan = 0;
    for i = ordenC
        cand = find(~usado & P.gender == C.gender(i) & abs(P.edad_ecg - C.edad_ecg(i)) <= TOL_EDAD);
        if numel(cand) > POOL_K, cand = cand(randperm(numel(cand), POOL_K)); end
        if numel(cand) < POOL_K, faltan = faltan + 1; end
        usado(cand) = true;
        T = P(cand, :);
        T.caso_study_id = repmat(C.study_id(i), height(T), 1);
        T.caso_grupo    = repmat(string(C.grupo(i)), height(T), 1);
        T.caso_edad     = repmat(C.edad_ecg(i), height(T), 1);
        filas{end+1} = T; %#ok<SAGROW>
    end
    pool = vertcat(filas{:});
    writetable(pool, ARCH_POOL);
    fprintf('\nPool guardado: %d controles para %d casos (%d casos con menos de %d)\n', ...
            height(pool), height(C), faltan, POOL_K);
    fprintf(['SIGUIENTE PASO: pasar %s por el script de exclusion por medicacion\n' ...
             'y guardar los study_id limpios en %s. Despues volver a correr este script.\n'], ...
             ARCH_POOL, ARCH_LIMPIOS);
    return
end

%% ======================= PARTE 3: LISTA FINAL =======================
if ~isfile(ARCH_LIMPIOS)
    fprintf('Falta %s (resultado de la exclusion por medicacion).\n', ARCH_LIMPIOS);
    return
end
pool = readtable(ARCH_POOL);
L = readtable(ARCH_LIMPIOS);
pool = pool(ismember(pool.study_id, L.study_id), :);
fprintf('Controles del pool que pasaron la exclusion por medicacion: %d\n', height(pool));

rng(SEMILLA);
[g, casos] = findgroups(pool.caso_study_id);
filas = {};
n_por_caso = zeros(numel(casos), 1);
for j = 1:numel(casos)
    T = pool(g == j, :);
    T = T(randperm(height(T), min(height(T), K_CONTROLES)), :);
    n_por_caso(j) = height(T);
    filas{end+1} = T; %#ok<SAGROW>
end
F = vertcat(filas{:});
sinControl = height(C) - numel(casos);
fprintf('Controles finales: %d | casos con %d controles: %d, con menos: %d, sin control: %d\n', ...
        height(F), K_CONTROLES, sum(n_por_caso == K_CONTROLES), ...
        sum(n_por_caso < K_CONTROLES), sinControl);

if isfile(RUTA_REC)
    rec = readtable(RUTA_REC, 'TextType', 'string');
    rec = rec(:, intersect({'study_id', 'path'}, rec.Properties.VariableNames, 'stable'));
    F = outerjoin(F, rec, 'Keys', 'study_id', 'MergeKeys', true, 'Type', 'left');
else
    fprintf('Sin record_list.csv: la lista final no incluye la ruta de cada registro.\n');
end
writetable(F, ARCH_FINAL);
fprintf('Lista final guardada en %s\n', ARCH_FINAL);

% control del emparejamiento
fprintf('\nEdad (mediana): casos %.0f | controles %.0f\n', median(C.edad_ecg), median(F.edad_ecg));
fprintf('Mujeres: casos %.1f %% | controles %.1f %%\n', 100*mean(C.gender == "F"), ...
        100*mean(string(F.gender) == "F"));
fprintf('Seguimiento sin evento de los controles (mediana): %.0f dias\n', median(F.seguimiento_dias));

%% ======================= FUNCIONES =======================
function t = a_fecha(x)
% Convierte la columna de fechas (texto ISO de MIMIC o datetime) a datetime.
    if isdatetime(x), t = x; return, end
    x = string(x);
    t = NaT(size(x));
    ok = ~ismissing(x) & strlength(x) > 0;
    try
        t(ok) = datetime(x(ok), 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    catch
        t(ok) = datetime(x(ok));
    end
end