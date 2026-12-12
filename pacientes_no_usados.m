%% pacientes_no_usados.m
% ¿Hay pacientes de MIMIC-IV-ECG que NO se usaron en el conjunto de trabajo
% y que podrian formar una particion de prueba NUEVA (nunca vista)?
%
% Para cada paciente de MIMIC-IV-ECG:
%   1) se define su grupo con los MISMOS criterios del trabajo:
%        FA      : algun ECG informado con FA/aleteo o diagnostico CIE de FA
%        ACV     : diagnostico CIE de ACV o grupo diagnostico (DRG) de ACV
%        FA,ACV  : ambos
%        Sin evento: ninguno de los dos y >= 365 dias de seguimiento
%      La fecha del evento es la PRIMERA evidencia (ECG con FA o ingreso de la
%      internacion con el codigo).
%   2) se buscan sus ECG ELEGIBLES: informados en ritmo sinusal (sin FA,
%      aleteo ni marcapasos), adulto, fecha consistente y, en los casos,
%      ANTERIORES al primer evento.
%   3) se compara con conjunto_particiones.csv: usados / no usados.
%
% No aplica la exclusion por medicacion (requiere emar y tarda mucho). Por eso
% los "no usados" son un MAXIMO: una parte se perderia al pasar por
% seleccion_ecg_sin_medicacion. El script guarda la lista de ECG no usados con
% la columna study_id, lista para pasarla por ese script si vale la pena.
%
% Los criterios de grupo son una reconstruccion: el script informa tambien
% cuantos pacientes del conjunto reconoce como elegibles (control de
% coherencia). Si ese porcentaje es bajo, los criterios no coinciden con los
% originales y los numeros hay que tomarlos con cautela.
%
% Entradas (Tesis\Excel): machine_measurements.csv, diagnoses_icd.csv,
%   admissions.csv, drgcodes.csv, patients.csv
%   Tesis\Conjunto_final\conjunto_particiones.csv
% Salidas (Tesis\Conjunto_final):
%   resumen_pacientes_no_usados.csv  conteo por grupo
%   ecg_no_usados.csv                un ECG elegible por fila de pacientes no usados
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_EXCEL = fullfile(DIR_TESIS, 'Excel');
RUTA_MM   = fullfile(DIR_EXCEL, 'machine_measurements.csv');
RUTA_DX   = fullfile(DIR_EXCEL, 'diagnoses_icd.csv');
RUTA_ADM  = fullfile(DIR_EXCEL, 'admissions.csv');
RUTA_DRG  = fullfile(DIR_EXCEL, 'drgcodes.csv');
RUTA_PAT  = fullfile(DIR_EXCEL, 'patients.csv');
RUTA_CONJ = fullfile(DIR_TESIS, 'Conjunto_final', 'conjunto_particiones.csv');
DIR_SAL   = fullfile(DIR_TESIS, 'Conjunto_final');

SEG_MIN_DIAS = 365;     % seguimiento minimo de los sin evento (igual que los controles)
% Textos de los informes (los mismos de la seleccion de cohortes y controles)
PAT_SINUSAL  = "sinus rhythm";
PAT_EXCL_ECG = ["atrial fibrillation", "atrial flutter", "paced", "pacemaker"];
PAT_FA       = ["atrial fibrillation", "atrial flutter"];
% Codigos CIE
ICD10_FA  = ["I48"];                        ICD9_FA  = ["42731", "42732"];
ICD10_ACV = ["I60","I61","I62","I63","I64"]; ICD9_ACV = ["430","431","432","433","434","436"];
DRG_ACV   = ["STROKE", "INTRACRANIAL HEMORRHAGE", "CEREBRAL INFARCTION", ...
             "CEREBROVASCULAR", "TRANSIENT ISCHEMI"];
%% =============================================================

%% ---------------- ECG: informes y fechas ----------------
fprintf('Leyendo machine_measurements (puede tardar)...\n');
o = detectImportOptions(RUTA_MM);
repCols = o.VariableNames(startsWith(o.VariableNames, 'report_'));
o.SelectedVariableNames = [{'subject_id', 'study_id', 'ecg_time'}, repCols];
o = setvartype(o, [{'ecg_time'}, repCols], 'string');
mm = readtable(RUTA_MM, o);
R = mm{:, repCols}; R(ismissing(R)) = "";
rep = lower(join(R, " ", 2)); clear R
mm = mm(:, {'subject_id', 'study_id', 'ecg_time'});
mm.ecg_time = a_fecha(mm.ecg_time);
mm.es_FA = false(height(mm), 1);
for k = 1:numel(PAT_FA), mm.es_FA = mm.es_FA | contains(rep, PAT_FA(k)); end
mm.sinusal = contains(rep, PAT_SINUSAL);
for k = 1:numel(PAT_EXCL_ECG), mm.sinusal = mm.sinusal & ~contains(rep, PAT_EXCL_ECG(k)); end
clear rep
mm = mm(~isnat(mm.ecg_time), :);
fprintf('  ECG: %d de %d pacientes\n', height(mm), numel(unique(mm.subject_id)));

%% ---------------- internaciones y diagnosticos ----------------
fprintf('Leyendo admissions y diagnoses_icd...\n');
o = detectImportOptions(RUTA_ADM);
o.SelectedVariableNames = {'subject_id', 'hadm_id', 'admittime', 'dischtime'};
o = setvartype(o, {'admittime', 'dischtime'}, 'string');
adm = readtable(RUTA_ADM, o);
adm.admittime = a_fecha(adm.admittime); adm.dischtime = a_fecha(adm.dischtime);

o = detectImportOptions(RUTA_DX);
o.SelectedVariableNames = {'subject_id', 'hadm_id', 'icd_code', 'icd_version'};
o = setvartype(o, 'icd_code', 'string');
dx = readtable(RUTA_DX, o);
dx.icd_code = upper(strtrim(dx.icd_code));
dx = dx(ismember(dx.subject_id, mm.subject_id), :);
[esta, pos] = ismember(dx.hadm_id, adm.hadm_id);
dx.ingreso = NaT(height(dx), 1);
dx.ingreso(esta) = adm.admittime(pos(esta));

esFA_dx  = (dx.icd_version == 10 & startsWith(dx.icd_code, ICD10_FA))  | (dx.icd_version == 9 & startsWith(dx.icd_code, ICD9_FA));
esACV_dx = (dx.icd_version == 10 & startsWith(dx.icd_code, ICD10_ACV)) | (dx.icd_version == 9 & startsWith(dx.icd_code, ICD9_ACV));

o = detectImportOptions(RUTA_DRG);
o.SelectedVariableNames = {'subject_id', 'hadm_id', 'description'};
o = setvartype(o, 'description', 'string');
drg = readtable(RUTA_DRG, o);
esACV_drg = false(height(drg), 1);
for k = 1:numel(DRG_ACV), esACV_drg = esACV_drg | contains(upper(drg.description), DRG_ACV(k)); end
drg = drg(esACV_drg, :);
[esta, pos] = ismember(drg.hadm_id, adm.hadm_id);
drg.ingreso = NaT(height(drg), 1);
drg.ingreso(esta) = adm.admittime(pos(esta));

%% ---------------- primera fecha de cada evento por paciente ----------------
pacs = unique(mm.subject_id);
tFA  = primera_fecha(pacs, [mm.subject_id(mm.es_FA); dx.subject_id(esFA_dx)], ...
                           [mm.ecg_time(mm.es_FA);  dx.ingreso(esFA_dx)]);
tACV = primera_fecha(pacs, [dx.subject_id(esACV_dx); drg.subject_id], ...
                           [dx.ingreso(esACV_dx);    drg.ingreso]);
% pacientes con el evento pero sin fecha (internacion sin fecha): se marcan aparte
conFA  = ismember(pacs, [mm.subject_id(mm.es_FA); dx.subject_id(esFA_dx)]);
conACV = ismember(pacs, [dx.subject_id(esACV_dx); drg.subject_id]);

grupo = repmat("Sin evento", numel(pacs), 1);
grupo(conFA & ~conACV) = "FA";
grupo(~conFA & conACV) = "ACV";
grupo(conFA & conACV)  = "FA,ACV";
tEvento = min(tFA, tACV);                 % primer evento (NaT si no hay)

% ultimo contacto documentado (para el seguimiento de los sin evento)
[g, s] = findgroups(mm.subject_id);
ultECG = splitapply(@max, mm.ecg_time, g);
ult = ultECG(ismember(s, pacs));
adm2 = adm(~isnat(adm.dischtime), :);
[gA, sA] = findgroups(adm2.subject_id);
ultAdm = splitapply(@max, adm2.dischtime, gA);
[t, p] = ismember(pacs, sA);
ult(t) = max(ult(t), ultAdm(p(t)));

%% ---------------- ECG elegibles ----------------
pat = readtable(RUTA_PAT);
pat = pat(:, {'subject_id', 'anchor_age', 'anchor_year'});
E = mm(mm.sinusal, {'subject_id', 'study_id', 'ecg_time'});
E = innerjoin(E, pat, 'Keys', 'subject_id');
dif = year(E.ecg_time) - E.anchor_year;
E = E(abs(dif) <= 14 & E.anchor_age + dif >= 18, :);
[~, ip] = ismember(E.subject_id, pacs);
E.grupo   = grupo(ip);
E.t_evento = tEvento(ip);
E.dias_al_evento = days(E.t_evento - E.ecg_time);
E.seguimiento = days(ult(ip) - E.ecg_time);
esCaso = E.grupo ~= "Sin evento";
ok = (esCaso & E.dias_al_evento > 0) | (~esCaso & E.seguimiento >= SEG_MIN_DIAS);
E = E(ok, :);

%% ---------------- usados / no usados ----------------
C = readtable(RUTA_CONJ, 'TextType', 'string');
usados = unique(C.subject_id);
E.usado = ismember(E.subject_id, usados);

fprintf('\nControl de coherencia: de %d pacientes del conjunto, %d (%.1f %%) cumplen\n', ...
        numel(usados), numel(intersect(usados, E.subject_id)), ...
        100 * numel(intersect(usados, E.subject_id)) / numel(usados));
fprintf('los criterios reconstruidos (si es bajo, revisar los criterios de grupo).\n');

grupos = ["FA", "ACV", "FA,ACV", "Sin evento"];
filas = cell(numel(grupos), 6);
fprintf('\n%-11s %12s %12s %12s %14s\n', 'Grupo', 'Elegibles', 'Usados', 'No usados', 'ECG no usados');
for i = 1:numel(grupos)
    e = E(E.grupo == grupos(i), :);
    nEl = numel(unique(e.subject_id));
    nUs = numel(unique(e.subject_id(e.usado)));
    nNo = numel(unique(e.subject_id(~e.usado)));
    filas(i, :) = {grupos(i), nEl, nUs, nNo, sum(~e.usado), ...
                   median(e.dias_al_evento(~e.usado), 'omitnan')};
    fprintf('%-11s %12d %12d %12d %14d\n', grupos(i), nEl, nUs, nNo, sum(~e.usado));
end
Rz = cell2table(filas, 'VariableNames', {'grupo', 'pacientes_elegibles', 'pacientes_usados', ...
                 'pacientes_no_usados', 'ECG_no_usados', 'mediana_dias_al_evento_no_usados'});
writetable(Rz, fullfile(DIR_SAL, 'resumen_pacientes_no_usados.csv'));

% cercania al evento de los casos no usados (los lejanos aportan poco)
fprintf('\nCasos no usados segun el ECG mas cercano al evento:\n');
for gname = ["FA", "ACV", "FA,ACV"]
    e = E(E.grupo == gname & ~E.usado, :);
    if isempty(e), continue, end
    [gg, ~] = findgroups(e.subject_id);
    cerca = splitapply(@min, e.dias_al_evento, gg);
    fprintf('  %-7s: %d pacientes | <= 1 anio: %d | 1-3 anios: %d | > 3 anios: %d\n', gname, ...
            numel(cerca), sum(cerca <= 365), sum(cerca > 365 & cerca <= 3*365), sum(cerca > 3*365));
end

N = E(~E.usado, {'subject_id', 'study_id', 'ecg_time', 'grupo', 'dias_al_evento'});
writetable(N, fullfile(DIR_SAL, 'ecg_no_usados.csv'));
fprintf('\nGuardado: resumen_pacientes_no_usados.csv y ecg_no_usados.csv en %s\n', DIR_SAL);
fprintf(['\nComo leerlo: para una prueba nueva hacen falta sobre todo CASOS no usados.\n' ...
         'Como referencia, la prueba actual tiene ~10 %% de los pacientes de cada grupo.\n' ...
         'Si los casos de FA no usados son unos cientos o mas (despues de la medicacion),\n' ...
         'la prueba nueva es posible; si son pocas decenas, no alcanza.\n']);

%% ======================= funciones =======================
function t = primera_fecha(pacs, subj, fechas)
% Primera fecha (minimo, sin NaT) de cada paciente de pacs.
    t = NaT(numel(pacs), 1);
    ok = ~isnat(fechas);
    subj = subj(ok); fechas = fechas(ok);
    if isempty(subj), return, end
    [g, s] = findgroups(subj);
    m = splitapply(@min, fechas, g);
    [esta, pos] = ismember(pacs, s);
    t(esta) = m(pos(esta));
end

function t = a_fecha(x)
% Convierte texto ISO de MIMIC (o datetime) a datetime.
    if isdatetime(x), t = x; return, end
    x = string(x);
    t = NaT(size(x));
    okf = ~ismissing(x) & strlength(x) > 0;
    try
        t(okf) = datetime(x(okf), 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    catch
        t(okf) = datetime(x(okf));
    end
end