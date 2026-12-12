%% comorbilidades_previas.m
% Para cada ECG del conjunto de trabajo, marca las comorbilidades
% diagnosticadas ANTES de la fecha del ECG (en internaciones cuya fecha de
% alta es anterior al ECG). Los diagnosticos de la internacion en curso no se
% usan, porque se codifican al alta (todavia no se conocen al tomar el ECG).
% No se incluyen la FA ni el ACV, que son los eventos a predecir.
%
% Entradas: Conjunto_final\conjunto_particiones.csv, Excel\diagnoses_icd.csv,
%           Excel\admissions.csv
% Salida:   Conjunto_final\comorbilidades_por_ecg.csv
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
RUTA_CONJ = fullfile(DIR_TESIS, 'Conjunto_final', 'conjunto_particiones.csv');
RUTA_DX   = fullfile(DIR_TESIS, 'Excel', 'diagnoses_icd.csv');
RUTA_ADM  = fullfile(DIR_TESIS, 'Excel', 'admissions.csv');
RUTA_OUT  = fullfile(DIR_TESIS, 'Conjunto_final', 'comorbilidades_por_ecg.csv');

% nombre | prefijos CIE-10 | prefijos CIE-9
COMORB = {
  'hipertension',        ["I10","I11","I12","I13","I15","I16"],      ["401","402","403","404","405"]
  'diabetes',            ["E08","E09","E10","E11","E13"],            ["250"]
  'insuf_cardiaca',      ["I50","I110","I130","I132"],               ["428","40201","40211","40291","40401","40403","40411","40413","40491","40493"]
  'cardiopatia_isquemica',["I20","I21","I22","I23","I24","I25"],     ["410","411","412","413","414"]
  'valvulopatia',        ["I05","I06","I07","I08","I34","I35","I36","I37"], ["394","395","396","397","424"]
  'EPOC',                ["J43","J44"],                              ["491","492","496"]
  'enf_renal_cronica',   ["N18"],                                    ["585"]
  'obesidad',            ["E66"],                                    ["2780"]
  'hipertiroidismo',     ["E05"],                                    ["242"]
  'apnea_suenio',        ["G473"],                                   ["32723","78057"]
  'enf_vascular_perif',  ["I70","I71","I72","I73"],                  ["440","441","442","443"]
};
%% =============================================================

C = readtable(RUTA_CONJ, 'TextType', 'string');
if ~isdatetime(C.ecg_time), C.ecg_time = datetime(C.ecg_time); end
fprintf('ECG del conjunto: %d (%d pacientes)\n', height(C), numel(unique(C.subject_id)));

fprintf('Leyendo admissions...\n');
o = detectImportOptions(RUTA_ADM);
o.SelectedVariableNames = {'subject_id','hadm_id','dischtime'};
adm = readtable(RUTA_ADM, o);
if ~isdatetime(adm.dischtime), adm.dischtime = datetime(adm.dischtime); end
adm = adm(ismember(adm.subject_id, C.subject_id), :);

fprintf('Leyendo diagnoses_icd (puede tardar)...\n');
o = detectImportOptions(RUTA_DX);
o.SelectedVariableNames = {'subject_id','hadm_id','icd_code','icd_version'};
o = setvartype(o, 'icd_code', 'string');
dx = readtable(RUTA_DX, o);
dx = dx(ismember(dx.subject_id, C.subject_id), :);
dx.icd_code = upper(strtrim(dx.icd_code));
[esta, pos] = ismember(dx.hadm_id, adm.hadm_id);
dx = dx(esta, :); dx.disch = adm.dischtime(pos(esta));
fprintf('Diagnosticos de los pacientes del conjunto: %d\n', height(dx));

% internaciones previas a cada ECG (contacto con el sistema de salud)
C.n_internaciones_previas = zeros(height(C), 1);
[gA, sA] = findgroups(adm.subject_id);
altas = splitapply(@(t) {sort(t)}, adm.dischtime, gA);
[tiene, ia] = ismember(C.subject_id, sA);
for i = find(tiene)'
    C.n_internaciones_previas(i) = sum(altas{ia(i)} < C.ecg_time(i));
end

% cada comorbilidad: primera alta con ese diagnostico, comparada con la fecha del ECG
for k = 1:size(COMORB, 1)
    nom = COMORB{k,1};
    m = (dx.icd_version == 10 & startsWith(dx.icd_code, COMORB{k,2})) | ...
        (dx.icd_version == 9  & startsWith(dx.icd_code, COMORB{k,3}));
    C.(nom) = zeros(height(C), 1);
    if any(m)
        [g, subj] = findgroups(dx.subject_id(m));
        primera = splitapply(@min, dx.disch(m), g);
        [t, p] = ismember(C.subject_id, subj);
        C.(nom)(t) = double(primera(p(t)) < C.ecg_time(t));
    end
end

cols = [{'study_id','subject_id','grupo','particion','n_internaciones_previas'}, COMORB(:,1)'];
writetable(C(:, cols), RUTA_OUT);

fprintf('\nPorcentaje de ECG con cada comorbilidad previa:\n');
grupos = ["ACV", "FA", "FA,ACV", "Sin evento"];
fprintf('%-24s', ''); fprintf('%12s', grupos); fprintf('\n');
for nom = [{'n_internaciones_previas'}, COMORB(:,1)']
    fprintf('%-24s', nom{1});
    for g = grupos
        x = C.(nom{1})(C.grupo == g);
        if strcmp(nom{1}, 'n_internaciones_previas'), fprintf('%12.1f', median(x));
        else, fprintf('%11.1f%%', 100*mean(x)); end
    end
    fprintf('\n');
end
fprintf('(n_internaciones_previas: mediana)\nGuardado en %s\n', RUTA_OUT);