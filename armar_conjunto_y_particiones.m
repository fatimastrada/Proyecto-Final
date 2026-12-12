%% armar_conjunto_y_particiones.m
% Arma el conjunto de trabajo con el criterio del director:
%   - casos: TODOS los ECG sinusales (sin medicacion) tomados ANTES del
%     primer evento, sin importar cuanto antes (sin el filtro de 365 dias);
%     pueden ser varios por paciente.
%   - sin evento: los pacientes que nunca tuvieron FA ni ACV (lista de
%     controles ya descargada, filtrada y medida).
% y lo divide en AJUSTE / VALIDACION / PRUEBA por PACIENTE (todos los ECG de
% un paciente quedan en la misma particion), con el mismo porcentaje de
% pacientes de cada grupo en cada particion.
%
% Entradas:
%   Excel\ECG_previos\study_id_grupos_finales.csv  (grupo, subject_id, study_id,
%                                                   ecg_time, t_evento, dias_al_evento)
%   Excel\ECG_previos\study_id_FA_ACV.csv          (orden de los eventos en FA,ACV)
%   Controles\lista_controles_final.csv            (pacientes sin evento)
%   Excel\patients.csv                             (edad y sexo)
%   Senales_filtradas_FIR501\ACV, FA, FA,ACV, Control  (.mat filtrados)
% Salida (en Tesis\Conjunto_final):
%   conjunto_particiones.csv  una fila por ECG: grupo, subject_id, study_id,
%                             ecg_time, dias_al_evento, edad_ecg, gender,
%                             fecha_inconsistente, ruta, particion
%   resumen_particiones.csv   cantidad de ECG y pacientes por grupo y particion
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_EXCEL   = fullfile(DIR_TESIS, 'Excel');
RUTA_CASOS  = fullfile(DIR_EXCEL, 'ECG_previos', 'study_id_grupos_finales.csv');
RUTA_FA_ACV = fullfile(DIR_EXCEL, 'ECG_previos', 'study_id_FA_ACV.csv');
RUTA_CTRL   = fullfile(DIR_TESIS, 'Controles', 'lista_controles_final.csv');
RUTA_PAT    = fullfile(DIR_EXCEL, 'patients.csv');
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
DIR_SALIDA  = fullfile(DIR_TESIS, 'Conjunto_final');

FRAC_PRUEBA     = 0.10;   % % de pacientes de cada grupo para PRUEBA
FRAC_VALIDACION = 0.10;   % % de pacientes de cada grupo para VALIDACION (el resto: AJUSTE)
SEMILLA         = 2026;   % fija: la particion siempre sale igual
EXCLUIR_FECHA_INCONSISTENTE = true;   % |anio ECG - anchor_year| > 14
%% =============================================================

if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end

%% ---------------- casos: todos los ECG previos ----------------
C = readtable(RUTA_CASOS, 'TextType', 'string');
C = C(:, {'grupo','subject_id','study_id','ecg_time','dias_al_evento'});
fprintf('Casos en %s: %d ECG de %d pacientes\n', 'study_id_grupos_finales.csv', ...
        height(C), numel(unique(C.subject_id)));
if any(C.dias_al_evento < 0), error('Hay ECG posteriores al evento en la lista de casos.'); end

% un mismo ECG no puede estar en dos grupos
[~, iu] = unique(C.study_id, 'stable');
if numel(iu) < height(C)
    fprintf('ATENCION: %d study_id repetidos en la lista de casos (se deja el primero)\n', height(C) - numel(iu));
    C = C(iu, :);
end
% un paciente, un grupo (igual que en la Seccion 6.3.6): los pacientes del
% grupo FA,ACV tienen ademas ECG previos a uno solo de los eventos, que
% figuran en ACV o en FA. Esos ECG se excluyen y el paciente queda solo en FA,ACV.
pacMixtos = unique(C.subject_id(C.grupo == "FA,ACV"));
sacar = C.grupo ~= "FA,ACV" & ismember(C.subject_id, pacMixtos);
fprintf('ECG de pacientes FA,ACV que figuraban en ACV o FA (se excluyen): %d de %d pacientes\n', ...
        sum(sacar), numel(unique(C.subject_id(sacar))));
C = C(~sacar, :);
[gp, ~] = findgroups(C.subject_id);
nGr = splitapply(@(g) numel(unique(g)), C.grupo, gp);
if any(nGr > 1)
    fprintf('ATENCION: %d pacientes siguen apareciendo en mas de un grupo\n', sum(nGr > 1));
end

%% ---------------- sin evento ----------------
K = readtable(RUTA_CTRL, 'TextType', 'string');
K = K(:, {'subject_id','study_id','ecg_time'});
K.grupo = repmat("Sin evento", height(K), 1);
K.dias_al_evento = nan(height(K), 1);
[~, iu] = unique(K.study_id, 'stable'); K = K(iu, :);
fprintf('Sin evento: %d ECG de %d pacientes\n', height(K), numel(unique(K.subject_id)));
if ~isdatetime(C.ecg_time), C.ecg_time = datetime(C.ecg_time); end
if ~isdatetime(K.ecg_time), K.ecg_time = datetime(K.ecg_time); end
comun = intersect(C.subject_id, K.subject_id);
if ~isempty(comun)
    fprintf('ATENCION: %d pacientes sin evento figuran tambien como casos: se sacan de "sin evento"\n', numel(comun));
    K = K(~ismember(K.subject_id, comun), :);
end
T = [C; K(:, C.Properties.VariableNames)];

%% ---------------- archivo .mat de cada ECG ----------------
% solo la carpeta principal de cada grupo (copia_desde_FA son copias)
carpetas = {"ACV", "ACV"; "FA", "FA"; "FA,ACV", "FA,ACV"; "Sin evento", "Control"};
T.ruta = strings(height(T), 1);
for c = 1:size(carpetas, 1)
    a = dir(fullfile(DIR_SENALES, carpetas{c, 2}, '*.mat'));
    if isempty(a), fprintf('ATENCION: carpeta vacia o inexistente: %s\n', carpetas{c, 2}); continue, end
    sid = str2double(erase(string({a.name}), ".mat"));
    rut = string(fullfile({a.folder}, {a.name}));
    en = T.grupo == carpetas{c, 1};
    [esta, pos] = ismember(T.study_id(en), sid);
    r = strings(sum(en), 1); r(esta) = rut(pos(esta));
    T.ruta(en) = r;
end
sinArchivo = T.ruta == "";
fprintf('\nECG sin archivo .mat (no descargados o con error de filtrado): %d\n', sum(sinArchivo));
if any(sinArchivo), disp(groupcounts(T(sinArchivo, :), 'grupo')); end
T = T(~sinArchivo, :);

%% ---------------- edad, sexo y fechas ----------------
pat = readtable(RUTA_PAT);
pat = pat(:, {'subject_id','gender','anchor_age','anchor_year'});
T = outerjoin(T, pat, 'Keys', 'subject_id', 'MergeKeys', true, 'Type', 'left');
T.edad_ecg = T.anchor_age + (year(T.ecg_time) - T.anchor_year);
T.fecha_inconsistente = double(abs(year(T.ecg_time) - T.anchor_year) > 14);
fprintf('ECG con fecha inconsistente: %d\n', sum(T.fecha_inconsistente));
if EXCLUIR_FECHA_INCONSISTENTE
    T = T(T.fecha_inconsistente == 0, :);
end

% orden de los eventos en FA,ACV
F = readtable(RUTA_FA_ACV);
T.FA_antes_que_ACV = nan(height(T), 1);
[esta, pos] = ismember(T.study_id, F.study_id);
v = F.FA_antes_que_ACV; if iscell(v), v = strcmpi(v, 'true') | strcmp(v, '1'); end
T.FA_antes_que_ACV(esta) = double(v(pos(esta)));

%% ---------------- particion por paciente ----------------
% Cada PACIENTE recibe una sola particion. Para estratificar se usa el grupo
% del paciente; si un paciente tiene ECG en mas de un grupo, se informa y se
% lo estratifica en el de mayor prioridad (FA,ACV > ACV > FA > Sin evento).
T = T(~isnan(T.subject_id), :);
[pacs, ~, ip] = unique(T.subject_id);
prioridad = ["FA,ACV", "ACV", "FA", "Sin evento"];
grupo_pac = strings(numel(pacs), 1); combo = strings(numel(pacs), 1);
for k = 1:numel(pacs)
    gk = unique(T.grupo(ip == k));
    combo(k) = strjoin(sort(gk)', " + ");
    grupo_pac(k) = prioridad(find(ismember(prioridad, gk), 1));
end
multi = contains(combo, " + ");
if any(multi)
    fprintf('\nATENCION: %d pacientes tienen ECG en mas de un grupo:\n', sum(multi));
    [cu, ~, ic] = unique(combo(multi));
    for j = 1:numel(cu), fprintf('   %-30s %d pacientes\n', cu(j), sum(ic == j)); end
    fprintf('   Se estratifican segun el grupo de mayor prioridad; todos sus ECG van a la misma particion.\n');
end

rng(SEMILLA);
part_pac = strings(numel(pacs), 1);
grupos = ["ACV", "FA", "FA,ACV", "Sin evento"];
for g = grupos
    idxp = find(grupo_pac == g);
    idxp = idxp(randperm(numel(idxp)));
    nP = round(FRAC_PRUEBA * numel(idxp));
    nV = round(FRAC_VALIDACION * numel(idxp));
    part_pac(idxp(1:nP)) = "prueba";
    part_pac(idxp(nP+1:nP+nV)) = "validacion";
    part_pac(idxp(nP+nV+1:end)) = "ajuste";
end
T.particion = part_pac(ip);

% verificacion: ningun paciente en dos particiones
[gp, ~] = findgroups(T.subject_id);
if any(splitapply(@(x) numel(unique(x)), T.particion, gp) > 1)
    error('Hay pacientes en mas de una particion.');
end

%% ---------------- guardar y resumen ----------------
T = sortrows(T, {'grupo', 'subject_id', 'ecg_time'});
writetable(T, fullfile(DIR_SALIDA, 'conjunto_particiones.csv'));

part = ["ajuste", "validacion", "prueba"];
filas = {};
fprintf('\n%-12s', 'Grupo');
for pt = part, fprintf('%-24s', pt + " (ECG / pac.)"); end
fprintf('%-24s\n', 'Total (ECG / pac.)');
for g = grupos
    fprintf('%-12s', g);
    for pt = part
        e = T.grupo == g & T.particion == pt;
        nE = sum(e); nPac = numel(unique(T.subject_id(e)));
        fprintf('%-24s', sprintf('%d / %d', nE, nPac));
        filas(end+1, :) = {g, pt, nE, nPac}; %#ok<SAGROW>
    end
    e = T.grupo == g;
    fprintf('%-24s\n', sprintf('%d / %d', sum(e), numel(unique(T.subject_id(e)))));
end
R = cell2table(filas, 'VariableNames', {'grupo','particion','n_ECG','n_pacientes'});
writetable(R, fullfile(DIR_SALIDA, 'resumen_particiones.csv'));

gc1 = groupcounts(T(T.grupo ~= "Sin evento", :), 'subject_id');
gc2 = groupcounts(T(T.grupo == "Sin evento", :), 'subject_id');
fprintf('\nECG por paciente (mediana): casos %.0f | sin evento %.0f\n', ...
    median(gc1.GroupCount), median(gc2.GroupCount));
d = T.dias_al_evento(T.grupo ~= "Sin evento");
fprintf('Dias al evento (casos): mediana %.0f | < 1 dia: %d | < 30 dias: %d | < 365 dias: %d\n', ...
        median(d, 'omitnan'), sum(d < 1), sum(d < 30), sum(d < 365));
fprintf('\nGuardado en: %s\n', DIR_SALIDA);