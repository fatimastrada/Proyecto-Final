%% seleccionar_ECG_previos_al_evento.m
% Conserva solo los ECG sinusales limpios tomados ANTES del evento:
%   ACV: primera internacion con codigo de ACV (drgcodes + admissions)
%   FA : primer ECG del paciente con FA en el informe automatico
% Guarda los study_id de esos registros.
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
CARPETA_MED   = fullfile(CARPETA_DATOS, 'Medicación_ecg');

RUTA_MM   = fullfile(CARPETA_DATOS, 'machine_measurements.csv');
RUTA_DRG  = fullfile(CARPETA_DATOS, 'drgcodes.csv');
RUTA_ADM  = fullfile(CARPETA_DATOS, 'admissions.csv');
RUTA_ACV  = fullfile(CARPETA_MED,   'study_id_ACV_sinusal_limpios.csv');
RUTA_FA   = fullfile(CARPETA_MED,   'ecg_solo_sinus_rhythm_limpios.csv');

CARPETA_SALIDA = fullfile(CARPETA_DATOS, 'ECG_previos');

MARGEN_H   = 0;   % horas minimas entre el ECG y el evento (0 = cualquier ECG anterior)
CLAVES_ACV = {'CVA','CEREBROVASCULAR','INFARCT','STROKE','INTRACRANIAL'};  % <- las que usaste
CLAVES_FA  = {'atrial fibrillation'};                                       % <- agregar 'atrial flutter' si lo usaste
%% =============================================================

rutas = {RUTA_MM, RUTA_DRG, RUTA_ADM, RUTA_ACV, RUTA_FA};
for k = 1:numel(rutas)
    if ~isfile(rutas{k}), error('No se encuentra: %s', rutas{k}); end
end
if ~exist(CARPETA_SALIDA, 'dir'), mkdir(CARPETA_SALIDA); end

%% 1) machine_measurements: solo las columnas necesarias
fprintf('Leyendo machine_measurements...\n');
opts = detectImportOptions(RUTA_MM);
colsRep = opts.VariableNames(startsWith(opts.VariableNames, 'report_'));
opts.SelectedVariableNames = [{'subject_id','study_id','ecg_time'}, colsRep];
opts = setvartype(opts, [{'ecg_time'}, colsRep], 'string');
mm = readtable(RUTA_MM, opts);
mm.ecg_time = leerFecha(mm.ecg_time);
fprintf('   %d ECG\n', height(mm));

%% 2) ACV: fecha del primer evento por paciente
fprintf('Leyendo drgcodes y admissions...\n');
drg = readtable(RUTA_DRG);
optsA = detectImportOptions(RUTA_ADM);
colsT = {'admittime','dischtime','edregtime'};
optsA = setvartype(optsA, colsT, 'string');
adm = readtable(RUTA_ADM, optsA);
for c = colsT, adm.(c{1}) = leerFecha(adm.(c{1})); end

esACV = contains(upper(string(drg.description)), upper(CLAVES_ACV));
hACV  = unique(drg.hadm_id(esACV));
a = adm(ismember(adm.hadm_id, hACV), {'subject_id','hadm_id','admittime','edregtime'});
a.t_evento = a.admittime;
conGuardia = ~isnat(a.edregtime);
a.t_evento(conGuardia) = min(a.edregtime(conGuardia), a.admittime(conGuardia));
a = a(~isnat(a.t_evento), :);
evACV = primerEvento(a.subject_id, a.t_evento);
fprintf('   %d internaciones con ACV, %d pacientes\n', height(a), height(evACV));

%% 3) FA: fecha del primer ECG con FA por paciente
txt  = lower(join(fillmissing(mm{:, colsRep}, 'constant', ""), " ", 2));
esFA = contains(txt, lower(CLAVES_FA));
evFA = primerEvento(mm.subject_id(esFA), mm.ecg_time(esFA));
fprintf('   %d ECG con FA, %d pacientes\n', sum(esFA), height(evFA));

%% 4) filtrar cada cohorte
resACV = filtrar(RUTA_ACV, mm, evACV, MARGEN_H, 'ACV');
resFA  = filtrar(RUTA_FA,  mm, evFA,  MARGEN_H, 'FA');

%% 5) guardar
% todos los ECG previos, ambos grupos en un solo archivo
todos = [resACV; resFA];
writetable(todos, fullfile(CARPETA_SALIDA, 'study_id_previos_ACV_FA.csv'));

% un ECG por paciente (el mas cercano al evento), ambos grupos
uno = [unoPorPaciente(resACV); unoPorPaciente(resFA)];
writetable(uno, fullfile(CARPETA_SALIDA, 'study_id_previos_ACV_FA_1xpac.csv'));

% listas simples de study_id por grupo
writematrix(resACV.study_id, fullfile(CARPETA_SALIDA, 'study_id_previos_ACV.txt'));
writematrix(resFA.study_id,  fullfile(CARPETA_SALIDA, 'study_id_previos_FA.txt'));

% registros en ambos grupos (pacientes con FA y con ACV)
ambos = intersect(resACV.study_id, resFA.study_id);
fprintf('\nstudy_id presentes en ambos grupos: %d\n', numel(ambos));
fprintf('\nArchivos guardados en: %s\n', CARPETA_SALIDA);

%% ======================= FUNCIONES =======================
function t = leerFecha(s)
    % convierte texto a datetime probando los formatos habituales de MIMIC
    s = string(s);
    t = NaT(size(s));
    formatos = {'yyyy-MM-dd HH:mm:ss', 'yyyy-MM-dd HH:mm', 'dd/MM/yyyy HH:mm:ss', ...
                'dd/MM/yyyy HH:mm', 'yyyy-MM-dd'};
    for f = formatos
        falta = isnat(t) & ~ismissing(s) & strlength(s) > 0;
        if ~any(falta), break; end
        t(falta) = datetime(s(falta), 'InputFormat', f{1}, 'Format', 'yyyy-MM-dd HH:mm:ss');
    end
    nMal = sum(isnat(t) & ~ismissing(s) & strlength(s) > 0);
    if nMal > 0
        warning('%d fechas no se pudieron leer (ejemplo: %s)', nMal, ...
                s(find(isnat(t) & strlength(s) > 0, 1)));
    end
end

function ev = primerEvento(subj, tiempos)
    [g, id] = findgroups(subj);
    t = splitapply(@min, tiempos, g);
    ev = table(id, t, 'VariableNames', {'subject_id', 't_evento'});
end

function r = filtrar(rutaCoh, mm, ev, margenH, nombre)
    coh = readtable(rutaCoh);
    if ismember('study_id', coh.Properties.VariableNames)
        ids = coh.study_id;
    else
        ids = coh{:, 1};
    end
    e = mm(ismember(mm.study_id, ids), {'subject_id','study_id','ecg_time'});
    nIni = height(e);
    e = innerjoin(e, ev, 'Keys', 'subject_id');
    e.horas_al_evento = hours(e.t_evento - e.ecg_time);   % > 0: ECG antes del evento
    r = e(e.horas_al_evento > margenH, :);
    r.dias_al_evento = r.horas_al_evento / 24;
    r.grupo = repmat(string(nombre), height(r), 1);
    r = r(:, {'grupo','subject_id','study_id','ecg_time','t_evento','dias_al_evento'});

    fprintf('\n%s:\n', nombre);
    fprintf('   ECG en la cohorte limpia:        %d (%d pacientes)\n', nIni, ...
            numel(unique(mm.subject_id(ismember(mm.study_id, ids)))));
    fprintf('   con fecha de evento:             %d\n', height(e));
    fprintf('   previos al evento:               %d (%d pacientes)\n', ...
            height(r), numel(unique(r.subject_id)));
    fprintf('   durante o despues del evento:    %d\n', height(e) - height(r));
    if height(r) > 0
        fprintf('   dias al evento: mediana %.0f (IQR %.0f-%.0f)\n', median(r.dias_al_evento), ...
                prctile(r.dias_al_evento, 25), prctile(r.dias_al_evento, 75));
    end
end

function u = unoPorPaciente(r)
    r = sortrows(r, {'subject_id','dias_al_evento'});   % el mas cercano al evento primero
    [~, idx] = unique(r.subject_id, 'first');
    u = r(idx, :);
end