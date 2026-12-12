%% calcular_caracteristicas_prueba_nueva.m
% COPIA de calcular_caracteristicas_P.m ya configurada para la PRUEBA NUEVA
% (pacientes nunca usados, armados con armar_prueba_nueva.m y bajados con
% descargar_filtrar_prueba_nueva.m). El calculo es IDENTICO a la version v8;
% solo cambian: RUTA_SEL (conjunto_prueba_nueva.csv), PARTICIONES ({'prueba_nueva'}),
% N_PRUEBA (0 = todos) y VERSION ('v8_prueba_nueva', para no mezclar checkpoints).
% Salida: Caracteristicas_onda_P\caracteristicas_onda_P_v8_prueba_nueva_<N>.csv
% Para ir mas rapido: varias ventanas de MATLAB con PARTE = [k K].
%
%% calcular_caracteristicas_P.m
% Calcula, para cada ECG del conjunto de trabajo (Conjunto_final\conjunto_particiones.csv,
% armado con armar_conjunto_y_particiones.m: todos los ECG previos al evento y
% los pacientes sin evento, con su particion ajuste/validacion/prueba), los
% parametros de la onda P asociados a FA y ACV (documento Onda_P_FA_ACV).
%
% Usa la delineacion final de delinear_P.m (inicio y fin de la P combinados
% en 7 derivaciones, con regularizacion y correccion de sesgo) y mide cada
% derivacion dentro de esos limites, respecto de la linea de base ANTERIOR
% a la P de cada latido (mediana de 30 ms que terminan 5 ms antes del
% inicio; ver segmento.m). Los valores del registro son la mediana de los
% latidos con P.
%
% Parametros y derivacion en la que se miden:
%   Duracion global ......... todas (limites combinados de delinear_P)
%   PR ...................... todas (inicio de P a inicio del QRS)
%   Voltaje en I ............ I
%   Amplitud, area .......... II
%   PWPT .................... II (al pico positivo) y V1 (a la mayor deflexion)
%   Muescas / P bifida ...... II
%   PTFV1, DTNPV1 ........... V1 (bordes de la porcion terminal en los cruces por cero)
%   Bifasismo (+/-) ......... II, III y aVF (BIA avanzado: en las tres)
%   Eje de la P ............. I y aVF (y p_axis del equipo)
%   Dispersion .............. II, I, III, aVF, aVL, V1, V2 (7 de las 12 derivaciones)
%   Extrasistoles auric. .... II (RR prematuro + QRS habitual + P distinta o ausente)
%   BIA parcial / avanzado, puntaje MVP: combinacion de los anteriores
%
% No se calcula la morfologia ortogonal (tipos 2 y 3 en X, Y, Z).
%
% Requiere en el path: delinear_P.m (con las 3 lineas de la dispersion),
%   parametros_detector.m, umbrales_P.m, medir_registro.m, segmento.m,
%   ptf_v1.m, quitar_linea_base.m, mejora_P_configuracion.mat y
%   Signal Processing Toolbox (findpeaks).
% Edad, sexo, particion y orden de eventos vienen de conjunto_particiones.csv.
%
% Correr primero con N_PRUEBA = 20 y revisar la salida.
clear; clc;

%% ======================= CONFIGURACION =======================
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
RUTA_SEL    = fullfile(DIR_TESIS, 'Prueba_nueva', 'conjunto_prueba_nueva.csv');   % PRUEBA NUEVA  % trae la ruta de cada .mat
PARTICIONES = {'prueba_nueva'};   % cuales procesar
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');

DIR_EXCEL   = fullfile(DIR_TESIS, 'Excel');
RUTA_MM     = fullfile(DIR_EXCEL, 'machine_measurements.csv');

DIR_SALIDA  = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
N_PRUEBA    = 0;     % cantidad de registros para probar (0 = todos)
MIN_PCT_LATIDOS = 30;
GUARDAR_CADA    = 100;   % checkpoint
VERSION     = 'v8_prueba_nueva';      % v8: linea isoelectrica en el segmento PQ      % cambia el nombre del checkpoint para no mezclar con corridas viejas
% Resultados ya calculados con el MISMO detector y la MISMA configuracion: esos
% ECG no se vuelven a procesar (se copian sus caracteristicas).
REUSAR      = {};   % v8 cambia la linea isoelectrica: no se reutilizan resultados anteriores
% Para correr en varias ventanas de MATLAB a la vez: en cada ventana poner
% PARTE = [k K] con k = 1..K (por ejemplo [1 3], [2 3], [3 3]). Cada ventana
% procesa su parte. Al terminar todas, correr una vez con PARTE = [1 1]: junta
% las partes, procesa lo que falte y guarda el CSV final.
PARTE       = [1 1];
%% =============================================================

p = parametros_detector();
U = umbrales_P();
% aviso inofensivo de findpeaks en picos_P (P sin picos sobre la mitad de su amplitud)
warning('off', 'signal:findpeaks:largeMinPeakHeight');

%% ---------------- controles ----------------
if ~isfile(RUTA_SEL),    error('No existe el archivo: %s', RUTA_SEL); end
if ~isfile(ARCH_CONFIG), error('No existe el archivo: %s', ARCH_CONFIG); end
for fn = {'delinear_P','medir_registro','segmento','ptf_v1','quitar_linea_base'}
    if exist(fn{1}, 'file') ~= 2
        error('No se encontro %s.m (agregar su carpeta al path).', fn{1});
    end
end
if exist('findpeaks', 'file') ~= 2
    error('Falta findpeaks (Signal Processing Toolbox).');
end
if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
load(ARCH_CONFIG, 'CFG');

sel = readtable(RUTA_SEL, 'TextType', 'string');
sel = sel(ismember(sel.particion, string(PARTICIONES)), :);
sel.grupo = cellstr(sel.grupo);
if N_PRUEBA > 0
    rng(1);
    idxP = [];
    for g = unique(sel.grupo)'
        ii = find(strcmp(sel.grupo, g{1}));
        idxP = [idxP; ii(randperm(numel(ii), min(numel(ii), ceil(N_PRUEBA/3))))]; %#ok<AGROW>
    end
    sel = sel(idxP, :);
    fprintf('MODO PRUEBA: %d registros\n', height(sel));
end
nSel = height(sel);
fprintf('Registros del conjunto: %d\n', nSel);

%% ---------------- resultados reutilizables ----------------
reuso = table(); idsReuso = [];
if N_PRUEBA == 0
    for r = 1:numel(REUSAR)
        if ~isfile(REUSAR{r}), fprintf('No se reutiliza (no existe): %s\n', REUSAR{r}); continue, end
        R = readtable(REUSAR{r}, 'TextType', 'string');
        R = R(ismember(R.study_id, sel.study_id), :);
        [~, iu] = unique(R.study_id); R = R(iu, :);
        if isempty(reuso), reuso = R; else
            comunes = intersect(reuso.Properties.VariableNames, R.Properties.VariableNames, 'stable');
            reuso = reuso(:, comunes); R = R(:, comunes);
            for v = comunes   % mismo tipo en las dos tablas antes de unirlas
                if isstring(reuso.(v{1})) || isstring(R.(v{1}))
                    reuso.(v{1}) = string(reuso.(v{1})); R.(v{1}) = string(R.(v{1}));
                elseif ~isa(reuso.(v{1}), class(R.(v{1})))
                    reuso.(v{1}) = double(reuso.(v{1})); R.(v{1}) = double(R.(v{1}));
                end
            end
            reuso = [reuso; R];
        end
        fprintf('Se reutilizan %d ECG de %s\n', height(R), REUSAR{r});
    end
    if ~isempty(reuso), idsReuso = reuso.study_id; end
end

% registros que procesa esta ventana
pend = find(~ismember(sel.study_id, idsReuso));
pend = pend(PARTE(1):PARTE(2):end);
fprintf('A calcular en esta ventana (parte %d de %d): %d ECG\n', PARTE(1), PARTE(2), numel(pend));

%% ---------------- checkpoint ----------------
ARCH_PARCIAL = fullfile(DIR_SALIDA, sprintf('caracteristicas_parcial_%s_%d_p%dde%d.mat', ...
                        VERSION, nSel, PARTE(1), PARTE(2)));
filas = {}; hechos = []; errores = {}; marcas = {};
if isfile(ARCH_PARCIAL)
    load(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');
    fprintf('Se retoma desde el checkpoint: %d registros ya procesados\n', numel(hechos));
end
if PARTE(2) == 1   % ventana final: suma lo que calcularon las otras ventanas
    otras = dir(fullfile(DIR_SALIDA, sprintf('caracteristicas_parcial_%s_%d_p*de*.mat', VERSION, nSel)));
    for k = 1:numel(otras)
        if strcmp(fullfile(otras(k).folder, otras(k).name), ARCH_PARCIAL), continue, end
        Q = load(fullfile(otras(k).folder, otras(k).name), 'filas', 'hechos', 'errores', 'marcas');
        nuevos = ~ismember(Q.hechos, hechos);
        idsF = cellfun(@(f) f.study_id, Q.filas);
        filas  = [filas, Q.filas(ismember(idsF, Q.hechos(nuevos)))]; %#ok<AGROW>
        idsM = cellfun(@(m) m.study_id, Q.marcas);
        marcas = [marcas, Q.marcas(ismember(idsM, Q.hechos(nuevos)))]; %#ok<AGROW>
        if ~isempty(Q.errores)
            errores = [errores; Q.errores(ismember([Q.errores{:,1}]', Q.hechos(nuevos)), :)]; %#ok<AGROW>
        end
        hechos = [hechos, Q.hechos(nuevos)]; %#ok<AGROW>
        fprintf('Se suman %d ECG de %s\n', sum(nuevos), otras(k).name);
    end
end

%% ---------------- procesamiento ----------------
avisoDisp = false;
t0 = tic;
for i = pend(:)'
    sid = sel.study_id(i);
    if ismember(sid, hechos), continue, end
    grupo = sel.grupo{i};
    ruta  = char(sel.ruta(i));
    try
        if ~isfile(ruta), error('no existe %s', ruta); end
        S = load(ruta);
        X = double(S.ecg_fir501);
        fs = double(S.fs);
        nombres = strtrim(string(S.sig_name));

        d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);
        if ~isfield(d, 'ON_deriv') && ~avisoDisp
            warning(['delinear_P no devuelve las marcas por derivacion: la dispersion ' ...
                     'queda en NaN. Agregar las 3 lineas indicadas a delinear_P.m.']);
            avisoDisp = true;
        end
        f = medir_registro(X, nombres, fs, d, U);
        f.study_id = sid;
        f.subject_id = sel.subject_id(i);
        f.grupo = string(grupo);
        f.dias_al_evento = sel.dias_al_evento(i);
        f.error = "";
        filas{end+1} = f; %#ok<SAGROW>
        marcas{end+1} = struct('study_id', sid, 'R', d.R, 'qrs_on', d.qrs_on, ...
                               'inicio_P', d.inicio_P, 'fin_P', d.fin_P); %#ok<SAGROW>
    catch ME
        errores(end+1, :) = {sid, string(grupo), string(ME.message)}; %#ok<SAGROW>
        fprintf('  ERROR %d: %s\n', sid, ME.message);
    end
    hechos(end+1) = sid; %#ok<SAGROW>

    if mod(numel(hechos), GUARDAR_CADA) == 0
        save(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');
        el = toc(t0);
        fprintf('%d / %d procesados en esta ventana (%.1f min)\n', numel(hechos), numel(pend), el/60);
    end
end
save(ARCH_PARCIAL, 'filas', 'hechos', 'errores', 'marcas');
if PARTE(2) > 1
    fprintf('\nParte %d de %d terminada. Cuando terminen todas, correr con PARTE = [1 1].\n', PARTE(1), PARTE(2));
    return
end

%% ---------------- tabla ----------------
primeras = {'study_id','subject_id','grupo','dias_al_evento'};
if ~isempty(filas)
    T = struct2table([filas{:}]);
    T = T(:, [primeras, setdiff(T.Properties.VariableNames, primeras, 'stable')]);
end
if ~isempty(reuso)
    % mismas columnas y tipos que lo calculado; grupo, paciente y dias del conjunto
    [~, pos] = ismember(reuso.study_id, sel.study_id);
    Rf = table(reuso.study_id, sel.subject_id(pos), string(sel.grupo(pos)), sel.dias_al_evento(pos), ...
               'VariableNames', primeras);
    if isempty(filas)
        nomb = setdiff(reuso.Properties.VariableNames, [primeras, {'error'}], 'stable');
        nomb = nomb(~startsWith(nomb, {'equipo_','caso_'}) & ~ismember(nomb, extra_cols()));
        for v = nomb, Rf.(v{1}) = reuso.(v{1}); end
        T = Rf;
    else
        for v = setdiff(T.Properties.VariableNames, primeras, 'stable')
            col = T.(v{1});
            if ismember(v{1}, reuso.Properties.VariableNames), x = reuso.(v{1}); else, x = nan(height(reuso), 1); end
            if isstring(col) || iscellstr(col)
                x = string(x); x(ismissing(x)) = ""; if iscellstr(col), x = cellstr(x); end
            else
                x = double(x);
            end
            Rf.(v{1}) = x;
        end
        T = [T; Rf];
    end
    fprintf('Total: %d ECG (%d calculados ahora + %d reutilizados)\n', height(T), numel(filas), height(Rf));
end
[~, iu] = unique(T.study_id, 'stable'); T = T(iu, :);

% mediciones del equipo
if isfile(RUTA_MM)
    o = detectImportOptions(RUTA_MM);
    cols = intersect({'study_id','p_axis','rr_interval','p_onset','p_end','qrs_onset'}, ...
                     o.VariableNames, 'stable');
    o.SelectedVariableNames = cols;
    mm = readtable(RUTA_MM, o);
    mm = mm(ismember(mm.study_id, T.study_id), :);
    [~, ia] = unique(mm.study_id); mm = mm(ia, :);
    for c = setdiff(cols, {'study_id'})
        mm.Properties.VariableNames{c{1}} = ['equipo_' c{1}];
    end
    if ismember('equipo_p_onset', mm.Properties.VariableNames) && ismember('equipo_p_end', mm.Properties.VariableNames)
        mm.equipo_dur_P_ms = mm.equipo_p_end - mm.equipo_p_onset;
        mm.equipo_dur_P_ms(mm.equipo_p_onset > 5000 | mm.equipo_p_end > 5000) = NaN;  % 29999 = sin dato
    end
    T = outerjoin(T, mm, 'Keys', 'study_id', 'MergeKeys', true, 'Type', 'left');
end

% datos del conjunto: particion, fecha, edad, sexo, orden de eventos
extra = intersect({'study_id','particion','ecg_time','gender','anchor_age','anchor_year', ...
                   'edad_ecg','fecha_inconsistente','FA_antes_que_ACV'}, sel.Properties.VariableNames, 'stable');
T = outerjoin(T, sel(:, extra), 'Keys', 'study_id', 'MergeKeys', true, 'Type', 'left');

T = sortrows(T, {'grupo','study_id'});
ARCH_CSV = fullfile(DIR_SALIDA, sprintf('caracteristicas_onda_P_%s_%d.csv', VERSION, height(sel)));
writetable(T, ARCH_CSV);
if ~isempty(errores)
    E = cell2table(errores, 'VariableNames', {'study_id','grupo','mensaje'});
    writetable(E, fullfile(DIR_SALIDA, sprintf('errores_%s_%d.csv', VERSION, height(sel))));
end
save(fullfile(DIR_SALIDA, sprintf('marcas_onda_P_%s_%d.mat', VERSION, height(sel))), 'marcas');

%% ---------------- resumen por grupo ----------------
fprintf('\n=== RESUMEN (%d registros, %d errores) ===\n', height(T), size(errores, 1));
fprintf('Guardado en: %s\n\n', ARCH_CSV);
vars = {'pct_latidos_P','dur_P_ms','PR_ms','volt_I_mV','amp_II_mV','area_II_msmV', ...
        'PWPT_II_ms','PWPT_V1_ms','PTFV1_uVms','prof_terminal_V1_mV','dur_terminal_V1_ms', ...
        'frac_V1_sin_pos','eje_P_calc','dispersion_ms','n_deriv_dispersion','n_ESV', ...
        'frac_II_delineable','QRS_II_negativo','n_deriv_delin'};
flags = {'P_detectada','BIA_parcial','BIA_avanzado','P_corta','P_corta_105','dur_mayor_130', ...
         'dur_mayor_140','PTFV1_anormal_Morris','PTFV1_anormal_ARIC','PTFV1_prof_dur','DTNPV1', ...
         'volt_I_bajo','PWPT_II_prolongado','area_II_anormal','eje_anormal','dispersion_alta', ...
         'P_mellada','ESV_presente','P_V1_negativa','delin_baja_conf'};
grupos = unique(T.grupo);
fprintf('%-22s', 'Mediana (IQR)');
for g = 1:numel(grupos), fprintf('%-24s', grupos(g)); end
fprintf('\n');
for v = vars
    if ~ismember(v{1}, T.Properties.VariableNames), continue, end
    fprintf('%-22s', v{1});
    for g = 1:numel(grupos)
        x = T.(v{1})(T.grupo == grupos(g));
        fprintf('%-24s', sprintf('%.3g (%.3g-%.3g)', median(x, 'omitnan'), ...
                prctile(x, 25), prctile(x, 75)));
    end
    fprintf('\n');
end
fprintf('\n%-22s', 'Porcentaje');
for g = 1:numel(grupos), fprintf('%-24s', grupos(g)); end
fprintf('\n');
for v = flags
    if ~ismember(v{1}, T.Properties.VariableNames), continue, end
    fprintf('%-22s', v{1});
    pct = nan(1, numel(grupos));
    for g = 1:numel(grupos)
        x = T.(v{1})(T.grupo == grupos(g));
        pct(g) = 100*mean(x, 'omitnan');
        fprintf('%-24s', sprintf('%.1f %% (n=%d)', pct(g), sum(~isnan(x))));
    end
    fprintf('\n');
    pv = pct(~isnan(pct));
    if ~isempty(pv) && (all(pv == 0) || all(pv == 100)) && ~strcmp(v{1}, 'P_detectada')
        fprintf('   ^ ATENCION: mismo valor extremo en todos los grupos (revisar umbral o unidades)\n');
    end
end
% diagnostico: delineacion propia de II segun el QRS en II
if all(ismember({'frac_II_delineable','QRS_II_negativo'}, T.Properties.VariableNames))
    negII = T.QRS_II_negativo >= 0.5;
    fprintf('\nII delineable (fraccion de latidos con P), mediana:\n');
    fprintf('  QRS negativo en II (n=%d): %.2f\n', sum(negII), median(T.frac_II_delineable(negII), 'omitnan'));
    fprintf('  QRS no negativo    (n=%d): %.2f\n', sum(~negII & ~isnan(T.QRS_II_negativo)), ...
            median(T.frac_II_delineable(~negII & ~isnan(T.QRS_II_negativo)), 'omitnan'));
end

fprintf('\nPuntaje MVP (0-6), media por grupo:');
for g = 1:numel(grupos)
    fprintf('  %s %.2f', grupos(g), mean(T.MVP_puntaje(T.grupo == grupos(g)), 'omitnan'));
end
fprintf('\n');


function c = extra_cols()
% columnas del CSV que no son caracteristicas de la onda P
    c = {'particion','ecg_time','gender','anchor_age','anchor_year','edad_ecg', ...
         'fecha_inconsistente','FA_antes_que_ACV','seguimiento_dias','error'};
end