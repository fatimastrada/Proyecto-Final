%% SELECCION DE ECG SIN MEDICACION QUE ALTERE EL ECG - GRUPO CONTROL
% ==========================================================
% Version del script de las cohortes aplicada al pool de controles
% (Controles\pool_controles.csv, armado por seleccionar_controles.m).
% Mismos farmacos, categorias, ventanas y eventos excluidos que en las
% cohortes FA y ACV. Busca en emar.csv los medicamentos que
% pueden alterar el ECG administrados en las horas PREVIAS a cada
% registro. Se conservan solo los study_id en los que NO se administro
% ningun farmaco de las categorias excluyentes antes del ECG.
%
% Fechas: MIMIC-IV aplica a cada paciente un corrimiento de fechas
% (años 2100-2200), pero es el MISMO en todas las tablas del paciente.
% Por eso la diferencia entre charttime (emar) y ecg_time
% (machine_measurements) del mismo subject_id es la diferencia real.
%
% Ventana:
%   - VENTANA_HORAS antes del ECG (24 h por defecto)
%   - VENTANA_LARGA_HORAS para farmacos de vida media muy larga
%     (amiodarona, digoxina, dronedarona)
%
% Solo se cuentan administraciones efectivas: se excluyen los eventos
% "Not Given", "Hold Dose", "Delayed", etc. (columna event_txt).
%
% Salidas (en la carpeta de los CSV):
%   study_id_ACV_sinusal_sin_medicacion.csv
%                               -> study_id seleccionados (ECG limpios)
%   ecg_medicacion_por_ecg.csv  -> una fila por ECG con su estado
%                                  (limpio / alterado / sin_registros_emar),
%                                  indicadores por categoria y farmacos
%   ecg_medicacion_detalle.csv  -> una fila por ECG y farmaco, con la
%                                  cantidad de dosis y la ultima dosis
% ==========================================================

clear; clc;

%% ==========================================================
% CONFIGURACION
% ==========================================================

CARPETA = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';

DIR_CONTROLES = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Prueba_nueva';
ARCHIVO_ECG_SINUSAL = fullfile(DIR_CONTROLES, 'pool_prueba_nueva.csv');
ARCHIVO_MM        = fullfile(CARPETA, 'machine_measurements.csv');
ARCHIVO_EMAR      = fullfile(CARPETA, 'emar.csv');

SALIDA_LIMPIOS = fullfile(DIR_CONTROLES, 'pool_prueba_nueva_limpios.csv');
SALIDA_ECG     = fullfile(DIR_CONTROLES, 'prueba_nueva_medicacion_por_ecg.csv');
SALIDA_DETALLE = fullfile(DIR_CONTROLES, 'prueba_nueva_medicacion_detalle.csv');

VENTANA_HORAS       = 24;          % horas antes del ECG
VENTANA_LARGA_HORAS = 7*24;        % farmacos de vida media larga
FARMACOS_VIDA_LARGA = {'amiodarone', 'digoxin', 'dronedarone'};

FILAS_POR_BLOQUE = 2e6;            % bajar a 5e5 si falta memoria

FORMATO_FECHA = 'yyyy-MM-dd HH:mm:ss';

% Categorias que DESCARTAN un ECG si alguno de sus farmacos se
% administro en la ventana previa. 'QT' no se incluye porque no afecta
% a la onda P; agregarla si se quiere excluir tambien esos ECG.
CATEGORIAS_EXCLUYENTES = {'Onda_P_conduccion', 'Electrolitos', 'Frecuencia'};

% ECG sin ninguna administracion registrada en emar en la ventana previa
% (probablemente tomados fuera de la internacion: guardia, ambulatorio).
% No hay informacion de medicacion para ellos.
%   false -> se descartan (criterio conservador)
%   true  -> se consideran limpios
INCLUIR_SIN_EMAR = true;   % igual que en las cohortes (Tabla 1: limpios sin administraciones)

%% ==========================================================
% CATEGORIAS DE FARMACOS QUE ALTERAN EL ECG
% ==========================================================
% Se busca cada nombre generico al inicio de una palabra del campo
% "medication" (asi "epinephrine" no coincide con "norepinephrine").

categ(1).nombre = 'Onda_P_conduccion';     % P, PR, conduccion auricular/AV
categ(1).farmacos = {'metoprolol','atenolol','carvedilol','labetalol', ...
    'propranolol','esmolol','sotalol','nadolol','bisoprolol','nebivolol', ...
    'diltiazem','verapamil','digoxin','amiodarone','flecainide', ...
    'propafenone','dofetilide','dronedarone','quinidine','mexiletine', ...
    'adenosine','lacosamide','phenytoin','fosphenytoin','carbamazepine', ...
    'oxcarbazepine','lithium','donepezil','rivastigmine','neostigmine', ...
    'pyridostigmine','clonidine','dexmedetomidine','propofol'};

categ(2).nombre = 'Electrolitos';          % K, Mg, Ca (P aplanada / aumentada)
categ(2).farmacos = {'potassium chloride','potassium phosphate', ...
    'potassium citrate','potassium bicarbonate','magnesium sulfate', ...
    'magnesium oxide','calcium gluconate','calcium chloride', ...
    'sodium bicarbonate','furosemide','bumetanide','torsemide', ...
    'hydrochlorothiazide','chlorthalidone','metolazone','spironolactone', ...
    'eplerenone','sodium polystyrene','insulin','acetazolamide'};

categ(3).nombre = 'Frecuencia';            % taquicardia / bradicardia
categ(3).farmacos = {'epinephrine','norepinephrine','dopamine','dobutamine', ...
    'phenylephrine','vasopressin','milrinone','albuterol','levalbuterol', ...
    'salmeterol','formoterol','ipratropium','atropine','glycopyrrolate', ...
    'theophylline','levothyroxine','liothyronine','hydralazine', ...
    'nicardipine','nifedipine','midodrine','methylphenidate','modafinil'};

categ(4).nombre = 'QT';                    % prolongacion del QT
categ(4).farmacos = {'haloperidol','quetiapine','olanzapine','risperidone', ...
    'ziprasidone','aripiprazole','chlorpromazine','ondansetron', ...
    'metoclopramide','prochlorperazine','promethazine','methadone', ...
    'azithromycin','erythromycin','clarithromycin','levofloxacin', ...
    'ciprofloxacin','moxifloxacin','fluconazole','voriconazole', ...
    'citalopram','escitalopram','trazodone','amitriptyline', ...
    'nortriptyline','doxepin','hydroxychloroquine','tacrolimus', ...
    'foscarnet','pentamidine'};

n_cat = numel(categ);

% Presentaciones sin efecto sistemico relevante (colirios, locales...)
EXCLUIR_MED = ['ophth|otic|topical|cream|ointment|\boint\b|lidocaine|' ...
               'diphenoxylate|losartan|rosuvastatin'];

% Eventos que NO son una administracion efectiva
EXCLUIR_EVENTO = '^not\b|\bnot given\b|\bhold\b|^delayed$|not confirmed';

%% ==========================================================
% 1) ECG CON RITMO SINUSAL DE PACIENTES CON ACV
% ==========================================================

fprintf('Leyendo pool de controles...\n');

sin_tab = readtable(ARCHIVO_ECG_SINUSAL, 'VariableNamingRule', 'preserve');
col = find(strcmpi(sin_tab.Properties.VariableNames, 'study_id'), 1);
if isempty(col)
    col = 1;
    fprintf('No se encontro la columna "study_id"; se usa "%s".\n', ...
        sin_tab.Properties.VariableNames{1});
end

ids_ecg = sin_tab{:, col};
if iscell(ids_ecg) || isstring(ids_ecg)
    ids_ecg = str2double(string(ids_ecg));
end
ids_ecg = unique(ids_ecg(~isnan(ids_ecg)));

fprintf('ECG del pool de controles: %d\n', numel(ids_ecg));

%% ==========================================================
% 2) PACIENTE Y HORA DE CADA ECG (machine_measurements)
% ==========================================================

fprintf('Leyendo machine_measurements...\n');

opts = detectImportOptions(ARCHIVO_MM);
opts.SelectedVariableNames = {'subject_id', 'study_id', 'ecg_time'};
opts = setvartype(opts, {'subject_id','study_id'}, 'double');
opts = setvartype(opts, 'ecg_time', 'char');

ecg = readtable(ARCHIVO_MM, opts);
ecg = ecg(ismember(ecg.study_id, ids_ecg), :);
[~, iu] = unique(ecg.study_id);
ecg = ecg(iu, :);

no_encontrados = setdiff(ids_ecg, ecg.study_id);
if ~isempty(no_encontrados)
    fprintf('Atencion: %d study_id no estan en machine_measurements.\n', ...
        numel(no_encontrados));
end

ecg.ecg_time = convertir_fecha(ecg.ecg_time, FORMATO_FECHA);
sin_fecha = isnat(ecg.ecg_time);
if any(sin_fecha)
    fprintf('Atencion: %d ECG sin ecg_time valido se descartan.\n', nnz(sin_fecha));
end
ecg = ecg(~sin_fecha, :);
ecg = sortrows(ecg, {'subject_id', 'ecg_time'});

ids_acv = unique(ecg.subject_id);      % pacientes a buscar en emar

fprintf('ECG a evaluar: %d (de %d pacientes)\n', height(ecg), numel(ids_acv));

%% ==========================================================
% 3) EMAR POR BLOQUES: SOLO PACIENTES CON ACV Y FARMACOS RELEVANTES
% ==========================================================

fprintf('\nLeyendo emar.csv por bloques (puede tardar varios minutos)...\n');

ds = tabularTextDatastore(ARCHIVO_EMAR, ...
    'SelectedVariableNames', {'subject_id','charttime','medication','event_txt'}, ...
    'ReadSize', FILAS_POR_BLOQUE);
ds.SelectedFormats = {'%f', '%q', '%q', '%q'};

cache_med = containers.Map('KeyType','char','ValueType','any');

bloques_rel = {};      % administraciones de farmacos relevantes
bloques_cob = {};      % [subject_id, hora] de CUALQUIER administracion
n_bloque = 0;

while hasdata(ds)

    t = read(ds);
    n_bloque = n_bloque + 1;

    t = t(ismember(t.subject_id, ids_acv), :);

    if ~isempty(t)

        % Solo administraciones efectivas
        ev = lower(string(t.event_txt));
        ev(ismissing(ev)) = "";
        t = t(cellfun(@isempty, regexp(ev, EXCLUIR_EVENTO, 'once')), :);

        tt = convertir_fecha(t.charttime, FORMATO_FECHA);
        ok = ~isnat(tt);
        t = t(ok,:); tt = tt(ok);

        % Cobertura: horas con al menos una administracion (cualquier farmaco)
        hora = floor(datenum(tt) * 24);
        bloques_cob{end+1} = unique([t.subject_id hora], 'rows'); %#ok<SAGROW>

        % Clasificacion de los medicamentos (con cache por nombre)
        med = string(t.medication);
        med(ismissing(med)) = "";
        [u, ~, ic] = unique(med);

        cat_u = zeros(numel(u),1);
        gen_u = strings(numel(u),1);

        for i = 1:numel(u)
            clave = char(u(i));
            if isKey(cache_med, clave)
                v = cache_med(clave);
            else
                v = clasificar(clave, categ, EXCLUIR_MED);
                cache_med(clave) = v;
            end
            cat_u(i) = v{1};
            gen_u(i) = v{2};
        end

        sel = cat_u(ic) > 0;

        if any(sel)
            bloques_rel{end+1} = table( ...
                t.subject_id(sel), tt(sel), med(sel), ...
                gen_u(ic(sel)), cat_u(ic(sel)), ...
                'VariableNames', {'subject_id','charttime','medication', ...
                                  'farmaco','categoria'}); %#ok<SAGROW>
        end
    end

    fprintf('  Bloque %d | administraciones relevantes acumuladas: %d\n', ...
        n_bloque, sum(cellfun(@height, bloques_rel)));
end

if isempty(bloques_rel)
    error('No se encontraron administraciones relevantes en emar.csv.');
end

adm = vertcat(bloques_rel{:});
cob = unique(vertcat(bloques_cob{:}), 'rows');

% Ventana de cada administracion segun el farmaco
adm.ventana_h = VENTANA_HORAS * ones(height(adm),1);
adm.ventana_h(ismember(adm.farmaco, FARMACOS_VIDA_LARGA)) = VENTANA_LARGA_HORAS;

% Ordenar por paciente para buscar rapido
adm = sortrows(adm, {'subject_id', 'charttime'});
[us_adm, ia_adm] = unique(adm.subject_id, 'first');
[~,      ib_adm] = unique(adm.subject_id, 'last');

cob = sortrows(cob, [1 2]);
[us_cob, ia_cob] = unique(cob(:,1), 'first');
[~,      ib_cob] = unique(cob(:,1), 'last');

%% ==========================================================
% 4) CRUCE: MEDICACION PREVIA A CADA ECG
% ==========================================================

fprintf('\nCruzando %d ECG con la medicacion...\n', height(ecg));

n_ecg = height(ecg);

con_emar  = false(n_ecg,1);          % hubo administraciones en la ventana
flag      = false(n_ecg, n_cat);
listas    = strings(n_ecg, n_cat);

det = {};                            % detalle por ECG y farmaco

[tf_adm, loc_adm] = ismember(ecg.subject_id, us_adm);
[tf_cob, loc_cob] = ismember(ecg.subject_id, us_cob);

for e = 1:n_ecg

    t_ecg = ecg.ecg_time(e);

    % ¿Hay registros de emar en las horas previas? (paciente internado)
    if tf_cob(e)
        h = cob(ia_cob(loc_cob(e)):ib_cob(loc_cob(e)), 2);
        h_ecg = floor(datenum(t_ecg) * 24);
        con_emar(e) = any(h <= h_ecg & h >= h_ecg - VENTANA_HORAS);
    end

    if ~tf_adm(e), continue, end

    filas = ia_adm(loc_adm(e)):ib_adm(loc_adm(e));
    horas_antes = hours(t_ecg - adm.charttime(filas));

    dentro = horas_antes >= 0 & horas_antes <= adm.ventana_h(filas);
    if ~any(dentro), continue, end

    filas = filas(dentro);
    horas_antes = horas_antes(dentro);

    [farm_u, ~, ig] = unique(adm.farmaco(filas));

    for j = 1:numel(farm_u)

        m = ig == j;
        c = adm.categoria(filas(find(m,1)));

        flag(e,c) = true;
        if strlength(listas(e,c)) == 0
            listas(e,c) = farm_u(j);
        else
            listas(e,c) = listas(e,c) + ", " + farm_u(j);
        end

        det(end+1,:) = {ecg.subject_id(e), ecg.study_id(e), ...
            datestr(t_ecg, 'yyyy-mm-dd HH:MM:SS'), categ(c).nombre, ...
            char(farm_u(j)), nnz(m), min(horas_antes(m))}; %#ok<SAGROW>
    end
end

%% ==========================================================
% 5) TABLAS DE SALIDA
% ==========================================================

por_ecg = table(ecg.subject_id, ecg.study_id, ...
    string(datestr(ecg.ecg_time, 'yyyy-mm-dd HH:MM:SS')), con_emar, ...
    'VariableNames', {'subject_id','study_id','ecg_time','Con_registros_emar'});

for c = 1:n_cat
    por_ecg.(categ(c).nombre) = flag(:,c);
end
for c = 1:n_cat
    por_ecg.(['Farmacos_' categ(c).nombre]) = listas(:,c);
end

% Estado de cada ECG
idx_excl = find(ismember({categ.nombre}, CATEGORIAS_EXCLUYENTES));
alterado = any(flag(:, idx_excl), 2);

estado = repmat("limpio", n_ecg, 1);
estado(~con_emar) = "sin_registros_emar";
estado(alterado)  = "alterado";          % prioridad: hubo farmaco

por_ecg.Estado = estado;
por_ecg = movevars(por_ecg, 'Estado', 'After', 'ecg_time');

writetable(por_ecg, SALIDA_ECG);

% study_id seleccionados
if INCLUIR_SIN_EMAR
    seleccion = estado ~= "alterado";
else
    seleccion = estado == "limpio";
end

limpios = por_ecg(seleccion, {'subject_id','study_id','ecg_time','Estado'});
writetable(limpios, SALIDA_LIMPIOS);

if ~isempty(det)
    detalle = cell2table(det, 'VariableNames', {'subject_id','study_id', ...
        'ecg_time','categoria','farmaco','dosis_en_ventana', ...
        'horas_desde_ultima_dosis'});
    writetable(detalle, SALIDA_DETALLE);
end

%% ==========================================================
% 6) RESUMEN
% ==========================================================

n_cob = nnz(con_emar);

fprintf('\n===============================================\n');
fprintf('SELECCION DE ECG SIN MEDICACION QUE ALTERE EL ECG\n');
fprintf('===============================================\n');
fprintf('Categorias excluyentes: %s\n', strjoin(CATEGORIAS_EXCLUYENTES, ', '));
fprintf('ECG sinusales evaluados             : %d\n', n_ecg);
fprintf('  Alterados (farmaco antes del ECG)  : %d\n', nnz(estado == "alterado"));
fprintf('  Limpios (con registros de emar)    : %d\n', nnz(estado == "limpio"));
fprintf('  Sin registros de emar en la ventana: %d (%s)\n', ...
    nnz(estado == "sin_registros_emar"), ...
    ternario(INCLUIR_SIN_EMAR, 'incluidos como limpios', 'descartados'));
fprintf('study_id SELECCIONADOS               : %d\n', height(limpios));
fprintf('Guardados en: %s\n', SALIDA_LIMPIOS);

fprintf('\n===============================================\n');
fprintf('CRUCE ECG - MEDICACION (ventana %d h; %d h para %s)\n', ...
    VENTANA_HORAS, VENTANA_LARGA_HORAS, strjoin(FARMACOS_VIDA_LARGA, ', '));
fprintf('===============================================\n');
fprintf('ECG analizados                           : %d\n', n_ecg);
fprintf('ECG con registros de emar en la ventana  : %d (%.1f %%)\n', ...
    n_cob, 100*n_cob/n_ecg);
fprintf(['  (los ECG sin registros probablemente se tomaron fuera de la\n' ...
         '   internacion: para ellos no se sabe si hubo medicacion)\n']);

fprintf('\nSobre los ECG con registros de emar:\n');
for c = 1:n_cat
    fprintf('  %-20s : %5d ECG (%.1f %%)\n', categ(c).nombre, ...
        nnz(flag(:,c) & con_emar), 100*nnz(flag(:,c) & con_emar)/max(n_cob,1));
end

sin_ninguno = con_emar & ~any(flag,2);
fprintf('  %-20s : %5d ECG (%.1f %%)\n', 'Sin farmacos ECG', ...
    nnz(sin_ninguno), 100*nnz(sin_ninguno)/max(n_cob,1));

if ~isempty(det)
    fprintf('\nFarmacos que alteran la onda P mas frecuentes antes del ECG:\n\n');
    dP = detalle(strcmp(detalle.categoria, 'Onda_P_conduccion'), :);
    if height(dP) > 0
        [g, farmaco] = findgroups(string(dP.farmaco));
        n_ecg_farm = splitapply(@numel, dP.study_id, g);
        top = sortrows(table(farmaco, n_ecg_farm), 'n_ecg_farm', 'descend');
        disp(top(1:min(15,height(top)), :));
    end
end

fprintf('Guardado:\n  %s\n  %s\n  %s\n', SALIDA_LIMPIOS, SALIDA_ECG, SALIDA_DETALLE);


%% ==========================================================
% FUNCIONES LOCALES
% ==========================================================

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end


function t = convertir_fecha(x, formato)
% Convierte texto a datetime; si el formato no coincide, intenta
% la deteccion automatica.
    x = string(x);
    t = datetime(x, 'InputFormat', formato);
    malos = isnat(t) & ~ismissing(x) & strlength(x) > 0;
    if any(malos)
        try
            t(malos) = datetime(x(malos));
        catch
        end
    end
end


function v = clasificar(med, categ, excluir)
% Devuelve {categoria, farmaco generico}; categoria 0 si no es relevante.
    v = {0, ""};
    low = lower(med);
    if isempty(low) || ~isempty(regexp(low, excluir, 'once'))
        return
    end
    for c = 1:numel(categ)
        for k = 1:numel(categ(c).farmacos)
            f = categ(c).farmacos{k};
            if ~isempty(regexp(low, ['(?<![a-z])' regexptranslate('escape', f)], 'once'))
                v = {c, string(f)};
                return
            end
        end
    end
end