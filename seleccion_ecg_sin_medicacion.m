%% SELECCION DE ECG SIN MEDICACION QUE ALTERE EL ECG
% ==========================================================
% Procesa una o mas listas de study_id (ej. ritmo sinusal de pacientes
% con ACV y ritmo sinusal de pacientes con FA). Para cada ECG:
%   1) toma de machine_measurements el paciente y la fecha/hora del ECG
%   2) busca en emar.csv los medicamentos administrados ANTES del ECG
%   3) lo clasifica:
%        limpio   -> no se administro ningun farmaco que altere el ECG
%                    (puede haber medicacion, pero sin efecto en el ECG,
%                    o ninguna administracion registrada)
%        alterado -> se administro algun farmaco que altera el ECG
%
% Fechas: MIMIC-IV aplica a cada paciente un corrimiento de fechas
% (años 2100-2200), pero es el MISMO en todas las tablas del paciente,
% por lo que la diferencia entre charttime (emar) y ecg_time es real.
%
% Ventana: VENTANA_HORAS antes del ECG (VENTANA_LARGA_HORAS para
% amiodarona, digoxina y dronedarona, de vida media muy larga).
% Solo se cuentan administraciones efectivas (se excluyen "Not Given",
% "Hold Dose", "Delayed", etc.).
%
% Salidas, para cada lista <nombre>.csv (en la misma carpeta):
%   <nombre>_limpios.csv  -> study_id de los trazados limpios
%   <nombre>_estado.csv   -> todos los ECG: fecha, estado y farmacos
%   <nombre>_detalle.csv  -> ECG x farmaco: dosis y horas desde la ultima
% ==========================================================

clear; clc;

%% ==========================================================
% CONFIGURACION
% ==========================================================

CARPETA = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';

% Listas de study_id a procesar
LISTAS = {'study_id_ACV_sinusal.csv', 'ecg_solo_sinus_rhythm.csv'};
ARCHIVO_MM        = fullfile(CARPETA, 'machine_measurements.csv');
ARCHIVO_EMAR      = fullfile(CARPETA, 'emar.csv');


VENTANA_HORAS       = 24;          % horas antes del ECG
VENTANA_LARGA_HORAS = 7*24;        % farmacos de vida media larga
FARMACOS_VIDA_LARGA = {'amiodarone', 'digoxin', 'dronedarone'};

FILAS_POR_BLOQUE = 2e6;            % bajar a 5e5 si falta memoria

FORMATO_FECHA = 'yyyy-MM-dd HH:mm:ss';

% Categorias que DESCARTAN un ECG si alguno de sus farmacos se
% administro en la ventana previa (todas alteran el ECG).
CATEGORIAS_EXCLUYENTES = {'Onda_P_conduccion', 'Electrolitos', ...
                          'Frecuencia', 'QT'};

% ECG sin ninguna administracion registrada en emar en la ventana previa
% (no se le dio medicacion en el hospital antes del ECG):
%   true  -> se consideran limpios
%   false -> se descartan (criterio conservador: pueden haber tomado
%            medicacion fuera del hospital, que emar no registra)
INCLUIR_SIN_EMAR = true;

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
% 1) LISTAS DE STUDY_ID
% ==========================================================

n_listas = numel(LISTAS);
ids_lista = cell(n_listas,1);

for L = 1:n_listas

    tab = readtable(fullfile(CARPETA, LISTAS{L}), 'VariableNamingRule', 'preserve');
    col = find(strcmpi(tab.Properties.VariableNames, 'study_id'), 1);
    if isempty(col)
        col = 1;
        fprintf('%s: no hay columna "study_id"; se usa "%s".\n', ...
            LISTAS{L}, tab.Properties.VariableNames{1});
    end

    v = tab{:, col};
    if iscell(v) || isstring(v)
        v = str2double(string(v));
    end
    ids_lista{L} = unique(v(~isnan(v)));

    fprintf('%s: %d study_id\n', LISTAS{L}, numel(ids_lista{L}));
end

ids_ecg = unique(vertcat(ids_lista{:}));

%% ==========================================================
% 2) PACIENTE Y FECHA DE CADA ECG (machine_measurements)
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
% 3) EMAR POR BLOQUES: SOLO PACIENTES DE LAS LISTAS Y FARMACOS RELEVANTES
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
% 5) ESTADO DE CADA ECG
% ==========================================================

idx_excl = find(ismember({categ.nombre}, CATEGORIAS_EXCLUYENTES));
alterado = any(flag(:, idx_excl), 2);

estado = repmat("limpio", n_ecg, 1);
estado(alterado) = "alterado";

motivo_limpio = repmat("", n_ecg, 1);
motivo_limpio(~alterado & con_emar)  = "medicacion sin efecto en el ECG";
motivo_limpio(~alterado & ~con_emar) = "sin administraciones previas";

if ~INCLUIR_SIN_EMAR
    estado(~alterado & ~con_emar) = "sin_registros_emar";
end

por_ecg = table(ecg.subject_id, ecg.study_id, ...
    string(datestr(ecg.ecg_time, 'yyyy-mm-dd HH:MM:SS')), estado, ...
    motivo_limpio, ...
    'VariableNames', {'subject_id','study_id','ecg_time','Estado','Detalle'});

for c = 1:n_cat
    por_ecg.(categ(c).nombre) = flag(:,c);
end
for c = 1:n_cat
    por_ecg.(['Farmacos_' categ(c).nombre]) = listas(:,c);
end

if ~isempty(det)
    detalle = cell2table(det, 'VariableNames', {'subject_id','study_id', ...
        'ecg_time','categoria','farmaco','dosis_en_ventana', ...
        'horas_desde_ultima_dosis'});
else
    detalle = table();
end

%% ==========================================================
% 6) SALIDAS Y RESUMEN POR LISTA
% ==========================================================

fprintf('\n===============================================\n');
fprintf('SELECCION DE ECG SIN MEDICACION QUE ALTERE EL ECG\n');
fprintf('Ventana: %d h (%d h para %s)\n', VENTANA_HORAS, ...
    VENTANA_LARGA_HORAS, strjoin(FARMACOS_VIDA_LARGA, ', '));
fprintf('Categorias excluyentes: %s\n', strjoin(CATEGORIAS_EXCLUYENTES, ', '));
fprintf('===============================================\n');

for L = 1:n_listas

    [~, base] = fileparts(LISTAS{L});

    en_lista = ismember(por_ecg.study_id, ids_lista{L});
    tab_L = por_ecg(en_lista, :);

    limpios_L = tab_L(tab_L.Estado == "limpio", ...
        {'subject_id','study_id','ecg_time','Detalle'});

    writetable(limpios_L, fullfile(CARPETA, [base '_limpios.csv']));
    writetable(tab_L,     fullfile(CARPETA, [base '_estado.csv']));

    if height(detalle) > 0
        det_L = detalle(ismember(detalle.study_id, ids_lista{L}), :);
        writetable(det_L, fullfile(CARPETA, [base '_detalle.csv']));
    end

    n_L = height(tab_L);

    fprintf('\n%s\n', LISTAS{L});
    fprintf('  ECG evaluados                          : %d\n', n_L);
    fprintf('  Alterados (farmaco que altera el ECG)  : %d (%.1f %%)\n', ...
        nnz(tab_L.Estado == "alterado"), 100*nnz(tab_L.Estado == "alterado")/max(n_L,1));
    fprintf('  Limpios                                : %d (%.1f %%)\n', ...
        height(limpios_L), 100*height(limpios_L)/max(n_L,1));
    fprintf('    - con medicacion sin efecto en el ECG: %d\n', ...
        nnz(limpios_L.Detalle == "medicacion sin efecto en el ECG"));
    fprintf('    - sin administraciones previas       : %d\n', ...
        nnz(limpios_L.Detalle == "sin administraciones previas"));
    if ~INCLUIR_SIN_EMAR
        fprintf('  Sin registros de emar (descartados)    : %d\n', ...
            nnz(tab_L.Estado == "sin_registros_emar"));
    end

    fprintf('  Por categoria (ECG con algun farmaco):\n');
    for c = 1:n_cat
        fprintf('    %-20s : %d\n', categ(c).nombre, nnz(tab_L.(categ(c).nombre)));
    end

    fprintf('  Guardado: %s_limpios.csv | %s_estado.csv | %s_detalle.csv\n', ...
        base, base, base);
end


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