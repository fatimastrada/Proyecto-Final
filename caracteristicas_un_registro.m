%% caracteristicas_un_registro.m
% Calcula las caracteristicas de la onda P de UN SOLO registro (study_id),
% con exactamente el mismo procedimiento que calcular_caracteristicas_P.m
% (delinear_P + medir_registro, mismos parametros y umbrales), y las muestra
% ordenadas en la consola. Sirve para revisar un caso puntual o para
% comparar con lo que se ve en ver_onda_P_registro.m.
%
% Busca el registro en las carpetas ACV, FA, FA,ACV y Control.
% Si se pone GUARDAR = true, ademas guarda una fila CSV con todas las variables.
clear; clc;

%% ======================= CONFIGURACION =======================
STUDY_ID    = 43390862;  % 0 = elegir un registro al azar
GRUPO_AZAR  = '';        % con STUDY_ID = 0: '' = cualquiera | 'ACV' | 'FA' | 'FA,ACV' | 'Control'
GUARDAR     = false;
DIR_TESIS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SENALES = fullfile(DIR_TESIS, ['Se' char(241) 'ales_filtradas_FIR501']);
CARPETAS    = {fullfile(DIR_SENALES, 'ACV'), fullfile(DIR_SENALES, 'FA'), ...
               fullfile(DIR_SENALES, 'FA,ACV'), fullfile(DIR_SENALES, 'Control')};
ARCH_CONFIG = fullfile(DIR_TESIS, ['Evaluacion_Se' char(241) 'alesFiltradas'], 'mejora_P_configuracion.mat');
RUTA_MM     = fullfile(DIR_TESIS, 'Excel', 'machine_measurements.csv');
DIR_SALIDA  = fullfile(DIR_TESIS, 'Caracteristicas_onda_P');
MIN_PCT_LATIDOS = 30;    % igual que en calcular_caracteristicas_P.m
%% =============================================================

p = parametros_detector();
U = umbrales_P();
load(ARCH_CONFIG, 'CFG');

% ---------- registro al azar ----------
if STUDY_ID == 0
    todos = [];
    for c = 1:numel(CARPETAS)
        if isfolder(CARPETAS{c}), todos = [todos; dir(fullfile(CARPETAS{c}, '*.mat'))]; end %#ok<AGROW>
    end
    if ~isempty(GRUPO_AZAR)
        [~, carp] = cellfun(@fileparts, {todos.folder}, 'UniformOutput', false);
        todos = todos(strcmp(carp, GRUPO_AZAR));
    end
    if isempty(todos), error('No hay registros para elegir al azar.'); end
    rng('shuffle');
    [~, nom] = fileparts(todos(randi(numel(todos))).name);
    STUDY_ID = str2double(nom);
    fprintf('Registro elegido al azar: %d\n', STUDY_ID);
end

% ---------- buscar el registro ----------
ruta = ''; grupo = '';
for c = 1:numel(CARPETAS)
    a = dir(fullfile(CARPETAS{c}, sprintf('%d.mat', STUDY_ID)));
    if ~isempty(a)
        ruta = fullfile(a(1).folder, a(1).name);
        [~, grupo] = fileparts(a(1).folder);
        break
    end
end
if isempty(ruta), error('No encontre %d.mat en ACV, FA, FA,ACV ni Control.', STUDY_ID); end

% ---------- mismo procesamiento que calcular_caracteristicas_P ----------
S = load(ruta);
X = double(S.ecg_fir501); fs = double(S.fs);
nombres = strtrim(string(S.sig_name));
d = delinear_P(X, nombres, fs, p, CFG, MIN_PCT_LATIDOS);
f = medir_registro(X, nombres, fs, d, U);
f.study_id = STUDY_ID; f.grupo = string(grupo);

% ---------- mediciones del equipo (para comparar) ----------
eq = struct('dur', NaN, 'PR', NaN, 'eje', NaN);
if isfile(RUTA_MM)
    o = detectImportOptions(RUTA_MM);
    o.SelectedVariableNames = intersect({'study_id','p_onset','p_end','qrs_onset','p_axis'}, o.VariableNames, 'stable');
    mm = readtable(RUTA_MM, o);
    mm = mm(mm.study_id == STUDY_ID, :);
    if ~isempty(mm)
        if mm.p_onset(1) < 5000 && mm.p_end(1) < 5000, eq.dur = mm.p_end(1) - mm.p_onset(1); end
        if mm.p_onset(1) < 5000 && mm.qrs_onset(1) < 5000, eq.PR = mm.qrs_onset(1) - mm.p_onset(1); end
        if ismember('p_axis', mm.Properties.VariableNames) && abs(mm.p_axis(1)) < 360, eq.eje = mm.p_axis(1); end
    end
end

%% ================= salida en consola =================
fprintf('==============================================================\n');
fprintf(' Registro %d  (grupo %s)\n', STUDY_ID, grupo);
fprintf(' %s\n', ruta);
fprintf(' Detector: excluir_qrs_umbral_ms = %g | combinacion %s | fr_ini %g | fr_fin %g\n', ...
        p.excluir_qrs_umbral_ms, CFG.comb, CFG.fr_ini, CFG.fr_fin);
fprintf('==============================================================\n');

seccion('RITMO Y DETECCION');
linea('Latidos', f.n_latidos, '');
linea('Latidos con P', f.n_latidos_P, '');
linea('Latidos con P (%)', f.pct_latidos_P, '%');
si_no('P detectada en el registro', f.P_detectada);
linea('RR mediano', f.RR_ms, 'ms');
linea('Frecuencia cardiaca', f.FC_lpm, 'lpm');

seccion('DURACION Y PR');
linea2('Duracion de la P', f.dur_P_ms, eq.dur, 'ms');
linea2('PR', f.PR_ms, eq.PR, 'ms');
fprintf('  %-32s %s\n', 'Categoria (Zhou)', f.cat_duracion);
si_no(sprintf('P corta (<= %g ms)', U.dur_corta_ms), f.P_corta);
si_no(sprintf('P corta (<= %g ms)', U.dur_corta2_ms), f.P_corta_105);
si_no(sprintf('Duracion > %g ms', U.dur_larga_ms), f.dur_mayor_130);
si_no(sprintf('Duracion > %g ms', U.dur_muy_larga_ms), f.dur_mayor_140);

seccion('AMPLITUD, VOLTAJE Y AREA');
linea('Amplitud en II', f.amp_II_mV, 'mV');
linea('Voltaje en I', f.volt_I_mV, 'mV');
linea('Area en II (triangular)', f.area_II_msmV, 'ms*mV');
linea('Area en II (integral)', f.area_II_int_msmV, 'ms*mV');
si_no(sprintf('Voltaje en I bajo (<= %g mV)', U.volt_I_bajo_mV), f.volt_I_bajo);
si_no(sprintf('Area en II anormal (>= %g)', U.area_II_msmV), f.area_II_anormal);
si_no(sprintf('P pulmonar (>= %g mV)', U.pulmonar_mV), f.P_pulmonar);

seccion('TIEMPO AL PICO');
linea('PWPT en II', f.PWPT_II_ms, 'ms');
linea('PWPT en V1', f.PWPT_V1_ms, 'ms');
si_no(sprintf('PWPT en II prolongado (> %g ms)', U.pwpt_II_ms), f.PWPT_II_prolongado);

seccion('V1: PTFV1 / DTNPV1');
linea('Latidos con P toda negativa en V1', 100*f.frac_V1_sin_pos, '%');
si_no('P de V1 negativa (PTFV1 no evaluable)', f.P_V1_negativa);
linea('PTFV1', f.PTFV1_mms, 'mm*s');
linea('PTFV1', f.PTFV1_uVms, 'uV*ms');
linea('Profundidad terminal', f.prof_terminal_V1_mV, 'mV');
linea('Duracion terminal', f.dur_terminal_V1_ms, 'ms');
si_no(sprintf('PTFV1 anormal Morris (> %g mm*s)', U.ptf_morris_mms), f.PTFV1_anormal_Morris);
si_no(sprintf('PTFV1 anormal ARIC (> %g uV*ms)', U.ptf_aric_uVms), f.PTFV1_anormal_ARIC);
si_no(sprintf('DTNPV1 (>= %g mV)', U.dtnp_mV), f.DTNPV1);
si_no(sprintf('Prof. >= %g mV y dur. >= %g ms', U.dtnp_mV, U.ptf_dur_ms), f.PTFV1_prof_dur);

seccion('EJE Y DISPERSION');
linea2('Eje de la P', f.eje_P_calc, eq.eje, 'grados');
si_no(sprintf('Eje anormal (fuera de %g a %g)', U.eje_min, U.eje_max), f.eje_anormal);
linea('Dispersion', f.dispersion_ms, 'ms');
linea('Derivaciones usadas', f.n_deriv_dispersion, '');
si_no(sprintf('Dispersion alta (>= %g ms)', U.disp_ms), f.dispersion_alta);

seccion('MORFOLOGIA');
linea('Latidos bifasicos en II', 100*f.frac_bif_II, '%');
linea('Latidos bifasicos en III', 100*f.frac_bif_III, '%');
linea('Latidos bifasicos en aVF', 100*f.frac_bif_aVF, '%');
si_no('Bifasica en las tres inferiores', f.bifasica_inferiores);
si_no('BIA parcial', f.BIA_parcial);
si_no('BIA avanzado', f.BIA_avanzado);
linea('Latidos con P mellada en II', 100*f.frac_mellada_II, '%');
linea('Separacion entre picos', f.sep_picos_II_ms, 'ms');
si_no('P mellada', f.P_mellada);

seccion('SCORE MVP');
fprintf('  %-32s M %s + V %s + P %s = %s  (riesgo %s)\n', 'Puntaje', num(f.MVP_morfologia), ...
        num(f.MVP_voltaje), num(f.MVP_duracion), num(f.MVP_puntaje), f.MVP_riesgo);

seccion('EXTRASISTOLES');
linea('Latidos prematuros', f.n_prematuros, '');
linea('Extrasistoles supraventriculares', f.n_ESV, '');
si_no('ESV presente', f.ESV_presente);

seccion('CALIDAD');
linea('QRS negativo en II (latidos)', 100*f.QRS_II_negativo, '%');
linea('II delineable (latidos)', 100*f.frac_II_delineable, '%');
linea('Derivaciones con P por latido', f.n_deriv_delin, '');
si_no('Delineacion de baja confianza', f.delin_baja_conf);
fprintf('==============================================================\n');

if GUARDAR
    if ~exist(DIR_SALIDA, 'dir'), mkdir(DIR_SALIDA); end
    arch = fullfile(DIR_SALIDA, sprintf('caracteristicas_%d.csv', STUDY_ID));
    writetable(struct2table(f), arch);
    fprintf('Guardado en %s\n', arch);
end


%% ================= funciones de impresion =================
function seccion(t), fprintf('\n%s\n', t); end

function s = num(v)
    if isnan(v), s = '-'; else, s = sprintf('%.4g', v); end
end

function linea(nombre, v, unidad)
    fprintf('  %-32s %10s %s\n', nombre, num(v), unidad);
end

function linea2(nombre, v, veq, unidad)
    fprintf('  %-32s %10s %-7s (equipo: %s)\n', nombre, num(v), unidad, num(veq));
end

function si_no(nombre, v)
    if isnan(v), s = '- (no evaluable)'; elseif v == 1, s = 'SI'; else, s = 'no'; end
    fprintf('  %-32s %10s\n', nombre, s);
end