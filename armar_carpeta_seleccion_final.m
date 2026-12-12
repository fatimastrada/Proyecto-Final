%% armar_carpeta_seleccion_final.m
% Copia (o mueve) las senales de la seleccion final (1 ECG por paciente,
% minimo 365 dias antes del evento) a una carpeta nueva, separadas por grupo.
% Correr despues de un_ECG_por_paciente.m con MIN_DIAS = 365
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS   = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
MIN_DIAS        = 365;
RUTA_SELECCION  = fullfile(CARPETA_DATOS, 'ECG_previos', ...
                  sprintf('study_id_grupos_finales_1xpac_min%ddias.csv', MIN_DIAS));

CARPETA_SENALES = ['C:\Users\Fatim\Desktop\Facultad\Tesis\Se' char(241) 'ales_filtradas_FIR501'];
% carpeta de origen de cada grupo
ORIGEN = {'ACV',    fullfile(CARPETA_SENALES, 'ACV'); ...
          'FA',     fullfile(CARPETA_SENALES, 'FA'); ...
          'FA,ACV', fullfile(CARPETA_SENALES, 'FA,ACV')};
CARPETA_FINAL   = fullfile(CARPETA_SENALES, sprintf('Seleccion_final_%ddias', MIN_DIAS));

MODO    = 'copiar';   % 'copiar' (recomendado) o 'mover'
SIMULAR = false;       % true: solo muestra. false: copia o mueve
%% =============================================================

if ~isfile(RUTA_SELECCION), error('No existe el archivo: %s', RUTA_SELECCION); end
for k = 1:size(ORIGEN, 1)
    if ~isfolder(ORIGEN{k, 2}), error('No existe la carpeta: %s', ORIGEN{k, 2}); end
end

sel = readtable(RUTA_SELECCION);
fprintf('Registros en la seleccion final: %d\n', height(sel));
disp(groupcounts(sel, 'grupo'));

total = 0; faltantes = [];
for k = 1:size(ORIGEN, 1)
    grupo  = ORIGEN{k, 1};
    origen = ORIGEN{k, 2};
    ids    = sel.study_id(strcmp(sel.grupo, grupo));
    destino = fullfile(CARPETA_FINAL, grupo);

    % archivos .mat del grupo (sin subcarpetas de posteriores ni copias)
    arch = dir(fullfile(origen, '**', '*.mat'));
    arch = arch(~contains({arch.folder}, 'posteriores_al_evento') & ...
                ~contains({arch.folder}, 'copia_desde_FA'));
    sid  = str2double(erase({arch.name}, '.mat'));

    [esta, pos] = ismember(ids, sid);
    falt = ids(~esta);
    faltantes = [faltantes; falt]; %#ok<AGROW>
    fprintf('\n%s: %d registros, %d con archivo, %d sin archivo\n', ...
            grupo, numel(ids), sum(esta), numel(falt));

    if ~SIMULAR && ~isfolder(destino), mkdir(destino); end
    idx = pos(esta);
    for j = 1:numel(idx)
        src = fullfile(arch(idx(j)).folder, arch(idx(j)).name);
        dst = fullfile(destino, arch(idx(j)).name);
        if SIMULAR
            if j <= 3, fprintf('  %s: %s\n', MODO, src); end
        elseif strcmp(MODO, 'mover')
            movefile(src, dst);
        else
            copyfile(src, dst);
        end
    end
    total = total + numel(idx);
end

fprintf('\nTotal de archivos: %d\n', total);
if ~isempty(faltantes)
    fprintf('study_id sin archivo (ejemplos): %s\n', ...
            strjoin(string(faltantes(1:min(5, end)))', ', '));
end

if SIMULAR
    fprintf('\nSimulacion: no se copio ni movio nada. Poner SIMULAR = false.\n');
else
    % guardar la lista junto a las senales y verificar
    writetable(sel, fullfile(CARPETA_FINAL, 'seleccion_final.csv'));
    n = 0;
    for k = 1:size(ORIGEN, 1)
        n = n + numel(dir(fullfile(CARPETA_FINAL, ORIGEN{k, 1}, '*.mat')));
    end
    fprintf('\nVerificacion: %d archivos en %s (esperados %d)\n', ...
            n, CARPETA_FINAL, height(sel) - numel(faltantes));
end