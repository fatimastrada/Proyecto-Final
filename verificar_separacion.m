%% corregir_por_grupo.m
% En cada carpeta deja solo los previos de SU grupo (ACV o FA).
% Mueve el resto a posteriores_al_evento.
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
RUTA_PREVIOS  = fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_previos_ACV_FA.csv');

% las mismas carpetas que usaste, indicando el grupo de cada una
CARPETAS = { ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_filtradas_FIR501\ACV', 'ACV'; ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_filtradas_FIR501\FA',  'FA'};

SIMULAR = false;   % true: solo muestra. false: mueve
%% =============================================================

prev = readtable(RUTA_PREVIOS);

for c = 1:size(CARPETAS, 1)
    base  = CARPETAS{c, 1};
    grupo = CARPETAS{c, 2};
    if ~isfolder(base), warning('No existe la carpeta: %s', base); continue; end
    idsGrupo = unique(prev.study_id(strcmp(prev.grupo, grupo)));
    destino  = fullfile(base, 'posteriores_al_evento');

    arch = dir(fullfile(base, '**', '*'));
    arch = arch(~[arch.isdir]);
    arch = arch(~contains({arch.folder}, 'posteriores_al_evento'));

    nQueda = 0; nMover = 0; idsQuedan = [];
    for k = 1:numel(arch)
        [~, padre] = fileparts(arch(k).folder);
        nums = str2double(regexp([arch(k).name ' ' padre], '(?<!\d)4\d{7}(?!\d)', 'match'));
        if isempty(nums), continue; end
        if ismember(nums(1), idsGrupo)
            nQueda = nQueda + 1; idsQuedan(end+1,1) = nums(1);
            continue;
        end
        nMover = nMover + 1;
        if SIMULAR
            if nMover <= 5, fprintf('  [%s] movería: %s\n', grupo, arch(k).name); end
        else
            dst = fullfile(destino, erase(arch(k).folder, base));
            if ~isfolder(dst), mkdir(dst); end
            movefile(fullfile(arch(k).folder, arch(k).name), fullfile(dst, arch(k).name));
        end
    end

    fprintf('\n%s: quedan %d archivos (%d registros), previos esperados %d\n', ...
            grupo, nQueda, numel(unique(idsQuedan)), numel(idsGrupo));
    if SIMULAR
        fprintf('%s: se moverían %d archivos\n', grupo, nMover);
    else
        fprintf('%s: se movieron %d archivos\n', grupo, nMover);
    end
end