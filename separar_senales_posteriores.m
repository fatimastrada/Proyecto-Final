%% separar_senales_posteriores.m
% Mueve a otra carpeta las senales de los ECG tomados durante o despues
% del evento (ACV o FA). Las previas quedan donde estan.
% Correr primero seleccionar_ECG_previos_al_evento.m
clear; clc;

%% ======================= CONFIGURACION =======================
CARPETA_DATOS = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Excel';
CARPETA_MED   = fullfile(CARPETA_DATOS, 'Medicación_ecg');
RUTA_PREVIOS  = fullfile(CARPETA_DATOS, 'ECG_previos', 'study_id_previos_ACV_FA.csv');
RUTA_ACV      = fullfile(CARPETA_MED, 'study_id_ACV_sinusal_limpios.csv');
RUTA_FA       = fullfile(CARPETA_MED, 'ecg_solo_sinus_rhythm_limpios.csv');

% carpetas donde estan las senales descargadas (completar)
CARPETA_SENALES = { ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_filtradas_FIR501\ACV', ...
    'C:\Users\Fatim\Desktop\Facultad\Tesis\Señales_filtradas_FIR501\FA'};

SIMULAR = false;   % true: solo muestra que haria. false: mueve los archivos
%% =============================================================

% study_id previos y study_id de las cohortes limpias
prev = readtable(RUTA_PREVIOS);
idsPrevios = unique(prev.study_id);

idsCohorte = [];
for r = {RUTA_ACV, RUTA_FA}
    c = readtable(r{1});
    if ismember('study_id', c.Properties.VariableNames), idsCohorte = [idsCohorte; c.study_id];
    else, idsCohorte = [idsCohorte; c{:,1}]; end
end
idsCohorte   = unique(idsCohorte);
idsPosterior = setdiff(idsCohorte, idsPrevios);
fprintf('study_id en las cohortes limpias: %d\n', numel(idsCohorte));
fprintf('previos al evento (se quedan):    %d\n', numel(idsPrevios));
fprintf('durante o despues (se mueven):    %d\n\n', numel(idsPosterior));

setPost = containers.Map('KeyType', 'double', 'ValueType', 'logical');
for k = 1:numel(idsPosterior), setPost(double(idsPosterior(k))) = true; end

nMover = 0; nTotal = 0;
for c = 1:numel(CARPETA_SENALES)
    base = CARPETA_SENALES{c};
    if ~isfolder(base), warning('No existe la carpeta: %s', base); continue; end
    destino = fullfile(base, 'posteriores_al_evento');

    arch = dir(fullfile(base, '**', '*'));
    arch = arch(~[arch.isdir]);
    arch = arch(~contains({arch.folder}, 'posteriores_al_evento'));   % no volver a procesar
    nTotal = nTotal + numel(arch);

    for k = 1:numel(arch)
        % el study_id puede estar en el nombre del archivo o en la carpeta (sXXXXXXXX)
        [~, carpetaPadre] = fileparts(arch(k).folder);
        txt = [arch(k).name ' ' carpetaPadre];
        nums = str2double(regexp(txt, '(?<!\d)4\d{7}(?!\d)', 'match'));   % los study_id empiezan con 4
        if isempty(nums) || ~any(arrayfun(@(x) isKey(setPost, x), nums)), continue; end

        nMover = nMover + 1;
        rel = erase(arch(k).folder, base);                 % conserva la estructura de subcarpetas
        dst = fullfile(destino, rel);
        if SIMULAR
            if nMover <= 5, fprintf('  movería: %s\n', fullfile(arch(k).folder, arch(k).name)); end
        else
            if ~isfolder(dst), mkdir(dst); end
            movefile(fullfile(arch(k).folder, arch(k).name), fullfile(dst, arch(k).name));
        end
    end
end

fprintf('\nArchivos revisados: %d\n', nTotal);
if SIMULAR
    fprintf('Archivos que se moverían: %d  (poner SIMULAR = false para moverlos)\n', nMover);
else
    fprintf('Archivos movidos: %d\n', nMover);
end