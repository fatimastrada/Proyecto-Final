function [ecg, fs, nombres, tiempo] = leer_ecg_cluster(study_id)
% =========================================================================
% LEER_ECG_CLUSTER
%
% Obtiene un ECG almacenado en el cluster de UNER mediante el servidor
% Python + WFDB y lo carga directamente en MATLAB.
%
% Uso:
%
%   [ecg, fs, nombres, tiempo] = leer_ecg_cluster('40000489');
%
% El ECG NO se descarga manualmente desde el cluster.
% MATLAB solicita el registro y recibe los datos mediante el túnel SSH.
%
% =========================================================================

    % ---------------------------------------------------------------------
    % 1. Verificar que se haya indicado un study_id
    % ---------------------------------------------------------------------

    if nargin < 1
        error('Debe indicar un study_id. Ejemplo: leer_ecg_cluster(''40000489'')');
    end

    % Convertir a texto por seguridad
    study_id = char(string(study_id));

    fprintf('\n============================================\n');
    fprintf('       LECTURA DE ECG DESDE EL CLUSTER\n');
    fprintf('============================================\n');
    fprintf('Study ID: %s\n', study_id);

    % ---------------------------------------------------------------------
    % 2. Dirección del servidor
    % ---------------------------------------------------------------------

    url = ['http://localhost:8000/?id=' study_id];

    fprintf('Solicitando ECG al cluster...\n');

    % ---------------------------------------------------------------------
    % 3. Solicitar el ECG
    % ---------------------------------------------------------------------

    try
        datos = webread(url);
    catch ME
        error([ ...
            '\nNo se pudo conectar con el servidor del cluster.\n\n' ...
            'Verifique que estén funcionando:\n\n' ...
            '1) El servidor Python en el cluster:\n' ...
            '   python3 servidor_ecg.py\n\n' ...
            '2) El túnel SSH en PowerShell:\n' ...
            '   ssh -p 77 -L 8000:127.0.0.1:8000 fstrada@cluster.ingenieria.uner.edu.ar\n\n' ...
            'Error original:\n%s'], ME.message);
    end

    % ---------------------------------------------------------------------
    % 4. Comprobar si el servidor devolvió un error
    % ---------------------------------------------------------------------

    if isfield(datos, 'error')
        error('El cluster devolvió un error: %s', datos.error);
    end

    % ---------------------------------------------------------------------
    % 5. Extraer información
    % ---------------------------------------------------------------------

  fs = datos.fs;

% MATLAB puede recibir "data" como matriz o como celda
    if isnumeric(datos.data)
        ecg = datos.data;
    else
        ecg = cell2mat(datos.data);
    end

    % Nombres de las derivaciones
    nombres = datos.sig_name;

    % Asegurar formato cell array
    if isstring(nombres)
        nombres = cellstr(nombres);
    elseif ischar(nombres)
        nombres = cellstr(nombres);
    end

    % ---------------------------------------------------------------------
    % 6. Crear vector de tiempo
    % ---------------------------------------------------------------------

    tiempo = (0:size(ecg,1)-1)' / fs;

    % ---------------------------------------------------------------------
    % 7. Mostrar información
    % ---------------------------------------------------------------------

    fprintf('\nECG recibido correctamente.\n');
    fprintf('--------------------------------------------\n');
    fprintf('Frecuencia de muestreo : %.2f Hz\n', fs);
    fprintf('Cantidad de muestras   : %d\n', size(ecg,1));
    fprintf('Cantidad de canales    : %d\n', size(ecg,2));
    fprintf('Duración               : %.2f segundos\n', ...
        size(ecg,1)/fs);

    fprintf('\nDerivaciones:\n');

    for k = 1:length(nombres)
        fprintf('  %d - %s\n', k, nombres{k});
    end

    fprintf('============================================\n\n');

end
