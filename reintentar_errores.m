%% reintentar_errores.m
% Saca del checkpoint de calcular_caracteristicas_P.m los registros que dieron
% error, para que al volver a correr ese script se procesen SOLO esos (el resto
% se toma del checkpoint y no se recalcula). Correr antes de calcular_caracteristicas_P.
clear; clc;
DIR_SALIDA = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Caracteristicas_onda_P';
VERSION    = 'v6';
N_REG      = 3066;

arch = fullfile(DIR_SALIDA, sprintf('caracteristicas_parcial_%s_%d.mat', VERSION, N_REG));
load(arch, 'filas', 'hechos', 'errores', 'marcas');
if isempty(errores), fprintf('No hay errores en el checkpoint.\n'); return, end
ids = cell2mat(errores(:, 1));
fprintf('Registros con error que se van a reintentar: %s\n', mat2str(ids'));
hechos  = hechos(~ismember(hechos, ids));
errores = {};
save(arch, 'filas', 'hechos', 'errores', 'marcas');
fprintf('Listo. Ahora corre calcular_caracteristicas_P (VERSION = %s, N_PRUEBA = 0).\n', VERSION);