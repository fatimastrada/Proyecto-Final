% pesos_svm.m - Pesos de cada variable en la SVM final (nucleo lineal)
% Correr en la carpeta codig_tesis, despues de clasificador_svm_FA.m (variante latido_inf_demog).
% Como todas las variables estan estandarizadas (media 0, desvio 1), los pesos son comparables:
% cuanto mayor el valor absoluto, mas mueve el puntaje un cambio de un desvio en esa variable.
% Guarda svm_pesos_variables.csv y svm_pesos_por_columna.csv en Score_onda_P.

DIR_SALIDA = 'C:\Users\Fatim\Desktop\Facultad\Tesis\Score_onda_P';
M = load(fullfile(DIR_SALIDA, 'modelo_svm_FA_latido_inf_demog.mat'));
m = M.modelo_svm; P = m.prep;
if ~strcmp(m.nucleo, 'lineal'), error('El modelo no es lineal: los pesos no se pueden leer por variable.'); end

% --- nombres de las columnas, en el mismo orden que transformar() ---
col = {}; var = {}; tipo = {};
for k = 1:numel(P.sel)
    nom = m.nombres{P.sel(k)};
    col{end+1} = nom; var{end+1} = nom; tipo{end+1} = 'lineal';                      %#ok<SAGROW>
    if P.cuad && ~P.esBin(k), col{end+1} = [nom '^2']; var{end+1} = nom; tipo{end+1} = 'cuadrado'; end %#ok<SAGROW>
    if P.indFalt(k), col{end+1} = ['falta_' nom]; var{end+1} = nom; tipo{end+1} = 'faltante'; end      %#ok<SAGROW>
end
nPCA = numel(P.w) - 1 - numel(col);
for j = 1:nPCA
    col{end+1} = sprintf('PC%d', j); var{end+1} = 'forma (PCA del latido)'; tipo{end+1} = 'pca'; %#ok<SAGROW>
end
w = P.w(1:end-1); w = w(:);
if numel(w) ~= numel(col), error('No coinciden las columnas (%d) con los pesos (%d).', numel(col), numel(w)); end

% --- tabla por columna ---
TC = table(string(col(:)), string(var(:)), string(tipo(:)), round(w, 4), round(abs(w), 4), ...
    'VariableNames', {'columna', 'variable', 'tipo', 'peso', 'peso_abs'});
TC = sortrows(TC, 'peso_abs', 'descend');
writetable(TC, fullfile(DIR_SALIDA, 'svm_pesos_por_columna.csv'));

% --- tabla por variable (suma de |peso| de sus columnas) ---
[u, ~, g] = unique(string(var(:)), 'stable');
lin = zeros(numel(u),1); cua = zeros(numel(u),1); tot = accumarray(g, abs(w));
for i = 1:numel(u)
    a = g == i & strcmp(tipo(:), 'lineal');   if any(a), lin(i) = sum(w(a)); end
    b = g == i & strcmp(tipo(:), 'cuadrado'); if any(b), cua(i) = sum(w(b)); end
end
TV = table(u, round(tot, 4), round(lin, 4), round(cua, 4), ...
    'VariableNames', {'variable', 'importancia', 'peso_lineal', 'peso_cuadrado'});
TV = sortrows(TV, 'importancia', 'descend');
TV.porcentaje = round(100 * TV.importancia / sum(TV.importancia), 1);
writetable(TV, fullfile(DIR_SALIDA, 'svm_pesos_variables.csv'));

fprintf('\nPESOS DE LA SVM FINAL (nucleo lineal, lambda %g) - variables ordenadas por importancia\n', m.lambda);
fprintf('importancia = suma de |peso| de sus columnas (lineal + cuadrado + faltante)\n');
fprintf('peso_lineal > 0: el riesgo sube cuando la variable aumenta; < 0: baja\n\n');
disp(TV(1:min(25, height(TV)), :));
fprintf('Guardado: svm_pesos_variables.csv y svm_pesos_por_columna.csv\n');