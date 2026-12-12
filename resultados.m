%% resultados.m
% Presentacion de TODOS los resultados del score de onda P (FA y ACV), seccion
% por seccion: imprime un resumen en la ventana de comandos y abre una figura
% por tema. Con PASO_A_PASO = true se detiene entre secciones (apretar una
% tecla en la ventana de comandos para seguir).
%
% Usa los CSV de resultados si estan (Score_onda_P\...) y, si no, los valores
% ya obtenidos (escritos abajo). No recalcula nada ni toca la particion de prueba.
% Se puede correr en una segunda ventana de MATLAB mientras otra trabaja.
clear; clc; close all;

%% ======================= CONFIGURACION =======================
DIR_TESIS  = 'C:\Users\Fatim\Desktop\Facultad\Tesis';
DIR_SC     = fullfile(DIR_TESIS, 'Score_onda_P');
PASO_A_PASO = true;      % false = muestra todo de una vez
CORTE_FA   = 7;
CORTE_ACV  = 1;
%% =============================================================

colFA = [0.84 0.37 0.00]; colACV = [0.00 0.45 0.70]; colG = [0.6 0.6 0.6];
colFAACV = [0.55 0.27 0.68];

seccion('RESULTADOS DEL SCORE DE ONDA P PARA FA Y ACV', PASO_A_PASO, false);
fprintf(['Datos: 24 157 ECG en ritmo sinusal de 10 940 pacientes (MIMIC-IV-ECG),\n' ...
         'tomados antes del primer evento, mas pacientes sin evento emparejados por edad y sexo.\n' ...
         'Particion por paciente, estratificada por grupo: ajuste 80 %% | validacion 10 %% | prueba 10 %%.\n' ...
         'Validacion cruzada de 5 grupos sobre ajuste + validacion para comparar variantes.\n']);

%% ---------------- 1. Linea isoelectrica v7 vs v8 ----------------
seccion('1. CAMBIO DE LINEA ISOELECTRICA (v7 -> v8)', PASO_A_PASO);
fprintf(['v7: linea de base antes de la P | v8: linea de base en el segmento PQ.\n' ...
         'ECG con voltaje de P en DI < 0,05 mV:  sin evento 20,2 %% -> 11,0 %% | FA 29,0 %% -> 21,9 %%\n' ...
         'OR crudo (FA vs sin evento): 1,6 -> 2,3. El voltaje bajo en DI separa mejor con v8.\n']);
figure('Name', '1. Linea isoelectrica', 'Color', 'w');
v = [20.2 11.0; 18.6 12.5; 29.0 21.9; 35.3 29.1];
b = bar(v); b(1).FaceColor = [0.75 0.75 0.75]; b(2).FaceColor = colFA;
set(gca, 'XTickLabel', {'Sin evento', 'ACV', 'FA', 'FA,ACV'}); box off
ylabel('ECG con voltaje en DI < 0,05 mV (%)');
legend({'v7: linea antes de la P', 'v8: linea en el PQ'}, 'Location', 'northwest'); legend boxoff
title('Voltaje bajo de la P en DI segun la linea isoelectrica');
etiquetas(b);

%% ---------------- 2. Score de FA: puntos ----------------
seccion('2. SCORE FINAL DE FA (categorias, duracion del script, onda P + ECG)', PASO_A_PASO);
arch = fullfile(DIR_SC, 'score_FA_puntos.csv');
if isfile(arch)
    disp(readtable(arch));
else
    Pts = table(["Duracion P <= 90 ms"; "Duracion P 91-100 ms"; "Duracion P 121-140 ms"; "Duracion P > 140 ms"; ...
                 "Voltaje P en DI < 0,05 mV"; "Voltaje P en DI 0,05-0,10 mV"; "PTFV1 4000-6000"; "PTFV1 > 6000"; ...
                 "Eje de la P < 0"; "Dispersion >= 60 ms"; "QRS 100-119 ms"; "QRS >= 120 ms"; "QTc (Bazett) > 460 ms"], ...
                [3; 1; 2; 3; 8; 1; 2; 2; 3; 1; 2; 2; 4], 'VariableNames', {'variable', 'puntos'});
    disp(Pts);
end
fprintf(['Construccion: regresion logistica ponderada (cada paciente pesa lo mismo), eliminacion\n' ...
         'hacia atras (p < 0,05) y puntos = max(1, redondeo(beta / beta minimo)).\n' ...
         'Se compararon 4 versiones (binarias/categorias x duracion script/equipo) por AUC en validacion.\n']);

%% ---------------- 3. Score de FA en la prueba ----------------
seccion('3. SCORE DE FA EN LA PARTICION DE PRUEBA', PASO_A_PASO);
fprintf('AUC 0,655 (IC 95 %% bootstrap por paciente 0,608-0,694) | MVP 0,571 (0,537-0,606)\n');
TP = leer_cortes(fullfile(DIR_SC, 'score_FA_prueba_por_puntaje.csv'));
if isempty(TP)   % valores ya obtenidos en la prueba: corte, VP, FP, FN, VN
    M = [0 1392 556 0 0; 1 1336 506 56 50; 2 1124 355 268 201; 3 1022 286 370 270; 4 854 207 538 349;
         5 744 169 648 387; 6 633 137 759 419; 7 558 109 834 447; 8 478 87 914 469; 9 364 59 1028 497;
         10 281 38 1111 518; 11 209 26 1183 530; 12 156 22 1236 534; 13 111 14 1281 542; 14 89 12 1303 544;
         15 57 6 1335 550; 16 37 5 1355 551; 17 17 3 1375 553; 18 7 3 1385 553; 19 3 1 1389 555;
         20 3 0 1389 556; 21 2 0 1390 556; 22 1 0 1391 556];
    TP = array2table(M, 'VariableNames', {'corte_puntos', 'VP', 'FP', 'FN', 'VN'});
    TP.sensibilidad_pct  = 100 * TP.VP ./ (TP.VP + TP.FN);
    TP.especificidad_pct = 100 * TP.VN ./ (TP.VN + TP.FP);
    TP.precision_pct     = 100 * TP.VP ./ max(TP.VP + TP.FP, 1);
end
curvas(TP, CORTE_FA, 'FA', colFA, 'AUC 0,655 (0,608-0,694) | MVP 0,571');
disp(TP(:, {'corte_puntos', 'VP', 'FP', 'FN', 'VN', 'sensibilidad_pct', 'especificidad_pct', 'precision_pct'}));
fprintf(['Corte >= %d puntos (fijado en validacion, antes de la prueba), sobre 1948 ECG:\n' ...
         '               dijo positivo   dijo negativo   total\n' ...
         '  tuvo FA          558 (VP)        834 (FN)     1392\n' ...
         '  sin evento       109 (FP)        447 (VN)      556\n' ...
         'Sensibilidad 40,1 %% | Especificidad 80,4 %% | Precision 83,7 %% (base 71,5 %%) | LR+ 2,04\n'], CORTE_FA);

figure('Name', '3b. Categorias de riesgo', 'Color', 'w');
subplot(1, 2, 1);
b = bar([60.7 76.8 86.1], 'FaceColor', colFA); hold on
yline(71.5, ':k', 'proporcion de la muestra'); box off; ylim([0 100]);
set(gca, 'XTickLabel', {'Bajo (0-3)', 'Intermedio (4-8)', 'Alto (>= 9)'});
ylabel('ECG con FA (%)'); title('Score de FA'); etiquetas(b);
subplot(1, 2, 2);
b = bar([35.3 40.3 45.1], 'FaceColor', colACV); hold on
yline(37.7, ':k', 'proporcion de la muestra'); box off; ylim([0 100]);
set(gca, 'XTickLabel', {'Bajo (0)', 'Intermedio (1)', 'Alto (>= 2)'});
ylabel('ECG con ACV (%)'); title('Score de ACV'); etiquetas(b);
sgtitle('Porcentaje de ECG con el evento por categoria de riesgo (prueba)');

figure('Name', '3c. Distancia al evento', 'Color', 'w');
plot(1:3, [0.678 0.639 0.634], '-o', 'Color', colFA, 'LineWidth', 2, 'MarkerFaceColor', colFA); hold on
plot(1:3, [0.600 0.599 0.526], '-o', 'Color', colFAACV, 'LineWidth', 2, 'MarkerFaceColor', colFAACV);
plot(1:3, [0.544 0.549 0.524], '-o', 'Color', colACV, 'LineWidth', 2, 'MarkerFaceColor', colACV);
yline(0.5, '--', 'azar', 'Color', colG); box off; xlim([0.7 3.3]); ylim([0.45 0.72]);
set(gca, 'XTick', 1:3, 'XTickLabel', {'0 a 1 anio', '1 a 3 anios', 'mas de 3 anios'});
xlabel('Tiempo entre el ECG y el evento'); ylabel('AUC');
legend({'Score de FA -> FA (prueba)', 'Score de FA -> ACV sin FA (val. cruzada)', 'Score de ACV -> ACV (prueba)'}, ...
       'Location', 'southwest'); legend boxoff
title('El score de FA discrimina mejor cerca del evento, pero ya anios antes');

%% ---------------- 4. Validacion cruzada ----------------
seccion('4. VALIDACION CRUZADA (5 grupos, ajuste + validacion)', PASO_A_PASO);
arch = fullfile(DIR_SC, 'cv_resultados.csv');
if isfile(arch)
    R = readtable(arch, 'TextType', 'string');
    disp(R(:, {'evento', 'variante', 'AUC_media', 'AUC_DE', 'sensibilidad_pct', 'especificidad_pct'}));
    var = unique(R.variante, 'stable');
    A = nan(numel(var), 2);
    for i = 1:numel(var)
        f = R.variante == var(i) & R.evento == "FA";  if any(f), A(i, 1) = R.AUC_media(f); end
        f = R.variante == var(i) & R.evento == "ACV"; if any(f), A(i, 2) = R.AUC_media(f); end
    end
    var = cellstr(var);
else
    var = {'P', 'P+ort', 'P+ECG', 'P+ECG+ort', 'P+ECG <= 3 anios', 'Clinico', 'Clinico+P', ...
           'Clinico (con internacion)', 'Clinico+P (con internacion)'};
    A = [0.606 0.530; 0.615 0.531; 0.640 0.565; 0.642 0.566; 0.666 0.594; 0.626 0.662; ...
         0.673 0.659; 0.699 0.722; 0.707 0.714];
    disp(table(var', A(:,1), A(:,2), 'VariableNames', {'variante', 'AUC_FA', 'AUC_ACV'}));
end
figure('Name', '4. Validacion cruzada', 'Color', 'w');
b = barh(A); b(1).FaceColor = colFA; b(2).FaceColor = colACV;
set(gca, 'YTick', 1:numel(var), 'YTickLabel', strrep(var, '_', ' '), 'YDir', 'reverse');
xlim([0.5 0.76]); xline(0.5, '--'); box off; xlabel('AUC (media de 5 rondas)');
legend({'FA', 'ACV'}, 'Location', 'southeast'); legend boxoff
title('Validacion cruzada: AUC de cada variante');

%% ---------------- 5. Score de ACV ----------------
seccion('5. SCORE DE ACV (binarias, duracion del equipo)', PASO_A_PASO);
fprintf(['Puntos: P > 130 ms 1 | P <= 90 ms 1 | DTNPV1 3 | eje anormal 1 | QTc > 460 1\n' ...
         'Prueba: AUC 0,535 (0,475-0,594), MVP 0,496 -> NO discrimina (el IC incluye 0,5).\n' ...
         'Corte >= %d: sensibilidad 42,6 %% | especificidad 63,7 %% | precision 41,4 %%\n' ...
         'Lectura: el ECG solo no predice el ACV en general; el ACV tiene muchas causas\n' ...
         'que no pasan por la auricula. Por eso se estudio la via FA -> ACV.\n'], CORTE_ACV);
TP = leer_cortes(fullfile(DIR_SC, 'score_ACV_prueba_por_puntaje.csv'));
if ~isempty(TP), curvas(TP, CORTE_ACV, 'ACV', colACV, 'AUC 0,535 (0,475-0,594)'); end

%% ---------------- 6. Relacion FA - ACV ----------------
seccion('6. RELACION FA - ACV', PASO_A_PASO);
fprintf(['A) Riesgo de FA alto: sin evento 30,8 %% | ACV sin FA 42,4 %% (OR 1,65; 1,42-1,92)\n' ...
         '   | FA 59,1 %% (OR 3,24) | FA,ACV 60,4 %% (OR 3,41)\n' ...
         'B) Dentro de la FA: 53 de 3573 pacientes con ACV posterior; CHA2DS2-VASc AUC 0,592 (0,530-0,657)\n' ...
         'C) En FA,ACV: FA antes del ACV en 66 pacientes; con el ACV o despues en 63\n' ...
         'D) ACV embolico entre los isquemicos: 54,4 %% con FA vs 41,6 %% sin FA (OR 1,67; 1,15-2,44; p = 0,007)\n' ...
         '   Control: hemorragico 17,1 %% vs 13,6 %% (OR 1,31; p = 0,285) -> la senal va por la via embolica.\n']);
figure('Name', '6. Relacion FA-ACV', 'Color', 'w');
subplot(1, 2, 1);
b = bar([30.8 42.4 59.1 60.4], 'FaceColor', 'flat');
b.CData = [colG; colACV; colFA; colFAACV]; box off; ylim([0 75]);
set(gca, 'XTickLabel', {'Sin evento', 'ACV sin FA', 'FA', 'FA,ACV'});
ylabel('Pacientes con riesgo de FA alto (%)'); title('A) Riesgo de FA segun el ECG'); etiquetas(b);
subplot(1, 2, 2);
b = bar([41.6 13.6; 54.4 17.1]); b(1).FaceColor = colACV; b(2).FaceColor = [0.75 0.85 0.95];
set(gca, 'XTickLabel', {'ACV sin FA', 'FA y ACV'}); box off; ylim([0 70]);
ylabel('Pacientes (%)'); legend({'Embolico (% de isquemicos)', 'Hemorragico (control)'}, 'Location', 'northwest');
legend boxoff; title('D) Tipo de ACV segun la FA'); etiquetas(b);

%% ---------------- 7. Predictor combinado de ACV ----------------
seccion('7. PREDICTOR COMBINADO DE ACV (validacion cruzada)', PASO_A_PASO);
arch = fullfile(DIR_SC, 'cv_ACV_combinado.csv');
if isfile(arch)
    R = readtable(arch, 'TextType', 'string');
    disp(R(:, {'variante', 'n_ECG', 'AUC_media', 'AUC_DE'}));
end
nom = {'CHA2DS2-VASc', 'Clinico', 'Clinico + riesgo FA', 'Clinico + P + ECG', ...
       'Clinico + P + ECG + riesgo FA', 'Solo P + ECG', 'Solo riesgo FA'};
A = [0.640 0.646; 0.662 0.722; 0.665 0.719; 0.664 0.714; 0.662 0.713; 0.565 0.537; 0.562 0.552];
figure('Name', '7. Predictor de ACV', 'Color', 'w');
b = barh(A); b(1).FaceColor = [0.55 0.75 0.88]; b(2).FaceColor = colACV;
set(gca, 'YTick', 1:numel(nom), 'YTickLabel', nom, 'YDir', 'reverse'); box off
xlim([0.5 0.76]); xlabel('AUC para ACV (media de 5 rondas)');
legend({'Todos los pacientes', 'Con internacion previa'}, 'Location', 'southeast'); legend boxoff
title('Los datos clinicos dominan la prediccion del ACV');
fprintf(['Clinico = HTA, diabetes, valvulopatia, ERC, enf. vascular periferica (1 punto c/u).\n' ...
         'En el modelo combinado siguen significativos: voltaje DI < 0,05 (OR 1,95), DTNPV1 (OR 1,79),\n' ...
         'riesgo de FA alto (OR 1,49): se asocian con el ACV pero no suben el AUC sobre lo clinico.\n']);

%% ---------------- 8. Comparacion con la literatura ----------------
seccion('8. COMPARACION CON LA LITERATURA (prediccion de FA)', PASO_A_PASO);
nom = {'MVP en MIMIC (este trabajo)', 'Duracion de la P (Frontiers 2023)', 'Onda P (este trabajo, VC)', ...
       'CHARGE-AF (EHJ 2024)', 'Score propio (prueba)', 'IA sobre ECG en MIMIC-IV (EHJ 2024)', ...
       'IA sobre ECG (Attia, Lancet 2019)'};
A = [0.571 0.632 0.606 0.62 0.655 0.77 0.87];
es = [1 0 1 0 1 0 0];
figure('Name', '8. Literatura', 'Color', 'w');
b = barh(A, 'FaceColor', 'flat'); b.CData = repmat([0.75 0.75 0.75], numel(A), 1);
b.CData(es == 1, :) = repmat(colFA, sum(es), 1);
set(gca, 'YTick', 1:numel(nom), 'YTickLabel', nom, 'YDir', 'reverse'); box off
xlim([0.5 0.9]); xlabel('AUC'); title('Scores interpretables vs inteligencia artificial');
for i = 1:numel(A), text(A(i) + 0.005, i, sprintf('%.3f', A(i)), 'VerticalAlignment', 'middle'); end
fprintf(['Distinta poblacion y diseno: es una referencia, no una comparacion directa.\n' ...
         'La comparacion valida es en los mismos datos: score propio 0,655 vs MVP 0,571.\n' ...
         'Con controles emparejados por edad y sexo, la edad (el factor mas fuerte en la\n' ...
         'literatura) no aporta: eso baja los AUC respecto de estudios poblacionales.\n']);

%% ---------------- 9. Decisiones y proximos pasos ----------------
seccion('9. DECISIONES Y PROXIMOS PASOS', PASO_A_PASO);
fprintf(['Decisiones:\n' ...
         '  - Caracteristicas v8; score de FA por categorias con P + ECG; cortes fijados en validacion.\n' ...
         '  - Informar AUC con IC bootstrap por paciente, sensibilidad, especificidad y LR+.\n' ...
         '  - Estrategia en dos pasos: score -> monitoreo para buscar FA -> anticoagulacion con FA documentada.\n' ...
         'Proximos pasos propuestos:\n' ...
         '  1) Validacion cruzada de Clinico + P + ECG (y horizonte de 3 anios) para elegir la version final.\n' ...
         '  2) Prueba NUEVA nunca vista: en MIMIC quedan 6317 pacientes con FA y 1692 con ACV no usados,\n' ...
         '     con ECG sinusal >= 30 dias antes del evento. Mismos criterios (incluida la medicacion);\n' ...
         '     ~600 FA + 100 FA,ACV + 2 controles por caso. Evaluar UNA vez con el score congelado.\n' ...
         '  3) La prueba actual (usada dos veces) queda como evaluacion preliminar.\n']);
fprintf('\nFin de la presentacion.\n');


%% ======================= funciones =======================
function seccion(titulo, pausar, esperar)
    if nargin < 3, esperar = true; end
    if esperar && pausar
        fprintf('\n[Apretar una tecla para seguir]\n'); pause; drawnow
    end
    fprintf('\n%s\n%s\n', titulo, repmat('=', 1, min(numel(titulo), 90)));
end

function TP = leer_cortes(arch)
    TP = [];
    if isfile(arch), TP = readtable(arch); TP = sortrows(TP, 'corte_puntos'); end
end

function curvas(TP, corte, ev, col, texto)
% Curva ROC y metricas segun el corte, a partir de la tabla de cortes.
    sens = TP.VP ./ (TP.VP + TP.FN);  fpr = TP.FP ./ (TP.FP + TP.VN);
    x = [1; fpr; 0]; y = [1; sens; 0];       % de corte minimo (todo positivo) a "nadie positivo"
    [x, o] = sort(x); y = y(o);
    auc = trapz(x, y);
    figure('Name', ['ROC ' ev], 'Color', 'w');
    subplot(1, 2, 1);
    plot(x, y, '-o', 'Color', col, 'LineWidth', 1.8, 'MarkerSize', 3, 'MarkerFaceColor', col); hold on
    plot([0 1], [0 1], '--', 'Color', [0.6 0.6 0.6]);
    k = find(TP.corte_puntos == corte, 1);
    if ~isempty(k)
        plot(fpr(k), sens(k), 'ko', 'MarkerSize', 9, 'LineWidth', 1.5);
        text(fpr(k) + 0.03, sens(k) - 0.04, sprintf('corte >= %d: sens %.0f %%, espec %.0f %%', ...
             corte, 100 * sens(k), 100 * (1 - fpr(k))));
    end
    axis square; box off; xlabel('1 - especificidad'); ylabel('Sensibilidad');
    title(sprintf('Curva ROC, score de %s (prueba)', ev));
    text(0.35, 0.08, sprintf('%s\n(AUC de esta curva: %.3f)', texto, auc));
    subplot(1, 2, 2);
    plot(TP.corte_puntos, TP.sensibilidad_pct, '-', 'Color', col, 'LineWidth', 1.8); hold on
    plot(TP.corte_puntos, TP.especificidad_pct, '-', 'Color', [0.2 0.35 0.65], 'LineWidth', 1.8);
    plot(TP.corte_puntos, TP.precision_pct, '--', 'Color', [0.45 0.25 0.6], 'LineWidth', 1.8);
    xline(corte, ':k', sprintf('corte >= %d', corte)); box off; ylim([0 100]);
    xlabel('Punto de corte (puntos o mas)'); ylabel('%');
    legend({'Sensibilidad', 'Especificidad', 'Precision'}, 'Location', 'east'); legend boxoff
    title('Metricas segun el corte');
end

function etiquetas(b)
% Escribe el valor sobre cada barra.
    for j = 1:numel(b)
        xe = b(j).XEndPoints; ye = b(j).YEndPoints;
        for i = 1:numel(xe)
            text(xe(i), ye(i) + 1, sprintf('%.1f', ye(i)), 'HorizontalAlignment', 'center', 'FontSize', 9);
        end
    end
end