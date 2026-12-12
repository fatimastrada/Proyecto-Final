function U = umbrales_P()
% UMBRALES_P  Umbrales de los marcadores de la onda P (documento Onda_P_FA_ACV).
% Documentar cada uno en la tesis con su fuente.

% ---------------- linea isoelectrica ----------------
U.linea_base       = 'PQ';   % 'PQ' = segmento entre el fin de la P y el inicio del QRS
                             % 'previa' = 30 ms antes de la P (version anterior, v7)

% ---------------- duracion ----------------
U.dur_bia_ms       = 120;    % BIA (parcial/avanzado): duracion >= 120 ms
U.dur_larga_ms     = 130;    % duracion prolongada (ACV): > 130 ms
U.dur_muy_larga_ms = 140;    % duracion prolongada: > 140 ms
U.dur_corta_ms     = 90;     % P corta: <= 90 ms
U.dur_corta2_ms    = 105;    % P corta (criterio alternativo): <= 105 ms

% ---------------- voltaje en I ----------------
U.volt_I_bajo_mV   = 0.10;   % PVL1 <= 0,1 mV

% ---------------- V1: PTFV1 / DTNPV1 ----------------
% OJO: 0,03 mm*s equivale a 3000 uV*ms; 4000 uV*ms equivale a 0,04 mm*s.
% No son el mismo criterio: informarlos por separado con su fuente.
U.ptf_morris_mms   = 0.03;   % PTFV1 anormal > 0,03 mm*s
U.ptf_aric_uVms    = 4000;   % PTFV1 anormal > 4000 uV*ms
U.dtnp_mV          = 0.10;   % profundidad de la porcion terminal >= 0,1 mV
U.ptf_dur_ms       = 40;     % duracion de la porcion terminal >= 40 ms
U.ptf_umbral_mV    = 0.02;   % solo para decidir si existe porcion negativa
                             % (los bordes se miden en los cruces por cero)
U.ptf_sin_pos      = 'excluir';  % registro con P negativa en V1 (sin componente positivo en
                                 % >= frac_latidos de los latidos): 'excluir' = PTFV1 no
                                 % evaluable (NaN); 'toda_P' = se mide el tramo negativo

% ---------------- tiempo al pico ----------------
U.pwpt_II_ms       = 58.25;  % PWPT en II > 58,25 ms

% ---------------- area en II ----------------
% Chen et al. 2022 (consenso ISE/ISHNE) define area = 1/2 x duracion x voltaje
% en II y da el corte ">= 4 ms x mV", citando a Zeng et al. 2003 (estenosis
% mitral). Con ms y mV, una P normal (100 ms, 0,1 mV) ya da 5: el corte esta
% casi con seguridad en unidades Ashman (1 U Ashman = 40 ms x 0,1 mV = 4 ms*mV),
% es decir 4 U Ashman = 16 ms*mV. VERIFICAR en el resumen de Zeng et al. 2003.
U.area_II_msmV     = 16;     % 4 unidades Ashman

% ---------------- eje ----------------
U.eje_min          = 0;      % eje normal entre 0 y 75 grados
U.eje_max          = 75;

% ---------------- dispersion ----------------
U.disp_ms          = 40;     % dispersion >= 40 ms
U.min_deriv_disp   = 3;      % derivaciones minimas para calcularla
U.min_deriv_delin  = 3;      % delineacion confiable: P delineada en >= 3 derivaciones por latido

% ---------------- morfologia ----------------
U.pulmonar_mV      = 0.25;   % P picuda en II >= 0,25 mV (no esta en el documento)
U.bif_amp_mV       = 0.02;   % amplitud minima de cada fase para bifasismo
U.bif_dur_neg_ms   = 20;     % duracion minima de la fase negativa terminal
U.bif_fin_ms       = 15;     % la fase negativa debe terminar a <= 15 ms del fin de la P
U.muesca_sep_ms    = 20;     % separacion minima entre picos para muesca
U.muesca_prom_mV   = 0.01;   % prominencia minima de cada pico
U.muesca_prom_rel  = 0.10;   % o 10 % de la amplitud de la P
U.frac_latidos     = 0.5;    % morfologia presente si aparece en >= 50 % de los latidos con P

% ---------------- MVP ----------------
U.mvp_volt_mV      = [0.10 0.20];   % >0,20: 0 | 0,10-0,20: 1 | <0,10: 2
U.mvp_dur_ms       = [120 140];     % <120: 0 | 120-140: 1 | >140: 2

% ---------------- extrasistoles ----------------
U.esv_rr_rel       = 0.80;   % RR prematuro: < 80 % del RR mediano
U.esv_corr         = 0.80;   % P distinta: correlacion con la plantilla < 0,80
U.esv_corr_qrs     = 0.90;   % QRS igual al habitual: correlacion >= 0,90 (si no, ventricular)
U.esv_qrs_antes_ms = 60;     % ventana del QRS alrededor de la marca R
U.esv_qrs_despues_ms = 100;
end