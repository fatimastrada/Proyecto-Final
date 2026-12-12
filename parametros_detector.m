function p = parametros_detector()
% PARAMETROS_DETECTOR  Parametros de delinear_P.m identicos a la evaluacion final.
% Los usan calcular_caracteristicas_P.m y ver_onda_P_registro.m, asi que
% cualquier cambio se aplica a los dos.
p.sigma_ms       = 20;
p.sigma_fino_ms  = 8;
p.ventana_max    = 0.35;
p.margen_qrs     = 0.005;
p.dur_min        = 0.040;
p.dur_max        = 0.180;
p.sep_min        = 0.025;
p.sep_max        = 0.140;
p.frac_pico      = 3;
p.frac_borde     = 0.20;
p.persist_ms     = 10;
p.amp_min_rel    = 0.02;
p.frac_qrs       = 0.12;
p.frac_qrs_ventana = 0.12;
p.qrs_negativo   = true;
p.mezcla_borde   = 0;
p.usar_Q_estimada = true;
p.umbral_modo    = 'relativo';
p.frac_max       = 0.25;
p.excluir_qrs_umbral_ms = 40;   % 0 = detector evaluado; 40 = sin el arrastre del QRS (2*sigma)
p.dist_min_ms    = 60;
p.dist_max_ms    = 250;
p.preferir_cercano = true;
p.frac_score     = 0.5;
p.qrs_on_envolvente = false;
p.borde_P        = 'umbral';
p.frac_amp_borde = 0.15;
p.multi_deriv    = false;
p.presencia_multi = true;
p.deriv_presencia = {'II','V1','III','aVF'};
p.presencia_max_iqr_RP_ms   = 60;
p.presencia_pct_alto        = 60;
p.presencia_max_iqr_alto_ms = 100;
p.medicion_P     = 'mediana';
p.ubic_min_lat       = 1;
p.ubic_max_iqr_PR_ms = Inf;
p.corr_PR_ms  = 0;
p.corr_Dur_ms = 0;
p.relajar_extremos = false;
p.deriv_medicion = {'II','I','III','aVF','aVL','V1','V2'};
p.multi_tol_ms   = 40;
end