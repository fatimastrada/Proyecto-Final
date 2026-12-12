# -*- coding: utf-8 -*-
"""
modelo_socioeconomico.py - Modelo ilustrativo de ACV e internaciones evitadas con el
clasificador de riesgo de FA (Seccion 7.9). Cohorte hipotetica de 10 000 adultos >= 65 anos
en ritmo sinusal con un ECG de rutina, seguida 3 anos.

Para cada umbral: cuantos ECG marca el clasificador, cuantas FA futuras quedan dentro de
los marcados, cuantas se detectan antes gracias al monitoreo, cuantos ACV se evitan con la
anticoagulacion y cuanto puede costar el monitoreo por paciente sin superar el costo de
las internaciones evitadas (costo de equilibrio).
Editar UMBRALES con la sensibilidad y especificidad de la prueba nueva (umbrales_uso.py).
"""
N = 10_000            # personas
P = [0.02, 0.04, 0.10]  # FA a 3 anos: 2 % (65-74 anos), 4 % (>= 65 mixto, base), 10 % (alto riesgo)
D = 0.50              # fraccion de las FA marcadas que el monitoreo detecta antes que la atencion habitual
R = 0.03              # riesgo anual de ACV en FA no anticoagulada
T = 3                 # anos de proteccion despues de la deteccion
RRR = 0.64            # reduccion relativa del ACV con anticoagulacion (Hart 2007)
COSTO_ACV = 12_203    # I$ por internacion por ACV isquemico agudo (Dittrich 2024)

UMBRALES = {  # nombre: (sensibilidad, especificidad) en la prueba nueva
    "Monitorear a todos": (1.0, 0.0),
    "Cribado, 80 %": (0.735, 0.496),
    "Intermedio, 76 %": (0.672, 0.568),
    "Diagnostico, 60 %": (0.496, 0.761),
}

print(f"{'prev':>5s} {'umbral':<20s} {'marcados':>9s} {'FA marc.':>9s} {'detect.':>8s} {'ACV evit.':>9s} "
      f"{'monit./ACV':>10s} {'equilibrio I$':>13s}")
for p in P:
    for nom, (se, es) in UMBRALES.items():
        if se is None:
            print(f"{100*p:4.0f}% {nom:<20s}  (falta la sensibilidad y especificidad)"); continue
        fa = N * p
        vp = se * fa
        fp = (1 - es) * (N - fa)
        marc = vp + fp
        det = D * vp
        acv = det * R * T * RRR
        print(f"{100*p:4.0f}% {nom:<20s} {marc:9.0f} {vp:9.0f} {det:8.0f} {acv:9.1f} {marc/acv:10.0f} "
              f"{acv*COSTO_ACV/marc:13.1f}")
    print()

# ---------------- escala pais (Seccion 7.9.3) ----------------
ACV_ANIO = 120_000      # ACV por anio en la Argentina (OCAL 2023)
ISQ = 0.87              # proporcion de ACV isquemicos
FA_NUEVA = 0.10         # ACV isquemicos con FA diagnosticada recien con el ACV (AF-SCREEN)
A = ACV_ANIO * ISQ * FA_NUEVA
print(f"ESCALA PAIS: {A:.0f} ACV isquemicos por anio con FA no conocida")
print(f"{'ECG previo':>10s} {'umbral':<20s} {'ACV evit./anio':>14s} {'muertes':>8s} {'discap.':>8s} {'costo I$ mill.':>14s} {'ACV en 5 anios':>14s}")
for c in (0.5, 0.7, 1.0):
    for nom, (se, es) in UMBRALES.items():
        if se is None or nom == "Monitorear a todos":
            continue
        a = A * c * se * D * RRR
        print(f"{100*c:9.0f}% {nom:<20s} {a:14.0f} {a/3:8.0f} {a/3:8.0f} {a*COSTO_ACV/1e6:14.1f} {5*a:14.0f}")
    print()