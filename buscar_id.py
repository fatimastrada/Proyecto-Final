import os
import pandas as pd

# 1. Definir la ruta de la carpeta y los archivos
folder_path = r'C:\Users\Fatim\Desktop\Facultad\Tesis'
input_file = os.path.join(folder_path, 'drgcodes.csv')
output_file = os.path.join(folder_path, 'pacientes_filtrados_subject_id.csv')

# 2. Descripciones a filtrar
target_descriptions = [
    'CVA AND PRECEREBRAL OCCLUSION WITH INFARCTION',
    'INTRACRANIAL HEMORRHAGE OR CEREBRAL INFARCTION W/O CC/MCC',
]

print('Cargando y procesando el archivo CSV...')

# 3. Leer el archivo CSV
df = pd.read_csv(input_file)

# 4. Filtrar por las descripciones deseadas
filtered_df = df[df['description'].isin(target_descriptions)]

# 5. Obtener los subject_id únicos
subject_ids = filtered_df[['subject_id']].drop_duplicates()

# 6. Guardar los subject_id en un nuevo archivo CSV en la misma carpeta
subject_ids.to_csv(output_file, index=False)

print(f'¡Listo! Se guardaron {len(subject_ids)} pacientes en: {output_file}')