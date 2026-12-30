# Preparación de datos en Stata

Ejecuta [run.do](../run.do) desde la raíz del repositorio. Si Stata está en otra carpeta, también puedes pasar la raíz como argumento.

```stata
do "C:/ruta/tesis-subsidios-transporte/run.do" "C:/ruta/tesis-subsidios-transporte"
```

| Paso | Qué hace |
| --- | --- |
| [Paso_1_tessis.do](Paso_1_tessis.do) | Cruza los Excel de hogares, viajes y etapas de `Data/` y construye los grupos de ingreso. |
| [Paso_2_tesis.do](Paso_2_tesis.do) | Prepara una fila por viaje con tiempos, distancias y modos. |
| [Paso_3_tesis.do](Paso_3_tesis.do) | Calcula particiones de demanda, tiempos generalizados y parámetros por grupo. |
| [extras.do](extras.do) | Calcula descriptivos de velocidad a partir de la base enriquecida. Ejecútalo desde la raíz después de `run.do`. |

Los do-files guardan los resultados de trabajo en `outputs/`.
