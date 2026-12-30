# Simulación en MATLAB

En MATLAB, selecciona esta carpeta como directorio de trabajo y ejecuta:

```matlab
Tesis_Final
```

[Tesis_Final.m](Tesis_Final.m) usa los parámetros incluidos en el script, compara las políticas y genera gráficos de bienestar. Escribe las referencias en archivos `.mat` y el diccionario de resultados en `resultados_tesis.xlsx`. Usa Optimization Toolbox para `fmincon` y MATLAB R2024a o posterior porque el script define funciones locales entre bloques de código. [Funciones locales en scripts de MATLAB](https://www.mathworks.com/help/matlab/matlab_prog/local-functions-in-scripts.html)

Si quieres revisar el cálculo de las constantes del logit anidado, ejecuta [calibrartheta.m](calibrartheta.m) con el comando `calibrartheta`.
