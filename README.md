# Subsidios al transporte público

Este repositorio reúne el código de mi tesis de magíster en economía. Estudié cómo cambia el bienestar cuando se subsidia la operación de buses, se aplican tarifas diferenciadas a usuarios o se combinan ambas políticas.

## Qué compara la simulación

El modelo de elección discreta nested logit incorpora congestión, heterogeneidad entre usuarios y el efecto Mohring. El código calcula bienestar social y excedente del consumidor para distintos escenarios.

- **Subsidio a la oferta.** El escenario `SUBX` recorre niveles de subsidio de 0 % a 100 % en pasos de 5 puntos porcentuales y presenta el cambio en bienestar frente a `REF65`, el escenario de referencia con un subsidio del 65 % a la operación.
- **Subsidio a la demanda.** El escenario aplica tarifas diferenciadas sin subsidio a la operación.
- **Política mixta.** Combina tarifas diferenciadas y subsidio a la operación. El código compara su bienestar con la política de demanda pura y con la referencia.

Estas son comparaciones contrafactuales generadas por el modelo.

## Archivos

- [Stata](stata/) contiene los do-files de preparación de datos. Ajusta las rutas de entrada a la ubicación de [los insumos ENMODO](Data/).
- [Tesis_Final.m](matlab/Tesis_Final.m) contiene las optimizaciones, comparaciones y gráficos de bienestar. Usa MATLAB con Optimization Toolbox para `fmincon`.
