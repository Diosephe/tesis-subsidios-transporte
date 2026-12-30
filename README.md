# Subsidios al transporte público

Este repositorio reúne el código de mi tesis de magíster en economía. Estudié cómo cambia el bienestar cuando se subsidia la operación de buses, se aplican tarifas diferenciadas a usuarios o se combinan ambas políticas.

## Resultados de bienestar

En el corredor simulado del Área Metropolitana de Buenos Aires, con un subsidio del **65 %** a la operación, incorporar tarifas diferenciadas por ingreso y horario elevó el bienestar social diario de **587,2** a **aproximadamente 4.100** en la escala de la tesis. El bienestar de la política mixta fue cercano a **siete veces** el de la referencia con tarifa uniforme.

| Escenario | Subsidio operativo | Bienestar diario | Cambio frente a REF65 |
| --- | ---: | ---: | ---: |
| Demanda pura autofinanciada | 0 % | −3.352,6 | −3.939,8 |
| Tarifa uniforme (REF65) | 65 % | 587,2 | 0,0 |
| Tarifa uniforme (SUBX) | 100 % | 3.648,0 | +3.060,8 |
| Política mixta (MIX) | 60 % | 4.021,5 | +3.434,3 |
| Política mixta (MIX) | 65 % | ≈4.100 | ≈+3.500 |
| Política mixta (MIX) | 70 % | 4.067,4 | +3.480,2 |

La tabla 6.2 expresa el bienestar diario en miles de USD de 2018, en la escala del corredor estilizado. Son resultados de una simulación de corto plazo con localización residencial fija.

**Fuente.** Tesis de magíster, Pontificia Universidad Católica de Chile, diciembre de 2025. Tablas 6.2, 7.1, 7.2 y F.2. La fila MIX al 65 % toma las cifras redondeadas de la discusión y las conclusiones (pp. 64 y 68). Los cambios del cuadro usan REF65 = 587,2, como la tabla F.2. La tabla 7.3 implica una referencia distinta, cercana a 2.045,3, por lo que se mantiene como una serie separada.

## Qué compara la simulación

El modelo de elección discreta nested logit incorpora congestión, heterogeneidad entre usuarios y el efecto Mohring. El código calcula bienestar social y excedente del consumidor para distintos escenarios.

- **Subsidio a la oferta.** El escenario `SUBX` recorre niveles de subsidio de 0 % a 100 % en pasos de 5 puntos porcentuales y presenta el cambio en bienestar frente a `REF65`, el escenario de referencia con un subsidio del 65 % a la operación.
- **Subsidio a la demanda.** El escenario aplica tarifas diferenciadas sin subsidio a la operación.
- **Política mixta.** Combina tarifas diferenciadas y subsidio a la operación. El código compara su bienestar con la política de demanda pura y con la referencia.

Estas son comparaciones contrafactuales generadas por el modelo.

## Archivos

- [Stata](stata/) contiene los do-files de preparación de datos. Ajusta las rutas de entrada a la ubicación de [los insumos ENMODO](Data/).
- [Tesis_Final.m](matlab/Tesis_Final.m) contiene las optimizaciones, comparaciones y gráficos de bienestar. Usa MATLAB con Optimization Toolbox para `fmincon`.
