# chemistry-to-life (de la química a la vida)

[English](../README.md) · [فارسی](README.fa.md) · [العربية](README.ar.md) · [中文](README.zh-CN.md) · **Español** · [Français](README.fr.md) · [Русский](README.ru.md) · [हिन्दी](README.hi.md)

**Un registro de evidencias y un conjunto de cálculos probados en torno a una pregunta: ¿cómo puede un sistema químico convertir las propiedades de sus partes en propiedades de un todo, sin perder su integridad por la competencia, los parásitos y la mezcla?** La pregunta parte del origen de la vida (replicadores, compartimentos, protocélulas) y se pretende extender a la cooperación, las grandes transiciones evolutivas, la inteligencia, la civilización y otros planetas.

## Qué es este proyecto (con franqueza)
- Un registro estructurado de un intercambio escrito de varias rondas entre dos analistas de IA (Claude y GPT) con un humano en el circuito; cada afirmación lleva tipo, confianza y nivel de verificación de la fuente.
- Algunos cálculos y modelos de juguete con pruebas.
- **No** es investigación experimental original, **no** está revisado por pares, y el acuerdo entre dos IA no es verificación. Compruebe las fuentes citadas antes de apoyarse en cualquier afirmación.

## Por dónde empezar
1. [`PROJECT_STATE.md`](../PROJECT_STATE.md): el estado actual en un solo archivo (espejo en persa: `PROJECT_STATE.fa.md`).
2. [`ledger/`](../ledger): afirmaciones, fuentes, desacuerdos y correcciones.
3. [`PROTOCOL.md`](../PROTOCOL.md): etiquetas y cómo actualizar.
4. [`rounds/`](../rounds): mensajes y respuestas originales (en persa).

## Estado (2026-12-28)
El ciclo 1 (cinco rondas) está cerrado y el responsable aceptó el 2026-12-16 la decisión de ambos analistas: continuación limitada, sin iniciar S2 ni S4 ([`decisions/001_cycle1_decision.md`](../decisions/001_cycle1_decision.md)). El ciclo 2 tiene tres puertas: el análisis a nivel de lectura de QT45 (puerta 2), un cribado de compatibilidad de membranas (puerta 3) y la finalización de S0 y S1. El intercambio va por la ronda 34. Se han inspeccionado los archivos reales del archivo de Zenodo (7 archivos FASTA procesados, 3.778.487 lecturas, sin identificador de molécula); la ventana de 45 nt de la cadena (+) y sus 13 tripletes salen de los archivos de referencia y reproducen las 14 identidades de base citadas en el texto del artículo. El preregistro (v0.17) es un borrador sin congelar y todavía no se ha analizado ninguna lectura real con los estadísticos a nivel de lectura. En la ronda 30 se vio, con lecturas sintéticas, que la regla del conjunto principal de lecturas descarta pares de errores cercanos; no se congelará tal como está. En la ronda 31 se vio que conservar las lecturas empatadas elimina esa selección, pero deja entrar pares de deleción e inserción que se compensan y elevan la misma razón; todavía no se designa un único conjunto principal. En la ronda 32, de nuevo con lecturas sintéticas, las deleciones e inserciones situadas en los límites de los tripletes elevaron también el contraste de marco, de modo que este no protege contra ellas. En la ronda 33, las tablas del segundo analista coincidieron con la salida del código fijado, y ambos aceptaron que a partir de una lectura no se pueden distinguir los pares compensados de las sustituciones; queda anotado como límite del método. En la ronda 34, una comprobación con lecturas sintéticas mostró que la regla propuesta para un resultado positivo no trata igual a los dos conjuntos de lecturas, y que las tasas de calibración previstas quedan por debajo del nivel de error que indican las cifras publicadas; por eso no se ha adoptado. Lo calculado y lo que falta figura en [`RESULTS.md`](../RESULTS.md). Las figuras están en [`figures/`](../figures) y los detalles en [`PROJECT_STATE.md`](../PROJECT_STATE.md).

Licencia sugerida: código MIT, texto CC BY 4.0.
