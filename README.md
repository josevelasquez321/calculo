# Simulador del sistema de frenado · Proyecto ABPro

Página web interactiva del simulador de frenado de un Chevrolet Sail, basada en derivadas y optimización.

**Ver en línea:** https://josevelasquez321.github.io/calculo/

## Pestañas

1. **Velocidad y frenado**: x(t), v(t) = x′(t), a(t) = v′(t), distancia de detención y su derivada, animación de la frenada.
2. **Masa y carga**: efecto de la masa (límite de los frenos frente al neumático), derivada d′(m) y transferencia de carga entre ejes.
3. **Energía y temperatura**: energía cinética, dT/dt por regla de la cadena y aumento de temperatura según la masa del disco.
4. **Presión hidráulica**: P(t), su derivada y efecto de la línea acerada.
5. **Optimización**: velocidad que maximiza el flujo de autos respetando la distancia de detención (regla del cociente y criterio de la primera derivada).

La página es un solo archivo (`index.html`) sin dependencias externas. La versión en Python que genera los gráficos del informe está en `python/simulador_frenado.py`.

Las pruebas del proyecto se realizan en esta página, no en terreno. Los parámetros marcados como supuestos (masa del disco, constantes de tiempo, altura del centro de gravedad) son valores de referencia.
