# Resultados de rendimiento (fase 3)

Máquina: GCC 16.2.1, GMP 6.3.0 con ensamblador, builds Debug salvo el
experimento con `-O3`. Medidas de una sola pasada: sirven como orden de
magnitud, no como garantía. Sin corpus `bench/corpus/` ni `perf`.

| Tarea | Antes | Después | Resultado |
|:--|--:|--:|:--|
| T3.1 `lcm(1..B1)` secuencial | 16 s para 10^6 | 101 ms para 10^6 | aceptado |
| T3.2 trial division (sin factores pequeños) | ~14 µs/llamada | 0,34 µs/llamada (~40×) | aceptado |
| T3.2 `2^100000 · 3^5000` | — | 0,016 ms | aceptado |
| T3.3 rho Floyd (10×10000) | 57,2 ms, 1/4 aciertos | 11,7 ms, 4/4 aciertos (4,9×) | aceptado |
| T3.4 afín vs Montgomery, `B1=10^4`, n≈200 bits (`--b2 0`) | 51,2 ms | 21,9 ms (2,33×) | **meta no alcanzada** (≥2,5×) |
| T3.4 asignaciones de heap en la escalera (tras calentar) | — | 0 | aceptado |
| T3.7 `mpz_tdiv_r` en vez de `mpz_mod` | 23,4 ms | 22,5 ms (~4 %) | descartado (<5 %) |
| T3.7 `mpz_swap` en vez de `mpz_set` | 22,5 ms | 22,8 ms | descartado |

T3.1 también coincide con `lcm(1..B1)` para `B1 ∈ {2, 10, 100, 10^4, 10^5}`.

La meta de T3.4 no se alcanza: la escalera binaria hace unas 11 multiplicaciones
modulares por bit y todavía no hay reducción de Montgomery (REDC) sobre `mpn`.
La mejora es real, pero insuficiente; no se maquilla el número.

T3.6: caso unitario determinista (`n = 1009 · 1000003`, semilla 80, `B1=100`,
una curva): sin stage 2 no hay factor; con `B2=20000` devuelve 1009. **No se
midió** la mejora mediana ≥2× sobre ≥30 semiprimos de 20 dígitos: ese corpus no
existe en el repo.

T3.7: REDC sobre `mpn`, LTO/PGO y `perf record` quedan sin medir (fuera del
alcance de esta entrega). Con `-O3` en ambos bandos la relación afín/Montgomery
fue 2,24×, es decir, no cambia la conclusión.
