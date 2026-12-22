import csv


def leer_csv(ruta):
    with open(ruta, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    metricas = {r["clave"]: int(r["valor"]) for r in leer_csv("results/metricas.csv")}
    prop = leer_csv("results/propagacion.csv")
    guerra = leer_csv("results/guerra_info.csv")
    clave = leer_csv("results/usuarios_clave.csv")

    n = metricas["num_nodos"]
    fin_p = prop[-1]
    fin_g = guerra[-1]

    print("## Resumen general")
    print(f"- Nodos: {n} | Aristas: {metricas['num_aristas']}")
    print(f"- Paciente cero: ID {metricas['paciente_cero']} | Hub principal: ID {metricas['hub_principal']}")
    print(f"- Puntos de articulacion (Tarjan): {metricas['puntos_articulacion']}")
    print(f"- Distancia maxima BPA: {metricas['dist_max']}")
    print(f"- Tiempos (us): BPA={metricas['tiempo_bpa_us']}, "
          f"DFS={metricas['tiempo_dfs_us']}, Ciclos={metricas['tiempo_ciclos_us']}, "
          f"Tarjan={metricas['tiempo_tarjan_us']}\n")

    print("## Comparativa de cortafuegos (presupuesto fijo)")
    print("| Estrategia | Alcanzados | % Red | Salvados | Islas DFS |")
    print("|---|---:|---:|---:|---:|")
    filas = [
        ("Sin intervencion", int(fin_p["normal"]), metricas["componentes_base"]),
        ("Aleatorio", int(fin_p["aleat"]), metricas["componentes_aleat"]),
        ("Hubs", int(fin_p["hubs"]), metricas["componentes_hubs"]),
        ("Tarjan", int(fin_p["tarjan"]), metricas["componentes_tarjan"]),
        ("Tarjan dinamico (p2)", int(fin_p["dinamico"]), metricas.get("componentes_dinamico", metricas["componentes_tarjan"])),
    ]
    base = int(fin_p["normal"])
    for nombre, alc, comps in filas:
        print(f"| {nombre} | {alc} | {alc / n * 100:.1f}% | {max(0, base - alc)} | {comps} |")

    print("\n## Guerra de informacion (final)")
    print(f"- Retraso r=1: Fake={fin_g['fake_r1']} vs Desmentido={fin_g['desm_r1']}")
    print(f"- Retraso r=2: Fake={fin_g['fake_r2']} vs Desmentido={fin_g['desm_r2']}")

    print("\n## Top 6 usuarios clave por aislamiento")
    print("| ID | Estrategia | Grado | Islas (solo) | Aislados (solo) |")
    print("|---:|---|---:|---:|---:|")
    for r in sorted(clave, key=lambda x: int(x["aislados_si_solo"]), reverse=True)[:6]:
        print(f"| {r['nodo']} | {r['estrategia']} | {r['grado']} | "
              f"{r['componentes_si_solo']} | {r['aislados_si_solo']} |")


if __name__ == "__main__":
    main()
