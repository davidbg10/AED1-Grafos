#include "experimentos.h"
#include "algoritmos.h"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <queue>
#include <random>
#include <utility>
#include <vector>

using namespace std;

struct InfoArticulacion {
    int idx;
    int aislados;
    int comps;
    int grado;
};

bool compararInfo(const InfoArticulacion& a, const InfoArticulacion& b) {
    if (a.aislados != b.aislados) return a.aislados > b.aislados;
    if (a.comps != b.comps) return a.comps > b.comps;
    if (a.grado != b.grado) return a.grado > b.grado;
    return a.idx < b.idx;
}

long long microsegundos(chrono::steady_clock::time_point ini, chrono::steady_clock::time_point fin) {
    return chrono::duration_cast<chrono::microseconds>(fin - ini).count();
}

vector<bool> hacerMascara(int n, const vector<int>& escudos) {
    vector<bool> mask(n, false);
    for (int u : escudos) {
        if (u >= 0 && u < n) {
            mask[u] = true;
        }
    }
    return mask;
}

// Busca el nodo con mas grado a distancia >= 3 del paciente cero
int buscarHubDesmentido(const Grafo& g, const vector<int>& distNormal, int excluir) {
    int mejor = -1;
    for (int i = 0; i < g.numNodos(); i++) {
        if (i == excluir || distNormal[i] < 3) {
            continue;
        }
        if (mejor == -1 || g.grado(i) > g.grado(mejor)) {
            mejor = i;
        }
    }
    if (mejor != -1) {
        return mejor;
    }

    // Por si el grafo es muy pequeno y no hay nodos a distancia >= 3
    if (excluir == 0 && g.numNodos() > 1) {
        mejor = 1;
    } else {
        mejor = 0;
    }
    for (int i = 0; i < g.numNodos(); i++) {
        if (i == excluir) {
            continue;
        }
        if (g.grado(i) > g.grado(mejor)) {
            mejor = i;
        }
    }
    return mejor;
}

vector<int> seleccionarTopHubs(const Grafo& g, int k, int excluir) {
    vector<pair<int, int>> orden; // (grado, id)
    for (int i = 0; i < g.numNodos(); i++) {
        if (i != excluir) {
            orden.push_back({g.grado(i), i});
        }
    }

    // Ordenamos de mayor a menor grado
    sort(orden.begin(), orden.end(), greater<pair<int, int>>());

    vector<int> res;
    for (int i = 0; i < (int)orden.size() && i < k; i++) {
        res.push_back(orden[i].second);
    }
    return res;
}

vector<int> seleccionarAleatorios(int n, int k, int excluir, unsigned int semilla) {
    vector<int> cand;
    for (int i = 0; i < n; i++) {
        if (i != excluir) {
            cand.push_back(i);
        }
    }
    mt19937 rng(semilla);
    shuffle(cand.begin(), cand.end(), rng);
    if ((int)cand.size() > k) {
        cand.resize(k);
    }
    sort(cand.begin(), cand.end());
    return cand;
}

vector<int> seleccionarTopTarjan(const Grafo& g, const vector<int>& art, int k, int excluir) {
    vector<InfoArticulacion> lista;
    int n = g.numNodos();
    vector<bool> mask(n, false);

    for (int u : art) {
        if (u == excluir) {
            continue;
        }
        mask[u] = true;
        int tamMayor = 0;
        int comps = contarComponentes(g, mask, tamMayor);
        int aislados = (n - 1) - tamMayor;
        mask[u] = false;
        lista.push_back({u, aislados, comps, g.grado(u)});
    }

    sort(lista.begin(), lista.end(), compararInfo);

    vector<int> out;
    for (int i = 0; i < (int)lista.size() && i < k; i++) {
        out.push_back(lista[i].idx);
    }
    return out;
}

void exportarBarridoK(const Grafo& g, const string& dirSalida, int p0,
                      const vector<int>& art, unsigned int semilla) {
    int n = g.numNodos();
    vector<int> presupuestos = {5, 10, 20, 40, 60, 80, 100};

    // Tarjan es fijo (como maximo los puntos de articulacion disponibles)
    vector<int> escTarjan = seleccionarTopTarjan(g, art, (int)art.size(), p0);
    vector<bool> maskTarjan = hacerMascara(n, escTarjan);
    int tamMayor = 0;
    int compsTarjan = contarComponentes(g, maskTarjan, tamMayor);
    vector<int> distTarjan = bpaDistancias(g, p0, maskTarjan);
    int alcTarjan = 0;
    for (int d : distTarjan) {
        if (d >= 0) alcTarjan++;
    }

    ofstream f(dirSalida + "/barrido_k.csv");
    f << "k,alc_hubs,comps_hubs,alc_aleat,comps_aleat,alc_tarjan,comps_tarjan,k_tarjan\n";

    for (int k : presupuestos) {
        vector<int> escHubs = seleccionarTopHubs(g, k, p0);
        vector<int> escAleat = seleccionarAleatorios(n, k, p0, semilla);

        vector<bool> maskHubs = hacerMascara(n, escHubs);
        vector<bool> maskAleat = hacerMascara(n, escAleat);

        int compsHubs = contarComponentes(g, maskHubs, tamMayor);
        int compsAleat = contarComponentes(g, maskAleat, tamMayor);

        vector<int> distHubs = bpaDistancias(g, p0, maskHubs);
        vector<int> distAleat = bpaDistancias(g, p0, maskAleat);

        int alcHubs = 0, alcAleat = 0;
        for (int d : distHubs) {
            if (d >= 0) alcHubs++;
        }
        for (int d : distAleat) {
            if (d >= 0) alcAleat++;
        }

        f << k << "," << alcHubs << "," << compsHubs << ","
          << alcAleat << "," << compsAleat << ","
          << alcTarjan << "," << compsTarjan << "," << escTarjan.size() << "\n";
    }
    f.close();
}

vector<int> curvaAcumulada(const vector<int>& dist) {
    int maxD = 0;
    for (int d : dist) {
        if (d > maxD) maxD = d;
    }
    vector<int> porPaso(maxD + 1, 0);
    for (int d : dist) {
        if (d >= 0) porPaso[d]++;
    }
    for (int i = 1; i <= maxD; i++) {
        porPaso[i] += porPaso[i - 1];
    }
    return porPaso;
}

vector<int> simularCortafuegosDinamico(const Grafo& g, int origen,
                                       const vector<int>& escudos, int pasoBloqueo,
                                       vector<bool>& bloqueadoOut) {
    int n = g.numNodos();
    vector<int> estado(n, -1);
    bloqueadoOut.assign(n, false);
    queue<int> q;

    estado[origen] = 0;
    q.push(origen);
    int total = 1;
    int t = 0;
    vector<int> acum;

    while (!q.empty()) {
        acum.push_back(total);
        if (t == pasoBloqueo) {
            for (int s : escudos) {
                if (estado[s] == -1) {
                    bloqueadoOut[s] = true;
                }
            }
        }
        int tamNivel = (int)q.size();
        for (int i = 0; i < tamNivel; i++) {
            int u = q.front();
            q.pop();
            for (int w : g.adyacentes(u)) {
                if (estado[w] == -1 && !bloqueadoOut[w]) {
                    estado[w] = t + 1;
                    q.push(w);
                    total++;
                }
            }
        }
        t++;
    }
    return acum;
}

// Guerra de informacion: si empatan en el mismo paso, gana el desmentido
vector<pair<int, int>> simularGuerraInfo(const Grafo& g, int origenFake,
                                         int origenReal, int retraso) {
    int n = g.numNodos();
    vector<int> estado(n, 0); // 0 libre, 1 fake, 2 desmentido
    queue<int> qFake, qReal;
    int cFake = 0, cReal = 0;

    estado[origenFake] = 1;
    qFake.push(origenFake);
    cFake++;

    if (retraso == 0 && estado[origenReal] == 0) {
        estado[origenReal] = 2;
        qReal.push(origenReal);
        cReal++;
    }

    vector<pair<int, int>> hist;
    int t = 0;
    while (!qFake.empty() || !qReal.empty() || t <= retraso) {
        hist.push_back({cFake, cReal});

        int szR = (int)qReal.size();
        for (int i = 0; i < szR; i++) {
            int u = qReal.front();
            qReal.pop();
            for (int w : g.adyacentes(u)) {
                if (estado[w] == 0) {
                    estado[w] = 2;
                    qReal.push(w);
                    cReal++;
                }
            }
        }

        int szF = (int)qFake.size();
        for (int i = 0; i < szF; i++) {
            int u = qFake.front();
            qFake.pop();
            for (int w : g.adyacentes(u)) {
                if (estado[w] == 0) {
                    estado[w] = 1;
                    qFake.push(w);
                    cFake++;
                }
            }
        }

        t++;
        if (t == retraso && estado[origenReal] == 0) {
            estado[origenReal] = 2;
            qReal.push(origenReal);
            cReal++;
        }
    }
    return hist;
}

int valorEnPaso(const vector<int>& v, size_t paso) {
    if (v.empty()) return 0;
    if (paso < v.size()) {
        return v[paso];
    }
    return v.back();
}

void volcarUsuariosClave(ofstream& f, const Grafo& g, const vector<int>& lista, const string& nombre) {
    int n = g.numNodos();
    vector<bool> solo(n, false);
    for (int u : lista) {
        solo[u] = true;
        int tm = 0;
        int c = contarComponentes(g, solo, tm);
        int aislados = (n - 1) - tm;
        solo[u] = false;
        f << g.idOriginal(u) << "," << nombre << "," << g.grado(u)
          << "," << c << "," << aislados << "\n";
    }
}

void ejecutarExperimentos(const Grafo& g,
                          const string& dirSalida,
                          int idPacienteCero,
                          int presupuestoEscudos,
                          unsigned int semilla) {
    int n = g.numNodos();
    int p0 = g.indiceDe(idPacienteCero);
    if (p0 < 0) p0 = 0;

    vector<bool> sinBloqueo(n, false);

    auto t0 = chrono::steady_clock::now();
    vector<int> distNormal = bpaDistancias(g, p0, sinBloqueo);
    auto t1 = chrono::steady_clock::now();
    int topHub = buscarHubDesmentido(g, distNormal, p0);
    int tamMayorBase = 0;
    int compsBase = contarComponentes(g, sinBloqueo, tamMayorBase);
    auto t2 = chrono::steady_clock::now();
    bool hayCiclos = tieneCiclos(g);
    auto t3 = chrono::steady_clock::now();
    vector<int> art = puntosArticulacion(g);
    auto t4 = chrono::steady_clock::now();

    vector<int> escTarjan = seleccionarTopTarjan(g, art, presupuestoEscudos, p0);
    vector<int> escHubs = seleccionarTopHubs(g, presupuestoEscudos, p0);
    vector<int> escAleat = seleccionarAleatorios(n, presupuestoEscudos, p0, semilla);

    vector<bool> maskTarjan = hacerMascara(n, escTarjan);
    vector<bool> maskHubs = hacerMascara(n, escHubs);
    vector<bool> maskAleat = hacerMascara(n, escAleat);
    vector<bool> maskDin;

    vector<int> distAleat = bpaDistancias(g, p0, maskAleat);
    vector<int> distHubs = bpaDistancias(g, p0, maskHubs);
    vector<int> distTarjan = bpaDistancias(g, p0, maskTarjan);

    vector<int> cNorm = curvaAcumulada(distNormal);
    vector<int> cAleat = curvaAcumulada(distAleat);
    vector<int> cHubs = curvaAcumulada(distHubs);
    vector<int> cTarjan = curvaAcumulada(distTarjan);
    vector<int> cDin = simularCortafuegosDinamico(g, p0, escTarjan, 2, maskDin);

    vector<pair<int, int>> g1 = simularGuerraInfo(g, p0, topHub, 1);
    vector<pair<int, int>> g2 = simularGuerraInfo(g, p0, topHub, 2);

    int distMax = 0;
    for (int d : distNormal) {
        if (d > distMax) distMax = d;
    }

    int tamMayor = 0;
    int compsTarjan = contarComponentes(g, maskTarjan, tamMayor);
    int compsDinamico = contarComponentes(g, maskDin, tamMayor);
    int compsHubs = contarComponentes(g, maskHubs, tamMayor);
    int compsAleat = contarComponentes(g, maskAleat, tamMayor);

    // Exportar metricas.csv
    ofstream fMetricas(dirSalida + "/metricas.csv");
    fMetricas << "clave,valor\n";
    fMetricas << "num_nodos," << n << "\n";
    fMetricas << "num_aristas," << g.numAristas() << "\n";
    fMetricas << "paciente_cero," << g.idOriginal(p0) << "\n";
    fMetricas << "hub_principal," << g.idOriginal(topHub) << "\n";
    fMetricas << "componentes_base," << compsBase << "\n";
    fMetricas << "componentes_aleat," << compsAleat << "\n";
    fMetricas << "componentes_hubs," << compsHubs << "\n";
    fMetricas << "componentes_tarjan," << compsTarjan << "\n";
    fMetricas << "componentes_dinamico," << compsDinamico << "\n";
    fMetricas << "puntos_articulacion," << art.size() << "\n";
    if (hayCiclos) {
        fMetricas << "tiene_ciclos,1\n";
    } else {
        fMetricas << "tiene_ciclos,0\n";
    }
    fMetricas << "dist_max," << distMax << "\n";
    fMetricas << "presupuesto_escudos," << presupuestoEscudos << "\n";
    fMetricas << "tiempo_bpa_us," << microsegundos(t0, t1) << "\n";
    fMetricas << "tiempo_dfs_us," << microsegundos(t1, t2) << "\n";
    fMetricas << "tiempo_ciclos_us," << microsegundos(t2, t3) << "\n";
    fMetricas << "tiempo_tarjan_us," << microsegundos(t3, t4) << "\n";
    fMetricas.close();

    // Exportar propagacion.csv
    size_t maxP = max({cNorm.size(), cAleat.size(), cHubs.size(), cTarjan.size(), cDin.size()});
    ofstream fProp(dirSalida + "/propagacion.csv");
    fProp << "paso,normal,aleat,hubs,tarjan,dinamico\n";
    for (size_t t = 0; t < maxP; t++) {
        fProp << t << "," << valorEnPaso(cNorm, t) << ","
              << valorEnPaso(cAleat, t) << "," << valorEnPaso(cHubs, t) << ","
              << valorEnPaso(cTarjan, t) << "," << valorEnPaso(cDin, t) << "\n";
    }
    fProp.close();

    // Exportar guerra_info.csv
    size_t maxG = max(g1.size(), g2.size());
    ofstream fGuerra(dirSalida + "/guerra_info.csv");
    fGuerra << "paso,fake_r1,desm_r1,fake_r2,desm_r2\n";
    for (size_t t = 0; t < maxG; t++) {
        pair<int, int> p1, p2;
        if (t < g1.size()) {
            p1 = g1[t];
        } else {
            p1 = g1.back();
        }
        if (t < g2.size()) {
            p2 = g2[t];
        } else {
            p2 = g2.back();
        }
        fGuerra << t << "," << p1.first << "," << p1.second << ","
                << p2.first << "," << p2.second << "\n";
    }
    fGuerra.close();

    // Exportar nodos_bfs.csv
    ofstream fNodos(dirSalida + "/nodos_bfs.csv");
    fNodos << "nodo,grado,dist_normal,dist_aleat,dist_hubs,dist_tarjan,es_tarjan,es_hub,es_aleat\n";
    for (int i = 0; i < n; i++) {
        int esT = 0, esH = 0, esA = 0;
        if (maskTarjan[i]) esT = 1;
        if (maskHubs[i]) esH = 1;
        if (maskAleat[i]) esA = 1;

        fNodos << g.idOriginal(i) << "," << g.grado(i) << ","
               << distNormal[i] << "," << distAleat[i] << ","
               << distHubs[i] << "," << distTarjan[i] << ","
               << esT << "," << esH << "," << esA << "\n";
    }
    fNodos.close();

    // Exportar usuarios_clave.csv
    ofstream fClave(dirSalida + "/usuarios_clave.csv");
    fClave << "nodo,estrategia,grado,componentes_si_solo,aislados_si_solo\n";
    volcarUsuariosClave(fClave, g, escTarjan, "Tarjan");
    volcarUsuariosClave(fClave, g, escHubs, "Hubs");
    fClave.close();

    exportarBarridoK(g, dirSalida, p0, art, semilla);
}
