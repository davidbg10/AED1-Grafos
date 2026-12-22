#include "algoritmos.h"

#include <algorithm>
#include <queue>
#include <stack>


using namespace std;

inline bool estaBloqueado(const vector<bool>& bloqueado, int u) {
    return !bloqueado.empty() && bloqueado[u];
}

void bppArticulacion(const Grafo& g, int u, int padre, int& tiempo,
                     vector<int>& nbpp, vector<int>& bajo,
                     vector<bool>& esArt) {
    nbpp[u] = bajo[u] = ++tiempo;
    int hijos = 0;

    for (int w : g.adyacentes(u)) {
        if (nbpp[w] == 0) {
            ++hijos;
            bppArticulacion(g, w, u, tiempo, nbpp, bajo, esArt);
            bajo[u] = min(bajo[u], bajo[w]);

            // Regla para nodos que no sean raiz
            if (padre != -1 && bajo[w] >= nbpp[u]) {
                esArt[u] = true;
            }
        } else if (w != padre) {
            // retroceso hacia uno ya descubierto
            bajo[u] = min(bajo[u], nbpp[w]);
        }
    }

    // Regla para la raiz
    if (padre == -1 && hijos >= 2) {
        esArt[u] = true;
    }
}

vector<int> bpaDistancias(const Grafo& g, int origen,
                               const vector<bool>& bloqueado) {
    int n = g.numNodos();
    vector<int> dist(n, -1);
    if (origen < 0 || origen >= n || estaBloqueado(bloqueado, origen)) {
        return dist;
    }

    queue<int> cola;
    dist[origen] = 0;
    cola.push(origen);

    while (!cola.empty()) {
        int u = cola.front();
        cola.pop();

        for (int w : g.adyacentes(u)) {
            if (!estaBloqueado(bloqueado, w) && dist[w] == -1) {
                dist[w] = dist[u] + 1;
                cola.push(w);
            }
        }
    }
    return dist;
}

int bppComponente(const Grafo& g, int inicio,
                  const vector<bool>& bloqueado,
                  vector<bool>& visitado) {
    if (visitado[inicio] || estaBloqueado(bloqueado, inicio)) {
        return 0;
    }

    stack<int> pila;
    pila.push(inicio);
    visitado[inicio] = true;
    int tam = 0;

    while (!pila.empty()) {
        int u = pila.top();
        pila.pop();
        ++tam;

        for (int w : g.adyacentes(u)) {
            if (!visitado[w] && !estaBloqueado(bloqueado, w)) {
                visitado[w] = true;
                pila.push(w);
            }
        }
    }
    return tam;
}

int contarComponentes(const Grafo& g, const vector<bool>& bloqueado,
                      int& tamMayor) {
    int n = g.numNodos();
    vector<bool> visitado(n, false);
    int componentes = 0;
    tamMayor = 0;

    for (int i = 0; i < n; ++i) {
        if (!visitado[i] && !estaBloqueado(bloqueado, i)) {
            int tam = bppComponente(g, i, bloqueado, visitado);
            ++componentes;
            if (tam > tamMayor) {
                tamMayor = tam;
            }
        }
    }
    return componentes;
}

bool tieneCiclos(const Grafo& g) {
    int n = g.numNodos();
    vector<bool> visitado(n, false);
    vector<int> padre(n, -1);

    for (int inicio = 0; inicio < n; ++inicio) {
        if (visitado[inicio]) {
            continue;
        }
        stack<int> pila;
        pila.push(inicio);
        visitado[inicio] = true;

        while (!pila.empty()) {
            int u = pila.top();
            pila.pop();

            for (int w : g.adyacentes(u)) {
                if (!visitado[w]) {
                    visitado[w] = true;
                    padre[w] = u;
                    pila.push(w);
                } else if (w != padre[u]) {
                    // Arco fuera del arbol de expansion -> existe ciclo
                    return true;
                }
            }
        }
    }
    return false;
}

vector<int> puntosArticulacion(const Grafo& g) {
    int n = g.numNodos();
    vector<int> nbpp(n, 0);
    vector<int> bajo(n, 0);
    vector<bool> esArt(n, false);
    int tiempo = 0;

    for (int i = 0; i < n; ++i) {
        if (nbpp[i] == 0) {
            bppArticulacion(g, i, -1, tiempo, nbpp, bajo, esArt);
        }
    }

    vector<int> resultado;
    for (int i = 0; i < n; ++i) {
        if (esArt[i]) {
            resultado.push_back(i);
        }
    }
    return resultado;
}
