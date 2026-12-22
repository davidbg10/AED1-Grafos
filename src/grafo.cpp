#include "grafo.h"

#include <algorithm>
#include <fstream>
#include <utility>

using namespace std;

bool Grafo::cargarDesdeArchivo(const string& ruta) {
    ifstream in(ruta);
    if (!in.is_open()) {
        return false;
    }

    vector<pair<int, int>> aristas;
    vector<int> todosIds;
    int u = 0, v = 0;

    while (in >> u >> v) {
        if (u == v) {
            continue;
        }
        aristas.push_back({u, v});
        todosIds.push_back(u);
        todosIds.push_back(v);
    }

    if (todosIds.empty()) {
        return false;
    }

    sort(todosIds.begin(), todosIds.end());
    todosIds.erase(unique(todosIds.begin(), todosIds.end()), todosIds.end());

    ids_ = todosIds;
    idAIdx_.clear();
    for (int i = 0; i < (int)ids_.size(); i++) {
        idAIdx_[ids_[i]] = i;
    }

    adj_.assign(ids_.size(), {});
    for (int i = 0; i < (int)aristas.size(); i++) {
        int a = idAIdx_[aristas[i].first];
        int b = idAIdx_[aristas[i].second];
        adj_[a].push_back(b);
        adj_[b].push_back(a);
    }

    long long sumaGrados = 0;
    for (int i = 0; i < (int)adj_.size(); i++) {
        sort(adj_[i].begin(), adj_[i].end());
        adj_[i].erase(unique(adj_[i].begin(), adj_[i].end()), adj_[i].end());
        sumaGrados += adj_[i].size();
    }
    numAristas_ = sumaGrados / 2;

    return true;
}

int Grafo::indiceDe(int idOrig) const {
    auto it = idAIdx_.find(idOrig);
    if (it == idAIdx_.end()) {
        return -1;
    }
    return it->second;
}
