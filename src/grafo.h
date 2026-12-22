#pragma once

#include <string>
#include <unordered_map>
#include <vector>

class Grafo {
public:
    bool cargarDesdeArchivo(const std::string& ruta);

    int numNodos() const { return (int)adj_.size(); }
    int numAristas() const { return numAristas_; }
    int grado(int u) const { return (int)adj_[u].size(); }

    int idOriginal(int u) const { return ids_[u]; }
    int indiceDe(int idOrig) const;
    const std::vector<int>& adyacentes(int u) const { return adj_[u]; }

private:
    std::vector<std::vector<int>> adj_;
    std::vector<int> ids_;
    std::unordered_map<int, int> idAIdx_;
    int numAristas_ = 0;
};
