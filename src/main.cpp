#include "algoritmos.h"
#include "experimentos.h"
#include "grafo.h"

#include <iostream>
#include <string>
#include <vector>

using namespace std;

int main(int argc, char* argv[]) {
    string rutaDataset;
    if (argc >= 2) {
        rutaDataset = argv[1];
    } else {
        rutaDataset = "data/facebook_combined.txt";
    }

    int idPacienteCero;
    if (argc >= 3) {
        idPacienteCero = stoi(argv[2]);
    } else {
        idPacienteCero = 77;
    }

    const int presupuestoEscudos = 40;
    const unsigned int semilla = 42;

    Grafo g;
    if (!g.cargarDesdeArchivo(rutaDataset)) {
        cerr << "Error al cargar el dataset: " << rutaDataset << "\n";
        return 1;
    }

    int tamMayor = 0;
    vector<bool> sinBloqueo(g.numNodos(), false);
    int comps = contarComponentes(g, sinBloqueo, tamMayor);
    bool ciclos = tieneCiclos(g);
    vector<int> art = puntosArticulacion(g);

    cout << "Dataset: " << rutaDataset << "\n";
    cout << "Nodos: " << g.numNodos() << " | Aristas: " << g.numAristas() << "\n";
    cout << "Componentes: " << comps << " (mayor: " << tamMayor << ")\n";
    cout << "Tiene ciclos: ";
    if (ciclos) {
        cout << "si\n";
    } else {
        cout << "no\n";
    }
    cout << "Puntos de articulacion: " << art.size() << "\n";

    ejecutarExperimentos(g, "results", idPacienteCero, presupuestoEscudos, semilla);
    cout << "Resultados CSV guardados en results/\n";
    return 0;
}
