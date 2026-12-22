#pragma once

#include "grafo.h"
#include <vector>

// Busqueda BPA desde origen respetando nodos bloqueados.
// Devuelve distancia minima a cada nodo (-1 si no es alcanzable o esta bloqueado).
std::vector<int> bpaDistancias(const Grafo& g, int origen,
                               const std::vector<bool>& bloqueado);

// Busqueda en profundidad (BPP / DFS) iterativa desde inicio.
// Devuelve el tamano de la componente visitada.
int bppComponente(const Grafo& g, int inicio,
                  const std::vector<bool>& bloqueado,
                  std::vector<bool>& visitado);

// devuelve en tamMayor la mayor.
int contarComponentes(const Grafo& g, const std::vector<bool>& bloqueado,
                      int& tamMayor);

bool tieneCiclos(const Grafo& g);

std::vector<int> puntosArticulacion(const Grafo& g);
