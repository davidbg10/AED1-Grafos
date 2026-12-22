#pragma once

#include "grafo.h"
#include <string>

void ejecutarExperimentos(const Grafo& g,
                          const std::string& dirSalida,
                          int idPacienteCero,
                          int presupuestoEscudos,
                          unsigned int semilla);
