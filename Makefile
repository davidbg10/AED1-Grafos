all: simulador

simulador: src/main.cpp src/grafo.cpp src/algoritmos.cpp src/experimentos.cpp src/*.h
	g++ -O2 -std=c++17 -Wall src/main.cpp src/grafo.cpp src/algoritmos.cpp src/experimentos.cpp -o simulador

run: simulador
	mkdir -p results
	./simulador

comparar:
	python3 scripts/comparar_resultados.py

web:
	python3 scripts/generar_web.py

todo: run comparar web

clean:
	rm -f simulador results/*.csv results/*.html
