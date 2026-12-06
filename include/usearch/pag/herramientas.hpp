#pragma once

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

namespace pagbase // aqui van las piezas de mi pag base , se apellidan pagbase xd
{
using namespace std;

const int ANCHO_PROYECCION = 8; // cuantas direcciones de proyeccion hay por nivel de prt
const int CODIGOS_POR_NIVEL = 2 * ANCHO_PROYECCION; // cada direccion tiene signo por eso hay 16 codigos por nivel
const int MAX_ANCHO_HAZ = 100; // tamano maximo del haz cuando se busca vecinos al construir
const int MAX_CANDIDATOS_PES = 64; // cuantos candidatos se revisan como maximo para pes
const unsigned SEMILLA_PROYECCIONES = 42; // semilla fija para que las proyecciones salgan iguales cada vez

inline int tamanoConjuntoTrabajo(int k) // b del algoritmo el tamano del conjunto de trabajo W
{
	if(k <= 10) return 10; // si K es chico W igual tiene 10
	return k; // si K es grande W tiene K
}

inline float productoPunto(const float* a, const float* b, int dim) // producto punto entre dos vectores
{
	float suma = 0.0f;
	for(int i=0; i<dim; i++)
	{
		suma = suma + a[i] * b[i]; // se suma cada multiplicacion
	}
	return suma;
}

inline float distanciaL2(const float* a, const float* b, int dim) // distancia l2 al cuadrado, sin raiz porque no hace falta para comparar
{
	float suma = 0.0f;
	for(int i=0; i<dim; i++)
	{
		float diferencia = a[i] - b[i]; // diferencia en cada dimension
		suma = suma + diferencia * diferencia; // se suma al cuadrado
	}
	return suma;
}

inline float normaVector(const float* a, int dim) // norma o largo del vector
{
	return sqrt(productoPunto(a, a, dim));
}

inline float normalizarVector(float* a, int dim) // deja el vector con norma 1 se usa para coseno recordando que si no hay coseno no hay calculo
{
	float norma = normaVector(a, dim); // calculo la norma
	if(norma > 0.0f) // si es cero no se divide
	{
		for(int i=0; i<dim; i++)
		{
			a[i] = a[i] / norma; // divido cada dimension entre la norma
		}
	}
	return norma;
}

struct Candidato // un punto que aparece en la busqueda
{
	long long id = 0; // id del nodo en el grafo
	float distancia = 0.0f; // distancia que usa pag por dentro
	float distanciaMetrica = 0.0f; // distancia real de la metrica que pide usearch
	float ip = 0.0f; // producto punto de la consulta con el nodo, sirve para predecir con prt
	bool porExpandir = true; // true si todavia no se revisaron sus vecinos
};

struct CandidatoPES // candidato para las aristas extra de pes
{
	long long id; // id del nodo
	float distancia; // distancia al nodo
};

struct Par // par distancia e id para ordenar
{
	float distancia;
	long long id;
};

inline bool menorPar(const Par& a, const Par& b) // para ordenar pares de menor a mayor distancia
{
	return a.distancia < b.distancia;
}

inline bool menorCandidato(const Candidato& a, const Candidato& b) // para ordenar candidatos de menor a mayor distancia
{
	return a.distancia < b.distancia;
}

inline int insertarEnListaLlena(vector<Candidato>& lista, int tam, const Candidato& c) // inserta en una lista ya llena y ordenada, el ultimo se pierde
{
	int pos = 0; // posicion donde va el nuevo
	while(pos < tam && lista[pos].distancia < c.distancia) pos++; // busco donde le toca por distancia
	for(int i=tam - 1; i>pos; i--) lista[i] = lista[i - 1]; // corro los demas un lugar a la derecha
	if(pos < tam) lista[pos] = c; // si entra lo pongo,   si es peor que todos no entra
	return pos;
}

inline int insertarCreciendo(vector<Candidato>& lista, int& tam, const Candidato& c) // inserta en una lista ordenada que todavia tiene espacio
{
	int pos = 0;
	while(pos < tam && lista[pos].distancia < c.distancia) pos++; // busco su lugar
	for(int i=tam; i>pos; i--) lista[i] = lista[i - 1]; // corro los demas a la derecha
	lista[pos] = c; // lo pongo donde corresponde
	tam++; // la lista crece en uno
	return pos;
}

inline void insertarEnConjunto(vector<Candidato>& lista, int& tam, int capacidad, const Candidato& c) // inserta en W, si hay espacio crece y si no reemplaza al peor
{
	if(tam < capacidad) insertarCreciendo(lista, tam, c); // todavia hay espacio
	else insertarEnListaLlena(lista, tam, c); // ya esta llena
}

inline int primeroPorExpandir(const vector<Candidato>& W, int tamW) // busca en W el mas cercano que todavia no se expandio
{
	for(int i=0; i<tamW; i++)
	{
		if(W[i].porExpandir) return i; // el primero que encuentro es el mas cercano porque W esta ordenado
	}
	return -1; // ya no hay nadie por expandir
}

struct Anillo // anillo del algoritmo  cola circular para RF y RT
{
	vector<Candidato> datos; // candidatos guardados
	int cabeza = 0; // donde se escribe el siguiente
	int tam = 0; // cuantos hay guardados
	int capacidad = 0; // cuantos caben
};

inline void iniciarAnillo(Anillo& anillo, int capacidad) // deja el anillo vacio con su capacidad
{
	anillo.datos.assign(capacidad, Candidato()); // reservo el espacio
	anillo.capacidad = capacidad;
	anillo.cabeza = 0;
	anillo.tam = 0;
}

inline void agregarAnillo(Anillo& anillo, const Candidato& c) // guarda un candidato en el anillo, si esta lleno pisa al mas viejo
{
	anillo.datos[anillo.cabeza] = c; // lo pongo en la cabeza
	if(anillo.tam < anillo.capacidad) anillo.tam++; // crece hasta llenarse
	anillo.cabeza = (anillo.cabeza + 1) % anillo.capacidad; // la cabeza avanza y da la vuelta
}

inline void rellenarConjuntoTrabajo(vector<Candidato>& W, int& tamW, int capacidadW, Anillo& RF, Anillo& RT) // al terminar una ronda se rellena W con lo mejor de RF y RT
{
	vector<Candidato> todos; // junto todo lo de los anillos aqui
	for(int i=0; i<RF.tam; i++) todos.push_back(RF.datos[i]); // los de RF, falsos positivos de prt que no entraron a W
	for(int i=0; i<RT.tam; i++) todos.push_back(RT.datos[i]); // los de RT, los que salieron de W sin expandirse
	stable_sort(todos.begin(), todos.end(), menorCandidato); // ordeno de menor a mayor distancia

	int cantidadTodos = todos.size(); // cuantos hay en total
	tamW = capacidadW; // W se llena hasta su capacidad
	if(cantidadTodos < tamW) tamW = cantidadTodos; // o con los que haya si son menos
	for(int i=0; i<tamW; i++) W[i] = todos[i]; // los mejores pasan a W

	int sobran = cantidadTodos - tamW; // los que no entraron a W
	RT.tam = 0; // RT se vacia
	for(int i=0; i<sobran && i<RT.capacidad; i++) // los que sobran se guardan en RT para otra ronda
	{
		RT.datos[i] = todos[cantidadTodos - 1 - i]; // empiezo por los peores,   como en el algoritmo original
		RT.tam++; // RT crece
	}
	RT.cabeza = RT.tam % RT.capacidad; // la cabeza queda despues del ultimo
	RF.tam = 0; // RF se vacia para la siguiente ronda
	RF.cabeza = 0; // RF empieza de cero
}

struct Proyecciones // datos de prt, las proyecciones por nivel
{
	int niveles = 0; // L del algoritmo, cuantos niveles de proyeccion hay
	int dimSubespacio = 0; // cuantas dimensiones tiene cada nivel
	int dimExtendida = 0; // dimensiones despues de rellenar para que sea multiplo de L
	vector<int> permutacion; // orden en que se reparten las dimensiones en los niveles
	vector<float> direcciones; // las 8 direcciones de cada nivel, todas seguidas
};

inline size_t posicionDireccion(const Proyecciones& p, int nivel, int j) // donde empieza la direccion j del nivel en el vector de direcciones
{
	return ((size_t)nivel * ANCHO_PROYECCION + j) * p.dimSubespacio;
}

inline void construirMatrizOrtogonal(int n, mt19937& generador, vector<vector<float>>& R) // matriz ortogonal al azar para sacar direcciones que no se parezcan
{
	normal_distribution<float> normal(0.0f, 1.0f); // numeros con distribucion normal
	R.assign(n, vector<float>(n, 0.0f)); // matriz n por n en cero
	for(int i=0; i<n; i++)
	{
		for(int j=0; j<n; j++)
		{
			R[i][j] = normal(generador); // lleno la matriz al azar
		}
	}

	for(int i=0; i<n; i++) // gram schmidt
	{
		for(int j=0; j<i; j++)
		{
			float punto = 0.0f; // producto punto de la fila i con la fila j
			for(int k=0; k<n; k++) punto = punto + R[i][k] * R[j][k]; // calculo cuanto se parecen
			for(int k=0; k<n; k++) R[i][k] = R[i][k] - punto * R[j][k]; // le quito a la fila i lo que se parece a la fila j
		}
		float norma = 0.0f; // norma de la fila
		for(int k=0; k<n; k++) norma = norma + R[i][k] * R[i][k]; // sumo los cuadrados
		norma = sqrt(norma); // raiz
		for(int k=0; k<n; k++) R[i][k] = R[i][k] / norma; // la dejo con norma 1
	}
}

inline void construirPermutacionBalanceada(const vector<float>& energia, int dimExtendida, int niveles, vector<int>& permutacion, vector<int>& dimsUtiles) // reparte las dimensiones en L niveles con energia parecida
{
	vector<int> orden(dimExtendida); // orden de las dimensiones
	for(int i=0; i<dimExtendida; i++) orden[i] = i; // al inicio en orden normal
	for(int i=1; i<dimExtendida; i++) // ordeno por insercion de mayor a menor energia
	{
		int actual = orden[i]; // dimension que voy a ubicar
		int j = i;
		while(j > 0 && energia[orden[j - 1]] < energia[actual]) // mientras la anterior tenga menos energia esa corre
		{
			orden[j] = orden[j - 1];
			j--;
		}
		orden[j] = actual; // la pongo en su lugar
	}

	int capacidad = dimExtendida / niveles; // cuantas dimensiones caben en cada nivel
	vector<float> energiaSegmento(niveles, 0.0f); // energia acumulada de cada nivel
	vector<vector<int>> segmentos(niveles); // dimensiones de cada nivel

	for(int k=0; k<dimExtendida; k++) // voy dimension por dimension, de la de mas energia a la de menos
	{
		int dimension = orden[k]; // la dimension que toca
		int mejor = -1; // nivel elegido
		float menorEnergia = 3.4e38f; // empiezo con un numero muy grande
		for(int s=0; s<niveles; s++) // busco el nivel con menos energia que todavia tenga espacio
		{
			int cantidadSegmento = segmentos[s].size();
			if(cantidadSegmento < capacidad && energiaSegmento[s] < menorEnergia)
			{
				menorEnergia = energiaSegmento[s]; // me quedo con ese
				mejor = s;
			}
		}
		segmentos[mejor].push_back(dimension); // la dimension va a ese nivel
		energiaSegmento[mejor] = energiaSegmento[mejor] + energia[dimension]; // el nivel suma su energia
	}

	dimsUtiles.assign(niveles, 0); // cuantas dimensiones con energia tiene cada nivel
	for(int l=0; l<niveles; l++)
	{
		int cantidadSegmento = segmentos[l].size();
		for(int k=cantidadSegmento - 1; k>=0; k--) // recorro desde el final
		{
			if(energia[segmentos[l][k]] > 0.0f) // la ultima dimension con energia
			{
				dimsUtiles[l] = k + 1; // las que siguen solo tienen ceros
				break;
			}
		}
	}

	permutacion.clear(); // armo la permutacion final
	for(int l=0; l<niveles; l++)
	{
		int cantidadSegmento = segmentos[l].size();
		for(int k=0; k<cantidadSegmento; k++)
		{
			permutacion.push_back(segmentos[l][k]); // nivel por nivel en orden
		}
	}
}

inline void construirDirecciones(Proyecciones& p, const vector<int>& dimsUtiles, unsigned semilla) // crea las 8 direcciones de cada nivel de prt
{
	p.direcciones.assign((size_t)p.niveles * ANCHO_PROYECCION * p.dimSubespacio, 0.0f); // reservo todas las direcciones
	float escala = 1.0f / sqrt((float)p.niveles); // escala para que la suma de los L niveles no crezca

	for(int l=0; l<p.niveles; l++) // nivel por nivel
	{
		mt19937 generador(semilla + l); // generador con semilla distinta por nivel
		int utiles = dimsUtiles[l]; // dimensiones utiles del nivel
		if(utiles <= 0) utiles = p.dimSubespacio; // si no hay info uso todas

		vector<vector<float>> vectores(ANCHO_PROYECCION, vector<float>(utiles, 0.0f)); // las 8 direcciones del nivel
		vector<vector<float>> R; // matriz ortogonal

		if(ANCHO_PROYECCION <= utiles) // si alcanzan las dimensiones saco las 8 de una sola matriz
		{
			construirMatrizOrtogonal(utiles, generador, R); // otra xd  matriz ortogonal
			for(int i=0; i<ANCHO_PROYECCION; i++)
			{
				for(int r=0; r<utiles; r++) vectores[i][r] = R[r][i]; // cada columna es una direccion
			}
		}
		else
		{
			int bloquesCompletos = ANCHO_PROYECCION / utiles; // si no alcanzan uso varias matrices
			int sobrantes = ANCHO_PROYECCION % utiles; // las que faltan al final
			int indice = 0; // cuantas direcciones llevo
			for(int b=0; b<bloquesCompletos; b++)
			{
				construirMatrizOrtogonal(utiles, generador, R); // otra matriz
				for(int i=0; i<utiles; i++)
				{
					for(int r=0; r<utiles; r++) vectores[indice + i][r] = R[r][i]; // copio sus columnas
				}
				indice = indice + utiles; // avanza
			}
			if(sobrantes > 0) // si faltan algunas
			{
				construirMatrizOrtogonal(utiles, generador, R); // una matriz mas
				for(int i=0; i<sobrantes; i++)
				{
					for(int r=0; r<utiles; r++) vectores[indice + i][r] = R[r][i]; // copio solo las que faltan
				}
			}
		}

		for(int i=0; i<ANCHO_PROYECCION; i++) // guardo las direcciones del nivel con la escala
		{
			float* destino = &p.direcciones[posicionDireccion(p, l, i)]; // donde va la direccion i del nivel l
			for(int c=0; c<utiles; c++) destino[c] = vectores[i][c] * escala; // copio con la escala
		}
	}
}

inline void permutarVector(const Proyecciones& p, const float* original, int dim, float* destino) // ordena el vector segun la permutacion de prt, lo que falta es 0
{
	for(int i=0; i<p.dimExtendida; i++)
	{
		int fuente = p.permutacion[i]; // de que dimension viene
		if(fuente < dim) destino[i] = original[fuente]; // copio el valor
		else destino[i] = 0.0f; // relleno con cero
	}
}

inline void codificarArista(const Proyecciones& p, const float* u, float normaU, const float* w, unsigned char* codigos, float& termino1, float& termino2) // codifica la arista u->w para prt, se guarda al construir el grafo
{
	int D = p.dimExtendida; // dimensiones extendidas
	vector<float> e(D); // e es la parte de w que no va en la direccion de u
	float productoWU = productoPunto(w, u, D); // producto w.u
	float factor = 0.0f; // cuanto de u hay en w
	if(normaU > 0.0f) factor = productoWU / (normaU * normaU); // proyeccion de w sobre u
	for(int i=0; i<D; i++) e[i] = w[i] - factor * u[i]; // le quito a w lo que va en direccion de u

	float sumaProyecciones = 0.0f; // suma de las mejores proyecciones de todos los niveles
	for(int l=0; l<p.niveles; l++) // nivel por nivel
	{
		const float* pedazo = &e[(size_t)l * p.dimSubespacio]; // pedazo de e que corresponde a este nivel
		float mejorValor = 0.0f; // mejor proyeccion del nivel
		int mejorCodigo = 0; // codigo de la mejor direccion
		for(int j=0; j<ANCHO_PROYECCION; j++) // pruebo las 8 direcciones
		{
			float valor = productoPunto(pedazo, &p.direcciones[posicionDireccion(p, l, j)], p.dimSubespacio); // proyeccion del pedazo sobre la direccion j
			int codigo = j; // codigo si es positiva
			if(valor < 0) // si es negativa uso el signo contrario
			{
				valor = -valor; // me quedo con el valor absoluto
				codigo = j + ANCHO_PROYECCION; // codigo con signo menos
			}
			if(j == 0 || valor > mejorValor) // me quedo con la direccion donde se proyecta mas
			{
				mejorValor = valor;
				mejorCodigo = codigo;
			}
		}
		codigos[l] = (unsigned char)mejorCodigo; // codigo del nivel l para esta arista
		sumaProyecciones = sumaProyecciones + mejorValor; // acumulo la proyeccion
	}

	float proyeccionCentro = 0.0f; // proyeccion de u sobre las direcciones elegidas
	for(int l=0; l<p.niveles; l++) // nivel por nivel
	{
		int codigo = codigos[l]; // codigo elegido
		float signo = 1.0f; // signo de la direccion
		if(codigo >= ANCHO_PROYECCION) // si el codigo es de los negativos
		{
			codigo = codigo - ANCHO_PROYECCION; // direccion base
			signo = -1.0f; // signo -
		}
		proyeccionCentro = proyeccionCentro + signo * productoPunto(&u[(size_t)l * p.dimSubespacio], &p.direcciones[posicionDireccion(p, l, codigo)], p.dimSubespacio); // proyecto u sobre esa direccion con su signo
	}
	float normaE2 = productoPunto(e.data(), e.data(), D); // norma de e al cuadrado

	termino2 = normaE2 / sumaProyecciones; // termino2, escala para convertir la suma de la tabla en distancia
	if(termino2 < 0 || !isfinite(termino2)) termino2 = 0; // si sale raro se pone en 0

	termino1 = (proyeccionCentro - (sumaProyecciones * productoWU / normaE2)) / normaU; // termino1, corrige la parte de la direccion de u
	if(!isfinite(termino1) || termino1 > 32767 || termino1 < -32767) termino1 = 0; // si sale infinito o muy grande se pone en 0
}

inline void construirTabla(const Proyecciones& p, const float* consulta, vector<float>& tabla) // tabla de la consulta para prt, se arma una vez por busqueda
{
	tabla.assign((size_t)p.niveles * CODIGOS_POR_NIVEL, 0.0f); // L niveles por 16 codigos
	for(int l=0; l<p.niveles; l++) // nivel por nivel
	{
		const float* pedazo = &consulta[(size_t)l * p.dimSubespacio]; // pedazo de la consulta del nivel
		for(int j=0; j<ANCHO_PROYECCION; j++) // las 8 direcciones
		{
			float valor = productoPunto(pedazo, &p.direcciones[posicionDireccion(p, l, j)], p.dimSubespacio); // proyeccion de la consulta sobre la direccion j
			tabla[l * CODIGOS_POR_NIVEL + j] = -valor; //  va con menos porque la distancia de pag usa 
			tabla[l * CODIGOS_POR_NIVEL + j + ANCHO_PROYECCION] = valor; //  la misma direccion con signo contrario
		}
	}
}

inline float predecirDistancia(const vector<float>& tabla, const unsigned char* codigos, int niveles, float termino1, float termino2, float ipCentro, float mitadNormaVecino) // prt, predice la distancia a un vecino sin calcular la distancia real
{
	float suma = 0.0f;
	for(int l=0; l<niveles; l++) // sumo un valor de la tabla por nivel
	{
		suma = suma + tabla[l * CODIGOS_POR_NIVEL + codigos[l]]; // el codigo de la arista dice que casilla tomar
	}
	return (suma + termino1 * ipCentro) * termino2 + mitadNormaVecino; // distancia predicha, solo sumas en vez de d multiplicaciones
}

}
