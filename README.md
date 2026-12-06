# EDA-Usearch_PAG_Base
Proyecto final de EDA, Usearch con Pag base reemplazando HNSW 

Esta carpeta es USearch v2.26.5 (https://github.com/unum-cloud/usearch, licencia Apache 2.0 en LICENSE) con el indice HNSW reemplazado por mi PAG Base. Lo demas de USearch (vectores, claves, metricas, guardar y cargar, hilos) sigue igual, solo cambia el grafo que se usa para construir y buscar.

* ARCHIVOS DE MI PAG BASE

-include/usearch/pag/herramientas.hpp: funciones de vectores (producto punto, distancia L2, norma), las proyecciones, la permutacion balanceada, los codigos de aristas para PRT, la prediccion de distancias y las listas y anillos de TFB.
-include/usearch/index_pag.hpp: el indice PAG Base (index_pag_gt). Construye el grafo, elige vecinos con RobustPrune, conecta nodos, aplica PRT-TFB y PES y hace las busquedas. Tambien tiene lo que USearch pide a un indice: insertar, borrar, actualizar, guardar, cargar, busqueda con filtro y busqueda exacta.

* ARCHIVO DE USEARCH CAMBIADO

-include/usearch/index_dense.hpp: incluye index_pag.hpp, usa index_pag_gt en lugar de index_gt (HNSW) y le pasa a PAG la metrica y sus parametros. Las lineas cambiadas tienen un comentario al costado.

Todos los demas archivos son los originales de USearch.

* ARCHIVOS QUE SE GENERAN

-test_pag.exe y test.obj: se generan al compilar.
-tmp.usearch y tmp_metric_make.usearch: indices que guarda y vuelve a cargar la prueba.

* REQUISITOS

Visual Studio Build Tools con el compilador de C++ (MSVC), C++17.

* COMANDOS EN POWERSHELL

1. Entrar a la carpeta
cd ruta\de\USearch_PAG

2. Compilar las pruebas oficiales de USearch con PAG Base
cmd /c '"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul && cl /nologo /O2 /std:c++17 /EHsc /W1 /D_CRT_SECURE_NO_WARNINGS /I include /I stringzilla\include cpp\test.cpp /Fe:test_pag.exe'

Si Visual Studio esta en otra ruta o version, cambiar la ruta de vcvars64.bat. Tambien se puede abrir "x64 Native Tools Command Prompt" y escribir solo la parte que empieza en cl.

3. Ejecutar las pruebas
.\test_pag.exe

Las pruebas crean indices con distintas metricas (l2, coseno, producto interno), tipos de datos (f32, f16, i8, etc.) y conectividades, y luego insertan, buscan, borran, actualizan, guardan, cargan y buscan con filtro, todo con PAG Base. Cada prueba que pasa imprime su nombre.

* PARAMETROS

Son campos de index_dense_config_t, en include/usearch/index_dense.hpp, y se ponen antes de crear el indice. Si no se ponen se usan los valores por defecto.

De USearch:
connectivity (M): vecinos objetivo por nodo, el maximo es 2M. Por defecto 16.
expansion_add (efConstruccion): amplitud de exploracion al construir. Por defecto 128.
expansion_search (efBusqueda): cuantos candidatos explora la busqueda, mas alto da mas recall pero es mas lento. Por defecto 64, se cambia con change_expansion_search.

Agregados para PAG Base:
niveles_proyeccion (L): niveles de proyeccion de PRT, multiplo de 8. Con 0 se calcula dimensiones / 3 (multiplo de 8, minimo 8), por ejemplo 512 para 1536 dimensiones. Con mas niveles PRT se equivoca menos.
max_k_busqueda: K maximo que se va a pedir. Con 0 se usa 100.
margen_prt: tolerancia sobre el error de PRT al descartar vecinos. 0 es PAG Base sin margen, por defecto 0.5.
factor_conjunto: tamano del conjunto de trabajo W, factor_conjunto * max(10, K). Las rondas siguen siendo efBusqueda / max(10, K) como en PAG Base, pero cada ronda revisa mas candidatos. Por defecto 6, con 1 es la busqueda de PAG Base original.
reparar_conectividad: si un nodo queda sin camino desde las entradas se le agrega una arista. Por defecto activado.

* OBSERVACIONES PARA MIS LECTORES

- Intente comentar todo lo posible el código para que se entienda el funcionamiento , pero si hay alguna duda sobre el funcionamiento de PAG se puede consultar a su paper : https://arxiv.org/pdf/2603.06660 
-USearch inserta los vectores uno por uno y PAG Base necesita todos para construir, por eso el grafo se construye en la primera busqueda. Lo que se inserta despues se conecta al grafo en el momento.
-PRT se usa con l2, coseno y producto interno. Con otras metricas (por ejemplo las binarias) el indice funciona igual pero sin PRT, calculando todas las distancias.
-La ultima prueba, test_level_generators, falla y el programa termina con "Fatal signal". Esa prueba revisa los niveles de HNSW y PAG Base tiene un solo nivel, por eso no aplica. Todas las anteriores pasan.
-El borrado lo hace USearch marcando el vector como eliminado: ya no sale en los resultados pero el nodo sigue en el grafo como camino. Cuando se inserta otro vector en ese espacio, PAG desconecta el nodo viejo y conecta el nuevo.
