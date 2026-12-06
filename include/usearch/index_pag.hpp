#pragma once

#include <atomic>
#include <cstring>
#include <iterator>
#include <limits>
#include <mutex>
#include <vector>

#include <usearch/index.hpp>
#include <usearch/index_plugins.hpp>
#include <usearch/pag/herramientas.hpp> // mis piezas de pag base: prt, listas, anillos

#if defined(USEARCH_DEFINED_CPP17)
#include <shared_mutex>
#endif

namespace unum
{
namespace usearch
{
namespace pag // todo lo de pag va en su propio espacio para no mezclar con usearch 
{
using namespace std; 

template <typename tipo_at>
void intercambiar(tipo_at& a, tipo_at& b) // intercambia dos variables, lo usa swap
{
	tipo_at temporal = move(a);
	a = move(b);
	b = move(temporal);
}


template <typename distance_at = default_distance_t, typename key_at = default_key_t, typename compressed_slot_at = default_slot_t, typename dynamic_allocator_at = allocator<byte_t>, typename tape_allocator_at = dynamic_allocator_at>
class index_pag_gt // mi indice pag base, usearch lo usa en lugar de hnsw
{
public:
	using distance_t = distance_at; // estos nombres los pide usearch, son los mismos que tiene hnsw
	using vector_key_t = key_at;
	using key_t = vector_key_t;
	using compressed_slot_t = compressed_slot_at;
	using dynamic_allocator_t = dynamic_allocator_at;
	using tape_allocator_t = tape_allocator_at;
	using member_cref_t = member_cref_gt<vector_key_t>;
	using member_ref_t = member_ref_gt<vector_key_t>;

	template <typename ref_at, typename index_at> class member_iterator_gt // iterador para que usearch pueda recorrer los vectores guardados
	{
		friend class index_pag_gt;
		index_at* index_ = nullptr;
		compressed_slot_t slot_{};

	public:
		using iterator_category = random_access_iterator_tag;
		using value_type = ref_at;
		using difference_type = ptrdiff_t;
		using pointer = void;
		using reference = ref_at;

		member_iterator_gt() noexcept {}
		member_iterator_gt(index_at* index, compressed_slot_t slot) noexcept : index_(index), slot_(slot) {}

		reference operator*() const noexcept { return index_->at(slot_); }
		vector_key_t key() const noexcept { return index_->claves_[(size_t)slot_]; }

		friend inline compressed_slot_t get_slot(const member_iterator_gt& it) noexcept { return it.slot_; }
		friend inline vector_key_t get_key(const member_iterator_gt& it) noexcept { return it.key(); }

		member_iterator_gt operator++(int) noexcept { member_iterator_gt viejo(index_, slot_); ++(*this); return viejo; }
		member_iterator_gt operator--(int) noexcept { member_iterator_gt viejo(index_, slot_); --(*this); return viejo; }
		member_iterator_gt operator+(difference_type d) noexcept { return member_iterator_gt(index_, (compressed_slot_t)((size_t)slot_ + d)); }
		member_iterator_gt operator-(difference_type d) noexcept { return member_iterator_gt(index_, (compressed_slot_t)((size_t)slot_ - d)); }
		member_iterator_gt& operator++() noexcept { slot_ = (compressed_slot_t)((size_t)slot_ + 1); return *this; }
		member_iterator_gt& operator--() noexcept { slot_ = (compressed_slot_t)((size_t)slot_ - 1); return *this; }
		member_iterator_gt& operator+=(difference_type d) noexcept { slot_ = (compressed_slot_t)((size_t)slot_ + d); return *this; }
		member_iterator_gt& operator-=(difference_type d) noexcept { slot_ = (compressed_slot_t)((size_t)slot_ - d); return *this; }
		bool operator==(const member_iterator_gt& otro) const noexcept { return index_ == otro.index_ && slot_ == otro.slot_; }
		bool operator!=(const member_iterator_gt& otro) const noexcept { return index_ != otro.index_ || slot_ != otro.slot_; }
	};

	using member_iterator_t = member_iterator_gt<member_ref_t, index_pag_gt>; // iteradores que usa usearch
	using member_citerator_t = member_iterator_gt<member_cref_t, index_pag_gt const>;

	using value_type = vector_key_t;
	using allocator_type = dynamic_allocator_t;
	using size_type = size_t;
	using difference_type = ptrdiff_t;
	using reference = member_ref_t;
	using const_reference = member_cref_t;
	using pointer = void;
	using const_pointer = void;
	using iterator = member_iterator_t;
	using const_iterator = member_citerator_t;

private:
	struct NodoPAG // nodo del grafo de pag
	{
		vector<compressed_slot_t> vecinos; // vecinos del nodo, las aristas
		vector<unsigned char> codigos; // codigos de prt de cada arista, L por arista
		vector<float> termino1; //por aristas
		vector<float> termino2; 
	};

	struct ResultadoPAG // un resultado de la busqueda
	{
		distance_t distancia; // distancia real
		compressed_slot_t slot; // posicion del vector en el indice
	};

	struct Contexto // memoria de trabajo de cada hilo para buscar
	{
		vector<unsigned> marcas; // marcas para saber si un nodo ya se visito
		unsigned marca = 0; // marca actual cambia en cada busqueda para no limpiar todo
		vector<float> tabla; // tabla de prt de la consulta
		vector<float> consulta; // consulta ya permutada
		vector<float> auxiliar; // espacio auxiliar
		vector<float> temporal; // espacio temporal
		vector<pagbase::Candidato> W; // W del algoritmo,  conjunto de trabajo
		vector<pagbase::Candidato> mejores; // los K mejores encontrados
		pagbase::Anillo RF; // RF del algoritmo, anillo de falsos positivos de prt
		pagbase::Anillo RT; // RT del algoritmo, anillo de los que salen de W sin expandir
		vector<ResultadoPAG> resultados; // lo que se devuelve a usearch
		vector<size_t> tocados; // nodos que se tocaron
		size_t distancias = 0; // cuantas distancias reales se calcularon
		size_t expandidos = 0; // cuantos nodos se expandieron
	};

#if defined(USEARCH_DEFINED_CPP17)
	using shared_mutex_t = shared_mutex;
#else
	using shared_mutex_t = unfair_shared_mutex_t;
#endif
	using lectura_t = shared_lock_gt<shared_mutex_t>; // candado para leer, varios hilos a la vez
	using escritura_t = unique_lock<shared_mutex_t>; // candado para escribir, un solo hilo

public:
	struct add_result_t // resultado de agregar un vector, como lo pide usearch
	{
		error_t error{};
		size_t new_size{};
		size_t visited_members{};
		size_t computed_distances{};
		size_t computed_distances_in_refines{};
		size_t computed_distances_in_reverse_refines{};
		compressed_slot_t slot{};

		explicit operator bool() const noexcept { return !error; }
		add_result_t failed(error_t message) noexcept
		{
			error = move(message);
			return move(*this);
		}
	};

	struct match_t // un vecino encontrado  ... clave y distancia
	{
		member_cref_t member;
		distance_t distance;

		inline match_t() noexcept : member({nullptr, 0}), distance((numeric_limits<distance_t>::max)()) {}
		inline match_t(member_cref_t m, distance_t d) noexcept : member(m), distance(d) {}
		inline match_t(match_t&& otro) noexcept : member({otro.member.key.ptr(), otro.member.slot}), distance(otro.distance) {}
		inline match_t(const match_t& otro) noexcept : member({otro.member.key.ptr(), otro.member.slot}), distance(otro.distance) {}
		inline match_t& operator=(const match_t& otro) noexcept
		{
			member.key.reset(otro.member.key.ptr());
			member.slot = otro.member.slot;
			distance = otro.distance;
			return *this;
		}
		inline match_t& operator=(match_t&& otro) noexcept
		{
			member.key.reset(otro.member.key.ptr());
			member.slot = otro.member.slot;
			distance = otro.distance;
			return *this;
		}
	};

	class search_result_t // resultado de la busqueda 
	{
		const index_pag_gt* index_ = nullptr;
		const vector<ResultadoPAG>* top_ = nullptr;

		friend class index_pag_gt;
		inline search_result_t(const index_pag_gt& index, const vector<ResultadoPAG>* top) noexcept : index_(&index), top_(top) {}

	public:
		size_t count{}; // cuantos resultados hay
		size_t visited_members{};
		size_t computed_distances{}; // distancias calculadas, el comparador lo usa
		error_t error{};

		inline search_result_t() noexcept {}
		inline search_result_t(search_result_t&&) = default;
		inline search_result_t& operator=(search_result_t&&) = default;

		explicit operator bool() const noexcept { return !error; }
		search_result_t failed(error_t message) noexcept
		{
			error = move(message);
			return move(*this);
		}

		inline operator size_t() const noexcept { return count; }
		inline size_t size() const noexcept { return count; }
		inline bool empty() const noexcept { return !count; }
		inline match_t operator[](size_t i) const noexcept { return at(i); }
		inline match_t front() const noexcept { return at(0); }
		inline match_t back() const noexcept { return at(count - 1); }
		inline bool contains(vector_key_t key) const noexcept
		{
			for(size_t i=0; i!=count; i++)
				if(at(i).member.key == key)
					return true;
			return false;
		}
		inline match_t at(size_t i) const noexcept 
		{
			ResultadoPAG r = (*top_)[i];
			return {index_->ref_((size_t)r.slot), r.distancia};
		}

		inline size_t merge_into(vector_key_t* keys, distance_t* distances, size_t old_count, size_t max_count) const noexcept // junta resultados con otra lista ordenada, lo usa usearch con varios indices
		{
			size_t merged_count = old_count;
			for(size_t i=0; i!=count; i++)
			{
				match_t result = operator[](i);
				distance_t* merged_end = distances + merged_count;
				size_t offset = lower_bound(distances, merged_end, result.distance) - distances;
				if(offset == max_count)
					continue;
				size_t count_worse = merged_count - offset - (max_count == merged_count);
				memmove(keys + offset + 1, keys + offset, count_worse * sizeof(vector_key_t));
				memmove(distances + offset + 1, distances + offset, count_worse * sizeof(distance_t));
				keys[offset] = result.member.key;
				distances[offset] = result.distance;
				merged_count = merged_count + (merged_count != max_count);
			}
			return merged_count;
		}

		inline size_t dump_to(vector_key_t* keys, distance_t* distances) const noexcept // copia claves y distancias a los arreglos del que llama
		{
			for(size_t i=0; i!=count; i++)
			{
				match_t result = operator[](i);
				keys[i] = result.member.key;
				distances[i] = result.distance;
			}
			return count;
		}

		inline size_t dump_to(vector_key_t* keys) const noexcept
		{
			for(size_t i=0; i!=count; i++)
			{
				match_t result = operator[](i);
				keys[i] = result.member.key;
			}
			return count;
		}

		inline size_t dump_to(vector_key_t* keys, distance_t* distances, size_t capacity) const noexcept
		{
			size_t i = 0;
			size_t initialized_count = count;
			if(capacity < initialized_count) initialized_count = capacity;
			for(; i!=initialized_count; i++)
			{
				match_t result = operator[](i);
				keys[i] = result.member.key;
				distances[i] = result.distance;
			}
			for(; i!=capacity; i++)
			{
				keys[i] = vector_key_t{};
				distances[i] = numeric_limits<distance_t>::has_signaling_NaN ? numeric_limits<distance_t>::signaling_NaN() : (numeric_limits<distance_t>::max)();
			}
			return initialized_count;
		}

		inline size_t dump_to(vector_key_t* keys, size_t capacity) const noexcept
		{
			size_t i = 0;
			size_t initialized_count = count;
			if(capacity < initialized_count) initialized_count = capacity;
			for(; i!=initialized_count; i++)
			{
				match_t result = operator[](i);
				keys[i] = result.member.key;
			}
			for(; i!=capacity; i++)
				keys[i] = vector_key_t{};
			return initialized_count;
		}
	};

	struct cluster_result_t // lo pide usearch, pag no hace clusters por niveles
	{
		error_t error{};
		size_t visited_members{};
		size_t computed_distances{};
		match_t cluster{};

		explicit operator bool() const noexcept { return !error; }
		cluster_result_t failed(error_t message) noexcept
		{
			error = move(message);
			return move(*this);
		}
	};

	struct stats_t // estadisticas del grafo
	{
		size_t nodes{};
		size_t edges{};
		size_t max_edges{};
		size_t allocated_bytes{};
	};

	class neighbors_view_t // para ver los vecinos de un nodo
	{
		const index_pag_gt* index_ = nullptr;
		const compressed_slot_t* inicio_ = nullptr;
		size_t tam_ = 0;

	public:
		class const_iterator
		{
			const index_pag_gt* index_ = nullptr;
			const compressed_slot_t* pos_ = nullptr;

		public:
			using iterator_category = random_access_iterator_tag;
			using value_type = member_cref_t;
			using difference_type = ptrdiff_t;
			using pointer = void;
			using reference = member_cref_t;

			const_iterator() noexcept = default;
			const_iterator(const index_pag_gt* index, const compressed_slot_t* pos) noexcept : index_(index), pos_(pos) {}

			reference operator*() const noexcept { return index_->ref_((size_t)(*pos_)); }
			compressed_slot_t slot() const noexcept { return *pos_; }

			const_iterator& operator++() noexcept { ++pos_; return *this; }
			const_iterator operator++(int) noexcept { const_iterator viejo = *this; ++pos_; return viejo; }
			const_iterator& operator--() noexcept { --pos_; return *this; }
			const_iterator operator--(int) noexcept { const_iterator viejo = *this; --pos_; return viejo; }
			const_iterator& operator+=(difference_type d) noexcept { pos_ = pos_ + d; return *this; }
			const_iterator& operator-=(difference_type d) noexcept { pos_ = pos_ - d; return *this; }
			const_iterator operator+(difference_type d) const noexcept { return {index_, pos_ + d}; }
			const_iterator operator-(difference_type d) const noexcept { return {index_, pos_ - d}; }
			difference_type operator-(const const_iterator& otro) const noexcept { return pos_ - otro.pos_; }
			bool operator==(const const_iterator& otro) const noexcept { return pos_ == otro.pos_; }
			bool operator!=(const const_iterator& otro) const noexcept { return pos_ != otro.pos_; }
		};

		using iterator = const_iterator;
		using value_type = member_cref_t;
		using size_type = size_t;

		neighbors_view_t() noexcept = default;
		neighbors_view_t(const index_pag_gt* index, const compressed_slot_t* inicio, size_t tam) noexcept : index_(index), inicio_(inicio), tam_(tam) {}

		size_t size() const noexcept
		{
			if(index_)
				return tam_;
			return 0;
		}
		bool empty() const noexcept { return size() == 0; }
		member_cref_t operator[](size_t i) const noexcept { return index_->ref_((size_t)inicio_[i]); }
		const_iterator begin() const noexcept
		{
			if(index_)
				return const_iterator{index_, inicio_};
			return const_iterator{};
		}
		const_iterator end() const noexcept
		{
			if(index_)
				return const_iterator{index_, inicio_ + tam_};
			return const_iterator{};
		}
		const_iterator cbegin() const noexcept { return begin(); }
		const_iterator cend() const noexcept { return end(); }
	};

	struct state_result_t // resultado de crear o copiar un indice
	{
		index_pag_gt index;
		error_t error;

		explicit operator bool() const noexcept { return !error; }
		state_result_t failed(error_t message) noexcept
		{
			error = move(message);
			return move(*this);
		}
		operator index_pag_gt&&() &&
		{
			if(error)
				usearch_raise_runtime_error(error.what());
			return move(index);
		}
	};
	using copy_result_t = state_result_t;

private:
	index_config_t config_{}; // configuracion de usearch, M y ef
	index_limits_t limits_{0, 0}; // limites de memoria e hilos
	dynamic_allocator_t dynamic_allocator_{};
	tape_allocator_t tape_allocator_{};
	memory_mapped_file_t archivoVisto_{}; // si el indice se abre desde archivo sin copiar

	size_t capacidad_ = 0; // cuantos vectores caben
	atomic<size_t> cantidad_{0}; // cuantos vectores hay

	vector<vector_key_t> claves_; // clave de cada vector
	vector<NodoPAG> nodos_; // el grafo, un nodo por vector
	vector<vector<compressed_slot_t>> entrantes_; // aristas que llegan a cada nodo, para pes y para borrar
	vector<vector<pagbase::CandidatoPES>> candidatosPES_; // candidatos de pes de cada nodo
	vector<float> vectores_; // los vectores guardados en float
	vector<float> normas_; // norma de cada vector
	vector<float> mitadNormas_; // mitad de la norma al cuadrado, se usa en la distancia de pag
	pagbase::Proyecciones proy_; // datos de prt
	vector<compressed_slot_t> semillas_; // semillas para empezar a construir
	vector<compressed_slot_t> entradas_; // puntos de entrada de la busqueda

	bool sellado_ = false; // true cuando el grafo ya esta construido
	bool conPRT_ = false; // true si la metrica permite usar prt
	metric_kind_t tipoMetrica_ = metric_kind_t::unknown_k; // metrica: l2, coseno o producto interno
	size_t dim_ = 0; // dimensiones de los vectores
	cast_punned_t aFloat_ = nullptr; // funcion para pasar los vectores a float

	int nivelesPedidos_ = 0; // L pedido, 0 es automatico
	int maxK_ = 100; // K maximo que se va a pedir
	int maxEntradas_ = 100; // cuantas entradas se guardan
	int efPedido_ = 0; // ef de busqueda que pidio usearch
	int efConstruccion_ = 200; // ef de construccion
	int anchoHazObjetivo_ = 100; // ancho del haz al buscar vecinos al construir
	int M_ = 16; // M del algoritmo, aristas por nodo
	int gradoMaximo_ = 32; // grado maximo, 2M
	size_t tamanoUltimaEleccion_ = 0; // para no repetir la eleccion de entradas

	//float margenPRT_ = 1.0f;
	float margenPRT_ = 0.5f; // margen de prt en 0.5, con L=512 da la misma precision con menos distancias
	int factorConjunto_ = 6; // W es 6 veces mas grande que en pag base, asi cada ronda revisa mas candidatos
	bool mejoraReparar_ = true; // mejora C, reparar nodos que quedan sin camino
	float sigmaPRT_ = 0.0f; // error medio de prt, se usa para el margen
	size_t reparados_ = 0; // cuantos nodos se repararon

	mutable vector<Contexto> contextos_; // un contexto por hilo
	mutable shared_mutex_t candado_; // candado del indice

public:
	explicit index_pag_gt(dynamic_allocator_t dynamic_allocator = {}, tape_allocator_t tape_allocator = {}) noexcept(false) : dynamic_allocator_(move(dynamic_allocator)), tape_allocator_(move(tape_allocator)) {} // constructor vacio

	explicit index_pag_gt(index_config_t config, dynamic_allocator_t dynamic_allocator = {}, tape_allocator_t tape_allocator = {}) noexcept(false) : index_pag_gt(dynamic_allocator, tape_allocator) // constructor con la configuracion de usearch
	{
		config.validate(); // reviso que la configuracion este bien
		config_ = config;
	}

	index_pag_gt fork() noexcept // indice nuevo con la misma configuracion pero vacio
	{
		index_pag_gt otro(config_, dynamic_allocator_, tape_allocator_);
		otro.copiarConfiguracion_(*this);
		return otro;
	}

	~index_pag_gt() noexcept { reset(); }

	index_pag_gt(index_pag_gt&& otro) noexcept { swap(otro); }

	index_pag_gt& operator=(index_pag_gt&& otro) noexcept
	{
		swap(otro);
		return *this;
	}

	static state_result_t make(index_config_t config = {}, dynamic_allocator_t dynamic_allocator = {}, tape_allocator_t tape_allocator = {}) noexcept // crea el indice, asi lo llama usearch
	{
		state_result_t result;
		result.error = config.validate();
		if(result.error)
			return result;
		index_pag_gt index(config, move(dynamic_allocator), move(tape_allocator));
		result.index = move(index);
		return result;
	}

	copy_result_t copy(index_copy_config_t config = {}) const noexcept // copia todo el indice
	{
		(void)config;
		copy_result_t result;
		lectura_t lock(candado_);
		index_pag_gt& otro = result.index;
		try
		{
			otro.copiarConfiguracion_(*this);
			otro.config_ = config_;
			otro.limits_ = limits_;
			otro.capacidad_ = capacidad_;
			otro.cantidad_ = cantidad_.load();
			otro.claves_ = claves_;
			otro.nodos_ = nodos_;
			otro.entrantes_ = entrantes_;
			otro.candidatosPES_ = candidatosPES_;
			otro.vectores_ = vectores_;
			otro.normas_ = normas_;
			otro.mitadNormas_ = mitadNormas_;
			otro.proy_ = proy_;
			otro.semillas_ = semillas_;
			otro.entradas_ = entradas_;
			otro.sellado_ = sellado_;
			otro.efPedido_ = efPedido_;
			otro.tamanoUltimaEleccion_ = tamanoUltimaEleccion_;
			otro.sigmaPRT_ = sigmaPRT_;
			otro.reparados_ = reparados_;
			otro.contextos_.resize(contextos_.size());
		}
		catch (...)
		{
			return result.failed("Out of memory!");
		}
		return result;
	}

	member_citerator_t cbegin() const noexcept { return {this, (compressed_slot_t)(0u)}; }
	member_citerator_t cend() const noexcept { return {this, (compressed_slot_t)(size())}; }
	member_citerator_t begin() const noexcept { return {this, (compressed_slot_t)(0u)}; }
	member_citerator_t end() const noexcept { return {this, (compressed_slot_t)(size())}; }
	member_iterator_t begin() noexcept { return {this, (compressed_slot_t)(0u)}; }
	member_iterator_t end() noexcept { return {this, (compressed_slot_t)(size())}; }

	member_ref_t at(compressed_slot_t slot) noexcept { return {direccionClave_((size_t)slot), (size_t)slot}; }
	member_cref_t at(compressed_slot_t slot) const noexcept { return ref_((size_t)slot); }
	member_iterator_t iterator_at(compressed_slot_t slot) noexcept { return {this, slot}; }
	member_citerator_t citerator_at(compressed_slot_t slot) const noexcept { return {this, slot}; }

	size_t connectivity() const noexcept { return config_.connectivity; } // M
	size_t capacity() const noexcept { return capacidad_; } // capacidad
	size_t size() const noexcept { return cantidad_; } // cuantos vectores hay
	size_t max_level() const noexcept { return 0; } // pag no tiene niveles como hnsw, siempre 0
	const index_config_t& config() const noexcept { return config_; }
	const index_limits_t& limits() const noexcept { return limits_; }
	bool is_immutable() const noexcept { return bool(archivoVisto_); }
	explicit operator bool() const noexcept { return config_.is_valid(); }

	neighbors_view_t neighbors(compressed_slot_t slot, size_t level) const noexcept // vecinos de un nodo, solo existe el nivel 0
	{
		if(level > 0)
			return {};
		const NodoPAG& nodo = nodos_[(size_t)slot];
		return {this, nodo.vecinos.data(), nodo.vecinos.size()};
	}
	neighbors_view_t neighbors(member_citerator_t member, size_t level) const noexcept { return neighbors(get_slot(member), level); }
	size_t level_of(compressed_slot_t) const noexcept { return 0; }
	size_t level_of(member_citerator_t) const noexcept { return 0; }

	const dynamic_allocator_t& dynamic_allocator() const noexcept { return dynamic_allocator_; }
	const tape_allocator_t& tape_allocator() const noexcept { return tape_allocator_; }

	size_t nodos_reparados() const noexcept { return reparados_; } // nodos reparados por la mejora C
	float sigma_prt() const noexcept { return sigmaPRT_; } // error de prt

	//void configurar_pag(metric_kind_t metrica, scalar_kind_t escalar, size_t dimensiones, cast_punned_t aFloat, size_t niveles, size_t maxK, float margenPRT, bool repararConectividad)
	void configurar_pag(metric_kind_t metrica, scalar_kind_t escalar, size_t dimensiones, cast_punned_t aFloat, size_t niveles, size_t maxK, float margenPRT, bool repararConectividad, size_t factorConjunto) // recibe tambien factorConjunto, el tamano de W
	{
		escritura_t lock(candado_); // nadie mas puede tocar el indice mientras se configura
		aFloat_ = aFloat; // como pasar a float
		margenPRT_ = 0.0f; // sin margen es pag base puro
		if(margenPRT > 0.0f)
			margenPRT_ = margenPRT; // margen B que llega de usearch
		mejoraReparar_ = repararConectividad; // mejora C
		factorConjunto_ = 1; // con 1 la busqueda es la de pag base original
		if(factorConjunto > 1) // si llega mas de 1 se usa ese
			factorConjunto_ = (int)factorConjunto; // el factor que pidio usearch
		if(sellado_ || cantidad_ > 0) // si ya hay datos no se cambia la metrica ni L
			return;
		tipoMetrica_ = metrica; // metrica
		dim_ = dimensiones; // dimensiones
		bool metricaConProyecciones = metrica == metric_kind_t::l2sq_k || metrica == metric_kind_t::cos_k || metrica == metric_kind_t::ip_k; // prt solo sirve con distancias que salen de productos punto
		conPRT_ = metricaConProyecciones && escalar != scalar_kind_t::b1x8_k && dimensiones > 0; // con vectores binarios no se usa prt
		nivelesPedidos_ = (int)niveles; // L pedido
		maxK_ = 100;
		if(maxK != 0) // si no se pide K se usa 100
			maxK_ = (int)maxK;
		maxEntradas_ = pagbase::tamanoConjuntoTrabajo(maxK_); // b para el K maximo
		prepararDimensiones_(); // calculo L y las dimensiones de cada nivel
		asegurarMemoria_(); // reservo memoria
	}

	void clear() noexcept // borra los vectores pero deja la memoria
	{
		escritura_t lock(candado_);
		limpiar_();
	}

	void reset() noexcept // borra todo y libera la memoria
	{
		escritura_t lock(candado_);
		limpiar_();
		vector<vector_key_t>().swap(claves_);
		vector<NodoPAG>().swap(nodos_);
		vector<vector<compressed_slot_t>>().swap(entrantes_);
		vector<vector<pagbase::CandidatoPES>>().swap(candidatosPES_);
		vector<float>().swap(vectores_);
		vector<float>().swap(normas_);
		vector<float>().swap(mitadNormas_);
		vector<Contexto>().swap(contextos_);
		capacidad_ = 0;
		limits_ = index_limits_t{0, 0};
		archivoVisto_ = memory_mapped_file_t{};
	}

	void swap(index_pag_gt& otro) noexcept // intercambia todo con otro indice
	{
		intercambiar(config_, otro.config_);
		intercambiar(limits_, otro.limits_);
		intercambiar(dynamic_allocator_, otro.dynamic_allocator_);
		intercambiar(tape_allocator_, otro.tape_allocator_);
		intercambiar(archivoVisto_, otro.archivoVisto_);
		intercambiar(capacidad_, otro.capacidad_);
		size_t cantidadMia = cantidad_;
		cantidad_ = otro.cantidad_.load();
		otro.cantidad_ = cantidadMia;
		intercambiar(claves_, otro.claves_);
		intercambiar(nodos_, otro.nodos_);
		intercambiar(entrantes_, otro.entrantes_);
		intercambiar(candidatosPES_, otro.candidatosPES_);
		intercambiar(vectores_, otro.vectores_);
		intercambiar(normas_, otro.normas_);
		intercambiar(mitadNormas_, otro.mitadNormas_);
		intercambiar(proy_, otro.proy_);
		intercambiar(semillas_, otro.semillas_);
		intercambiar(entradas_, otro.entradas_);
		intercambiar(sellado_, otro.sellado_);
		intercambiar(conPRT_, otro.conPRT_);
		intercambiar(tipoMetrica_, otro.tipoMetrica_);
		intercambiar(dim_, otro.dim_);
		intercambiar(aFloat_, otro.aFloat_);
		intercambiar(nivelesPedidos_, otro.nivelesPedidos_);
		intercambiar(maxK_, otro.maxK_);
		intercambiar(maxEntradas_, otro.maxEntradas_);
		intercambiar(efPedido_, otro.efPedido_);
		intercambiar(efConstruccion_, otro.efConstruccion_);
		intercambiar(anchoHazObjetivo_, otro.anchoHazObjetivo_);
		intercambiar(M_, otro.M_);
		intercambiar(gradoMaximo_, otro.gradoMaximo_);
		intercambiar(tamanoUltimaEleccion_, otro.tamanoUltimaEleccion_);
		intercambiar(margenPRT_, otro.margenPRT_);
		intercambiar(factorConjunto_, otro.factorConjunto_); // intercambio tambien el factor de W
		intercambiar(mejoraReparar_, otro.mejoraReparar_);
		intercambiar(sigmaPRT_, otro.sigmaPRT_);
		intercambiar(reparados_, otro.reparados_);
		intercambiar(contextos_, otro.contextos_);
	}

	bool try_reserve(index_limits_t limits) usearch_noexcept_m // reserva memoria para limits.members vectores
	{
		escritura_t lock(candado_);
		if(limits.threads_add < limits_.threads_add)
			limits.threads_add = limits_.threads_add;
		if(limits.threads_search < limits_.threads_search)
			limits.threads_search = limits_.threads_search;
		if(limits.members < capacidad_)
			limits.members = capacidad_;
		try
		{
			capacidad_ = limits.members;
			limits_ = limits;
			if(contextos_.size() < limits.threads())
				contextos_.resize(limits.threads());
			asegurarMemoria_();
		}
		catch (...)
		{
			return false;
		}
		return true;
	}

	bool reserve(index_limits_t limits) usearch_noexcept_m { return try_reserve(limits); }

	template <typename value_at, typename metric_at, typename callback_at = dummy_callback_t, typename prefetch_at = dummy_prefetch_t>
	add_result_t add(vector_key_t key, value_at&& value, metric_at&& metric, index_update_config_t config = {}, callback_at&& callback = callback_at{}, prefetch_at&& prefetch = prefetch_at{}) usearch_noexcept_m // insertar un vector, usearch llama aqui cuando hace add
	{
		(void)prefetch;
		add_result_t result;
		if(is_immutable()) // si el indice se abrio solo para ver no se puede agregar
			return result.failed("Can't add to an immutable index");
		if(!config.expansion) // si no piden ef de construccion uso el de usearch
			config.expansion = default_expansion_add();

		escritura_t lock(candado_); // un solo hilo inserta a la vez
		Contexto* ctx = contexto_(config.thread); // memoria del hilo
		if(!ctx)
			return result.failed("Reserve capacity ahead of insertions!");
		size_t viejo = cantidad_.load(); // posicion donde va el nuevo vector
		if(viejo >= capacidad_) // si no hay espacio hay que reservar antes
			return result.failed("Reserve capacity ahead of insertions!");

		claves_[viejo] = key; // guardo la clave
		nodos_[viejo] = NodoPAG(); // nodo vacio, todavia sin aristas
		entrantes_[viejo].clear(); // nadie le apunta todavia
		candidatosPES_[viejo].clear(); // sin candidatos pes
		cantidad_ = viejo + 1; // hay un vector mas
		result.new_size = viejo + 1;
		result.slot = (compressed_slot_t)viejo;
		callback(at(result.slot)); // aviso a usearch para que guarde el vector

		efPedido_ = (int)config.expansion; // guardo el ef de construccion pedido
		guardarFlotante_(viejo, (const byte_t*)value, *ctx); // guardo el vector en float, permutado para prt

		size_t antes = ctx->distancias;
		size_t expandidosAntes = ctx->expandidos;
		if(sellado_) // si el grafo ya existe se conecta de una vez, si no se espera a la primera busqueda
			insertarEnLinea_(viejo, metric, *ctx);
		result.computed_distances = ctx->distancias - antes;
		result.visited_members = ctx->expandidos - expandidosAntes;
		return result;
	}

	template <typename value_at, typename metric_at, typename callback_at = dummy_callback_t, typename prefetch_at = dummy_prefetch_t>
	add_result_t update(member_iterator_t iterator, vector_key_t key, value_at&& value, metric_at&& metric, index_update_config_t config = {}, callback_at&& callback = callback_at{}, prefetch_at&& prefetch = prefetch_at{}) usearch_noexcept_m // actualizar un vector que ya existe, se reutiliza su posicion
	{
		(void)prefetch;
		add_result_t result;
		if(!config.expansion)
			config.expansion = default_expansion_add();

		escritura_t lock(candado_);
		Contexto* ctx = contexto_(config.thread);
		if(!ctx)
			return result.failed("Reserve capacity ahead of updates!");
		size_t slot = (size_t)(get_slot(iterator)); // posicion del vector que se actualiza

		callback(at((compressed_slot_t)slot));
		claves_[slot] = key; // clave nueva
		efPedido_ = (int)config.expansion;
		if(sellado_) // si el grafo ya existe le quito sus aristas viejas
			desconectar_(slot);
		guardarFlotante_(slot, (const byte_t*)value, *ctx); // guardo el vector nuevo

		size_t antes = ctx->distancias;
		size_t expandidosAntes = ctx->expandidos;
		if(sellado_) // y lo vuelvo a conectar en el grafo
			insertarEnLinea_(slot, metric, *ctx);
		result.computed_distances = ctx->distancias - antes;
		result.visited_members = ctx->expandidos - expandidosAntes;
		result.new_size = cantidad_;
		result.slot = (compressed_slot_t)slot;
		return result;
	}

	template <typename value_at, typename metric_at, typename predicate_at = dummy_predicate_t, typename prefetch_at = dummy_prefetch_t>
	search_result_t search(value_at&& query, size_t wanted, metric_at&& metric, index_search_config_t config = {}, predicate_at&& predicate = predicate_at{}, prefetch_at&& prefetch = prefetch_at{}) const usearch_noexcept_m // buscar los K vecinos de una consulta, usearch llama aqui cuando hace search
	{
		(void)prefetch;
		if(!wanted) // si no piden nada no busco
			return search_result_t{};
		if(!config.expansion) // si no piden ef de busqueda uso el de usearch
			config.expansion = default_expansion_search();

		Contexto* ctx = contexto_(config.thread); // memoria del hilo
		vector<ResultadoPAG>* listaResultados = nullptr;
		if(ctx)
			listaResultados = &ctx->resultados;
		search_result_t result{*this, listaResultados};
		if(!cantidad_.load()) // si no hay vectores no hay nada que buscar
			return result;
		if(!ctx)
			return result.failed("Thread index out of bounds");

		int b = pagbase::tamanoConjuntoTrabajo((int)wanted); // b del algoritmo para este K
		if(!config.exact)
			prepararGrafo_(metric, *ctx, b); // si es la primera busqueda aqui se construye el grafo de pag

		lectura_t lock(candado_); // varios hilos pueden buscar a la vez
		size_t antes = ctx->distancias;
		size_t expandidosAntes = ctx->expandidos;
		const byte_t* consulta = (const byte_t*)query; // la consulta
		if(config.exact)
			buscarExacto_(consulta, wanted, metric, predicate, *ctx); // busqueda exacta, compara con todos
		else
			buscarPAG_(consulta, wanted, config.expansion, metric, predicate, *ctx); // busqueda de pag base
		result.count = ctx->resultados.size(); // cuantos resultados encontre
		result.computed_distances = ctx->distancias - antes; // distancias reales que se calcularon
		result.visited_members = ctx->expandidos - expandidosAntes;
		return result;
	}

	template <typename value_at, typename metric_at, typename predicate_at = dummy_predicate_t, typename prefetch_at = dummy_prefetch_t>
	cluster_result_t cluster(value_at&& query, size_t level, metric_at&& metric, index_cluster_config_t config = {}, predicate_at&& predicate = predicate_at{}, prefetch_at&& prefetch = prefetch_at{}) const noexcept // lo pide usearch, busca el representante mas cercano
	{
		(void)prefetch;
		cluster_result_t result;
		if(!cantidad_.load())
			return result.failed("No clusters to identify");
		Contexto* ctx = contexto_(config.thread);
		if(!ctx)
			return result.failed("Thread index out of bounds");

		if(level == 0) // nivel 0 es buscar el mas cercano
		{
			index_search_config_t busqueda;
			busqueda.thread = config.thread;
			busqueda.expansion = config.expansion;
			search_result_t encontrados = search(query, 1, metric, busqueda, predicate);
			if(!encontrados)
				return result.failed(move(encontrados.error));
			if(!encontrados.count)
				return result.failed("No clusters to identify");
			result.cluster = encontrados[0];
			result.computed_distances = encontrados.computed_distances;
			result.visited_members = encontrados.visited_members;
			return result;
		}

		prepararGrafo_(metric, *ctx, maxEntradas_); // en otro nivel uso las entradas del grafo
		lectura_t lock(candado_);
		const byte_t* consulta = (const byte_t*)query;
		bool hay = false;
		size_t mejor = 0;
		float mejorDistancia = 0.0f;
		for(size_t i=0; i<entradas_.size(); i++) // reviso cada entrada
		{
			size_t s = (size_t)entradas_[i];
			if(!predicate(ref_(s)))
				continue;
			float d = (float)metric(consulta, ref_(s));
			result.computed_distances++;
			if(!hay || d < mejorDistancia) // me quedo con la mas cercana
			{
				hay = true;
				mejor = s;
				mejorDistancia = d;
			}
		}
		if(!hay)
			return result.failed("No clusters to identify");
		result.cluster = match_t{ref_(mejor), (distance_t)mejorDistancia};
		return result;
	}

	stats_t stats() const noexcept // estadisticas del grafo para usearch
	{
		stats_t result{};
		size_t n = cantidad_;
		for(size_t i=0; i<n; i++)
		{
			result.nodes++;
			result.edges = result.edges + nodos_[i].vecinos.size(); // cuento aristas
			result.max_edges = result.max_edges + config_.connectivity_base;
			result.allocated_bytes = result.allocated_bytes + bytesNodo_(i); // bytes de cada nodo
		}
		return result;
	}

	stats_t stats(size_t level) const noexcept
	{
		if(level > 0)
			return stats_t{};
		return stats();
	}

	stats_t stats(stats_t* stats_per_level, size_t max_level) const noexcept
	{
		stats_t result = stats();
		stats_per_level[0] = result;
		for(size_t l=1; l<=max_level; l++)
			stats_per_level[l] = stats_t{};
		return result;
	}

	size_t memory_usage(size_t allocator_entry_bytes = default_allocator_entry_bytes()) const noexcept // memoria que usa el indice
	{
		size_t total = 0;
		if(!archivoVisto_)
		{
			stats_t s = stats();
			total = total + s.allocated_bytes;
			total = total + s.nodes * allocator_entry_bytes;
		}
		total = total + (capacidad_ * (sizeof(vector_key_t) + sizeof(NodoPAG) + sizeof(float) * 2) + allocator_entry_bytes);
		total = total + (contextos_.size() * (sizeof(Contexto) + capacidad_ * sizeof(unsigned)) + allocator_entry_bytes * 3);
		return total;
	}

	double inverse_log_connectivity() const { return 1.0 / log((double)config_.connectivity); }
	size_t neighbors_base_bytes() const { return config_.connectivity_base * sizeof(compressed_slot_t) + sizeof(uint32_t); }
	size_t neighbors_bytes() const { return config_.connectivity * sizeof(compressed_slot_t) + sizeof(uint32_t); }

	size_t serialized_length() const noexcept // bytes que ocupa al guardarlo
	{
		lectura_t lock(candado_);
		size_t total = sizeof(uint64_t) * TAMANO_CABECERA;
		size_t n = cantidad_;
		if(sellado_ && conPRT_)
			total = total + (proy_.permutacion.size() * sizeof(int32_t) + proy_.direcciones.size() * sizeof(float));
		total = total + (semillas_.size() + entradas_.size()) * sizeof(uint64_t);
		for(size_t i=0; i<n; i++)
		{
			const NodoPAG& nodo = nodos_[i];
			total = total + (sizeof(vector_key_t) + sizeof(uint32_t) * 2);
			total = total + nodo.vecinos.size() * (sizeof(uint64_t) + sizeof(float) * 2);
			total = total + nodo.codigos.size();
			total = total + candidatosPES_[i].size() * (sizeof(uint64_t) + sizeof(float));
		}
		if(conPRT_)
			total = total + n * (size_t)proy_.dimExtendida * sizeof(float);
		return total;
	}

	template <typename output_callback_at, typename progress_at = dummy_progress_t>
	serialization_result_t save_to_stream(output_callback_at&& output, progress_at&& progress = {}) const noexcept // guardar el indice en un archivo
	{
		serialization_result_t result;
		lectura_t lock(candado_);
		size_t n = cantidad_;

		uint64_t cabecera[TAMANO_CABECERA]; // cabecera con los datos de pag
		cabecera[0] = MAGIA_PAG; // marca para saber que el archivo es de pag
		cabecera[1] = n;
		cabecera[2] = config_.connectivity; // M
		cabecera[3] = config_.connectivity_base;
		cabecera[4] = 0;
		if(sellado_) // si el grafo estaba construido
			cabecera[4] = 1;
		cabecera[5] = 0;
		if(conPRT_) // si usa prt
			cabecera[5] = 1;
		cabecera[6] = (uint64_t)tipoMetrica_;
		cabecera[7] = dim_;
		cabecera[8] = (uint64_t)proy_.niveles; // L
		cabecera[9] = (uint64_t)proy_.dimExtendida;
		cabecera[10] = (uint64_t)proy_.dimSubespacio;
		cabecera[11] = (uint64_t)maxK_;
		cabecera[12] = (uint64_t)maxEntradas_;
		cabecera[13] = (uint64_t)efPedido_;
		cabecera[14] = tamanoUltimaEleccion_;
		cabecera[15] = semillas_.size();
		cabecera[16] = entradas_.size();
		cabecera[17] = (uint64_t)nivelesPedidos_;
		cabecera[18] = 0; // mejora C
		if(mejoraReparar_)
			cabecera[18] = cabecera[18] + 2;
		cabecera[19] = 0;
		memcpy(&cabecera[19], &margenPRT_, sizeof(float)); // margen B
		cabecera[20] = 0;
		memcpy(&cabecera[20], &sigmaPRT_, sizeof(float)); // error de prt
		cabecera[21] = reparados_;
		if(!escribir_(output, cabecera, sizeof(cabecera))) //se escribe  la cabecera
			return result.failed("Failed to serialize the header into stream");

		if(sellado_ && conPRT_) // guardo la permutacion y las direcciones de prt
		{
			vector<int32_t> permutacion(proy_.permutacion.begin(), proy_.permutacion.end());
			if(!escribir_(output, permutacion.data(), permutacion.size() * sizeof(int32_t)))
				return result.failed("Failed to serialize into stream");
			if(!escribir_(output, proy_.direcciones.data(), proy_.direcciones.size() * sizeof(float)))
				return result.failed("Failed to serialize into stream");
		}

		vector<uint64_t> lista; // guardo semillas y entradas
		for(size_t i=0; i<semillas_.size(); i++) lista.push_back((uint64_t)semillas_[i]);
		for(size_t i=0; i<entradas_.size(); i++) lista.push_back((uint64_t)entradas_[i]);
		if(!escribir_(output, lista.data(), lista.size() * sizeof(uint64_t)))
			return result.failed("Failed to serialize into stream");

		for(size_t i=0; i<n; i++) // guardo cada nodo
		{
			const NodoPAG& nodo = nodos_[i];
			vector_key_t clave = claves_[i];
			uint32_t grado = (uint32_t)nodo.vecinos.size(); // cuantas aristas tiene
			if(!escribir_(output, &clave, sizeof(clave)) || !escribir_(output, &grado, sizeof(grado)))
				return result.failed("Failed to serialize into stream");
			vector<uint64_t> vecinos(grado);
			for(uint32_t j=0; j<grado; j++) vecinos[j] = (uint64_t)nodo.vecinos[j]; // sus vecinos
			if(!escribir_(output, vecinos.data(), vecinos.size() * sizeof(uint64_t)))
				return result.failed("Failed to serialize into stream");
			if(!escribir_(output, nodo.codigos.data(), nodo.codigos.size())) // codigos de prt de sus aristas
				return result.failed("Failed to serialize into stream");
			if(!escribir_(output, nodo.termino1.data(), grado * sizeof(float)) || !escribir_(output, nodo.termino2.data(), grado * sizeof(float))) // termino1 y termino2 de sus aristas
				return result.failed("Failed to serialize into stream");
			uint32_t cuantosPES = (uint32_t)candidatosPES_[i].size(); // candidatos pes
			if(!escribir_(output, &cuantosPES, sizeof(cuantosPES)))
				return result.failed("Failed to serialize into stream");
			for(uint32_t j=0; j<cuantosPES; j++)
			{
				uint64_t id = (uint64_t)candidatosPES_[i][j].id;
				float distancia = candidatosPES_[i][j].distancia;
				if(!escribir_(output, &id, sizeof(id)) || !escribir_(output, &distancia, sizeof(distancia)))
					return result.failed("Failed to serialize into stream");
			}
			if(!progress(i + 1, n * 2))
				return result.failed("Terminated by user");
		}

		if(conPRT_) // guardo los vectores en float
		{
			for(size_t i=0; i<n; i++)
			{
				if(!escribir_(output, flotante_(i), (size_t)proy_.dimExtendida * sizeof(float)))
					return result.failed("Failed to serialize into stream");
				if(!progress(n + i + 1, n * 2))
					return result.failed("Terminated by user");
			}
		}
		return {};
	}

	template <typename input_callback_at, typename progress_at = dummy_progress_t>
	serialization_result_t load_from_stream(input_callback_at&& input, progress_at&& progress = {}) noexcept // cargar el indice desde un archivo
	{
		serialization_result_t result;
		index_limits_t viejos = limits_;
		reset();
		escritura_t lock(candado_);

		uint64_t cabecera[TAMANO_CABECERA];
		if(!leer_(input, cabecera, sizeof(cabecera))) // leo la cabecera
			return result.failed("Failed to pull the header from the stream");
		if(cabecera[0] != MAGIA_PAG) // reviso que sea un indice pag
			return result.failed("El archivo no contiene un indice PAG");

		config_.connectivity = (size_t)cabecera[2];
		config_.connectivity_base = (size_t)cabecera[3];
		error_t error = config_.validate();
		if(error)
			return result.failed(move(error));
		if(dim_ && dim_ != (size_t)cabecera[7])
			return result.failed("Las dimensiones del archivo PAG no coinciden");

		size_t n = (size_t)cabecera[1]; // cuantos vectores hay?
		conPRT_ = cabecera[5] != 0;
		tipoMetrica_ = (metric_kind_t)cabecera[6];
		dim_ = (size_t)cabecera[7];
		proy_.niveles = (int)cabecera[8]; // L
		proy_.dimExtendida = (int)cabecera[9];
		proy_.dimSubespacio = (int)cabecera[10];
		maxK_ = (int)cabecera[11];
		maxEntradas_ = (int)cabecera[12];
		efPedido_ = (int)cabecera[13];
		tamanoUltimaEleccion_ = (size_t)cabecera[14];
		nivelesPedidos_ = (int)cabecera[17];
		mejoraReparar_ = (cabecera[18] & 2u) != 0; // mejora C
		memcpy(&margenPRT_, &cabecera[19], sizeof(float)); // margen B
		memcpy(&sigmaPRT_, &cabecera[20], sizeof(float)); // error de prt
		reparados_ = (size_t)cabecera[21];
		bool estabaSellado = cabecera[4] != 0;

		try
		{
			limits_.members = n;
			limits_.threads_add = viejos.threads_add;
			if(limits_.threads_add < 1) limits_.threads_add = 1;
			limits_.threads_search = viejos.threads_search;
			if(limits_.threads_search < 1) limits_.threads_search = 1;
			capacidad_ = n;
			contextos_.resize(limits_.threads());
			asegurarMemoria_();

			if(estabaSellado && conPRT_) // leo las proyecciones de prt
			{
				vector<int32_t> permutacion((size_t)proy_.dimExtendida);
				if(!leer_(input, permutacion.data(), permutacion.size() * sizeof(int32_t)))
					return result.failed("Failed to pull the projections from the stream");
				proy_.permutacion.assign(permutacion.begin(), permutacion.end());
				proy_.direcciones.assign((size_t)proy_.niveles * pagbase::ANCHO_PROYECCION * proy_.dimSubespacio, 0.0f);
				if(!leer_(input, proy_.direcciones.data(), proy_.direcciones.size() * sizeof(float)))
					return result.failed("Failed to pull the projections from the stream");
			}

			vector<uint64_t> lista((size_t)(cabecera[15] + cabecera[16])); // leo semillas y entradas
			if(!leer_(input, lista.data(), lista.size() * sizeof(uint64_t)))
				return result.failed("Failed to pull the entry points from the stream");
			for(size_t i=0; i<(size_t)cabecera[15]; i++) semillas_.push_back((compressed_slot_t)lista[i]);
			for(size_t i=(size_t)cabecera[15]; i<lista.size(); i++) entradas_.push_back((compressed_slot_t)lista[i]);

			for(size_t i=0; i<n; i++) // leo cada nodo
			{
				NodoPAG& nodo = nodos_[i];
				uint32_t grado = 0;
				if(!leer_(input, &claves_[i], sizeof(vector_key_t)) || !leer_(input, &grado, sizeof(grado)))
					return result.failed("Failed to pull nodes from the stream");
				vector<uint64_t> vecinos(grado);
				if(!leer_(input, vecinos.data(), vecinos.size() * sizeof(uint64_t)))
					return result.failed("Failed to pull nodes from the stream");
				nodo.vecinos.resize(grado); // sus vecinos
				for(uint32_t j=0; j<grado; j++) nodo.vecinos[j] = (compressed_slot_t)vecinos[j];
				if(conPRT_) // sus codigos de prt
					nodo.codigos.resize((size_t)grado * proy_.niveles);
				else
					nodo.codigos.resize(0);
				if(!leer_(input, nodo.codigos.data(), nodo.codigos.size()))
					return result.failed("Failed to pull nodes from the stream");
				nodo.termino1.resize(grado); // los terminos por nodo
				nodo.termino2.resize(grado);
				if(!leer_(input, nodo.termino1.data(), grado * sizeof(float)) || !leer_(input, nodo.termino2.data(), grado * sizeof(float)))
					return result.failed("Failed to pull nodes from the stream");
				uint32_t cuantosPES = 0;
				if(!leer_(input, &cuantosPES, sizeof(cuantosPES)))
					return result.failed("Failed to pull nodes from the stream");
				for(uint32_t j=0; j<cuantosPES; j++) // candidatos pes
				{
					uint64_t id = 0;
					float distancia = 0.0f;
					if(!leer_(input, &id, sizeof(id)) || !leer_(input, &distancia, sizeof(distancia)))
						return result.failed("Failed to pull nodes from the stream");
					pagbase::CandidatoPES candidato = {(long long)id, distancia};
					candidatosPES_[i].push_back(candidato);
				}
				if(!progress(i + 1, n * 2))
					return result.failed("Terminated by user");
			}

			if(conPRT_) // leo los vectores
			{
				for(size_t i=0; i<n; i++)
				{
					float* destino = &vectores_[i * (size_t)proy_.dimExtendida];
					if(!leer_(input, destino, (size_t)proy_.dimExtendida * sizeof(float)))
						return result.failed("Failed to pull vectors from the stream");
					normas_[i] = pagbase::normaVector(destino, proy_.dimExtendida); // norma del vector
					mitadNormas_[i] = 0.5f * normas_[i] * normas_[i]; // mitad de la norma al cuadrado
					if(!progress(n + i + 1, n * 2))
						return result.failed("Terminated by user");
				}
			}

			for(size_t u=0; u<n; u++) // vuelvo a armar las aristas que llegan a cada nodo
				for(size_t j=0; j<nodos_[u].vecinos.size(); j++)
					entrantes_[(size_t)(nodos_[u].vecinos[j])].push_back((compressed_slot_t)u);
		}
		catch (...)
		{
			return result.failed("Out of memory");
		}

		cantidad_ = n;
		sellado_ = estabaSellado;
		return {};
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t save(const char* file_path, progress_at&& progress = {}) const noexcept // guardar en un archivo con su nombre
	{
		return save(output_file_t(file_path), forward<progress_at>(progress));
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t load(const char* file_path, progress_at&& progress = {}) noexcept // cargar desde un archivo con su nombre
	{
		return load(input_file_t(file_path), forward<progress_at>(progress));
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t save(output_file_t file, progress_at&& progress = {}) const noexcept // guardar en un archivo abierto
	{
		serialization_result_t io_result = file.open_if_not();
		if(!io_result)
			return io_result;
		serialization_result_t stream_result = save_to_stream(
			[&](void* buffer, size_t length)
			{
				io_result = file.write(buffer, length);
				return !!io_result;
			},
			forward<progress_at>(progress));
		if(!stream_result)
		{
			io_result.error.release();
			return stream_result;
		}
		return io_result;
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t load(input_file_t file, progress_at&& progress = {}) noexcept // cargar desde un archivo abierto
	{
		serialization_result_t io_result = file.open_if_not();
		if(!io_result)
			return io_result;
		serialization_result_t stream_result = load_from_stream(
			[&](void* buffer, size_t length)
			{
				io_result = file.read(buffer, length);
				return !!io_result;
			},
			forward<progress_at>(progress));
		if(!stream_result)
		{
			io_result.error.release();
			return stream_result;
		}
		return io_result;
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t load(memory_mapped_file_t file, size_t offset = 0, progress_at&& progress = {}) noexcept // cargar desde memoria
	{
		serialization_result_t io_result = file.open_if_not();
		if(!io_result)
			return io_result;
		return load_from_stream(
			[&](void* buffer, size_t length)
			{
				if(offset + length > file.size())
					return false;
				memcpy(buffer, file.data() + offset, length);
				offset = offset + length;
				return true;
			},
			forward<progress_at>(progress));
	}

	template <typename progress_at = dummy_progress_t>
	serialization_result_t view(memory_mapped_file_t file, size_t offset = 0, progress_at&& progress = {}) noexcept // ver el indice desde el archivo sin copiarlo
	{
		serialization_result_t io_result = file.open_if_not();
		if(!io_result)
			return io_result;
		serialization_result_t stream_result = load_from_stream(
			[&](void* buffer, size_t length)
			{
				if(offset + length > file.size())
					return false;
				memcpy(buffer, file.data() + offset, length);
				offset = offset + length;
				return true;
			},
			forward<progress_at>(progress));
		if(!stream_result)
			return stream_result;
		archivoVisto_ = move(file);
		return {};
	}

	template <typename values_at, typename metric_at, typename slot_transition_at = dummy_key_to_key_mapping_t, typename executor_at = dummy_executor_t, typename progress_at = dummy_progress_t, typename prefetch_at = dummy_prefetch_t>
	void compact(values_at&& values, metric_at&& metric, slot_transition_at&& slot_transition, executor_at&& executor = executor_at{}, progress_at&& progress = progress_at{}, prefetch_at&& prefetch = prefetch_at{}) noexcept // compactar, pag no mueve los vectores asi que cada uno queda en su lugar
	{
		(void)values;
		(void)metric;
		(void)executor;
		(void)prefetch;
		escritura_t lock(candado_);
		size_t n = cantidad_;
		for(size_t s=0; s<n; s++)
		{
			slot_transition(claves_[s], (compressed_slot_t)s, (compressed_slot_t)s);
			if(!progress(s + 1, n))
				return;
		}
	}

	template <typename allow_member_at = dummy_predicate_t, typename executor_at = dummy_executor_t, typename progress_at = dummy_progress_t>
	void isolate(allow_member_at&& allow_member, executor_at&& executor = executor_at{}, progress_at&& progress = progress_at{}) noexcept // quitar aristas a nodos que no se permiten
	{
		(void)executor;
		escritura_t lock(candado_);
		size_t n = cantidad_;
		for(size_t u=0; u<n; u++)
		{
			NodoPAG& nodo = nodos_[u];
			for(size_t j=nodo.vecinos.size(); j>0; j--) // recorro los vecinos de atras para adelante para poder borrar
			{
				size_t w = (size_t)nodo.vecinos[j - 1];
				if(!allow_member(ref_(w))) // si el vecino no se permite
					quitarArista_(u, j - 1); // le quito la arista
			}
			progress(u + 1, n);
		}
	}

private:
	static constexpr size_t TAMANO_CABECERA = 22; // cuantos datos tiene la cabecera
	static constexpr uint64_t MAGIA_PAG = 0x32474150ull; // marca de los archivos de pag

	byte_t* direccionClave_(size_t slot) const noexcept { return (byte_t*)&claves_[slot]; } // donde esta la clave de un vector
	member_cref_t ref_(size_t slot) const noexcept { return {direccionClave_(slot), slot}; } // referencia a un vector para usearch

	Contexto* contexto_(size_t hilo) const noexcept // memoria de un hilo
	{
		if(hilo < contextos_.size())
			return &contextos_[hilo];
		return nullptr;
	}

	int D_() const noexcept { return proy_.dimExtendida; } // D dimensiones extendidas
	float* flotante_(size_t id) noexcept { return &vectores_[id * (size_t)D_()]; } // vector en float de un id
	const float* flotante_(size_t id) const noexcept { return &vectores_[id * (size_t)D_()]; }

	template <typename output_callback_at>
	static bool escribir_(output_callback_at& output, const void* datos, size_t bytes) // escribe bytes en el archivo
	{
		return bytes == 0 || output((void*)datos, bytes);
	}

	template <typename input_callback_at>
	static bool leer_(input_callback_at& input, void* datos, size_t bytes) // lee bytes del archivo
	{
		return bytes == 0 || input(datos, bytes);
	}

	void copiarConfiguracion_(const index_pag_gt& otro) // copia la configuracion de pag de otro indice
	{
		conPRT_ = otro.conPRT_;
		tipoMetrica_ = otro.tipoMetrica_;
		dim_ = otro.dim_;
		aFloat_ = otro.aFloat_;
		nivelesPedidos_ = otro.nivelesPedidos_;
		maxK_ = otro.maxK_;
		maxEntradas_ = otro.maxEntradas_;
		margenPRT_ = otro.margenPRT_; // margen
		factorConjunto_ = otro.factorConjunto_; // tambien el factor de W
		mejoraReparar_ = otro.mejoraReparar_;
		proy_.niveles = otro.proy_.niveles;
		proy_.dimExtendida = otro.proy_.dimExtendida;
		proy_.dimSubespacio = otro.proy_.dimSubespacio;
	}

	void prepararDimensiones_() // calcula L y cuantas dimensiones van en cada nivel
	{
		if(!conPRT_) // sin prt no hay niveles
		{
			proy_.niveles = 0;
			proy_.dimExtendida = 0;
			proy_.dimSubespacio = 0;
			return;
		}
		int L = nivelesPedidos_; // L pedido por usearch
		if(L <= 0) // 0 es automatico
		{
			//L = ((int)dim_ / 8) / 8 * 8;
			L = ((int)dim_ / 3) / 8 * 8; // L = dim/3 en multiplos de 8, para 1536 sale 512, prt se equivoca menos
			//if(L > 128) L = 128;
			if(L < 8) L = 8; // minimo 8 niveles
		}
		else
		{
			L = (L + 7) / 8 * 8; // si lo piden se redondea a multiplo de 8
		}
		int dimRellenada = ((int)dim_ + 15) / 16 * 16; // dimensiones rellenadas a multiplo de 16
		proy_.niveles = L; // L
		proy_.dimExtendida = (dimRellenada + L - 1) / L * L; // D, dimensiones extendidas para que se puedan partir en L niveles
		proy_.dimSubespacio = proy_.dimExtendida / L; // dimensiones de cada nivel
	}

	void asegurarMemoria_() // reserva memoria para todos los vectores
	{
		if(claves_.size() < capacidad_) claves_.resize(capacidad_);
		if(nodos_.size() < capacidad_) nodos_.resize(capacidad_);
		if(entrantes_.size() < capacidad_) entrantes_.resize(capacidad_);
		if(candidatosPES_.size() < capacidad_) candidatosPES_.resize(capacidad_);
		if(normas_.size() < capacidad_) normas_.resize(capacidad_, 0.0f);
		if(mitadNormas_.size() < capacidad_) mitadNormas_.resize(capacidad_, 0.0f);
		size_t necesarios = 0;
		if(conPRT_)
			necesarios = capacidad_ * (size_t)D_(); // vectores en float solo si hay prt
		if(vectores_.size() < necesarios) vectores_.resize(necesarios, 0.0f);
	}

	void limpiar_() // deja el indice vacio de todo vacio
	{
		size_t n = cantidad_;
		for(size_t i=0; i<n && i<nodos_.size(); i++)
		{
			nodos_[i] = NodoPAG();
			entrantes_[i].clear();
			candidatosPES_[i].clear();
		}
		cantidad_ = 0;
		sellado_ = false; 
		semillas_.clear(); 
		entradas_.clear(); 
		proy_.permutacion.clear(); 
		proy_.direcciones.clear(); 
		tamanoUltimaEleccion_ = 0;
		sigmaPRT_ = 0.0f; 
		reparados_ = 0; 
	}

	size_t bytesNodo_(size_t i) const noexcept // bytes que usa un nodo
	{
		const NodoPAG& nodo = nodos_[i];
		size_t bytes = sizeof(vector_key_t) + sizeof(NodoPAG);
		bytes = bytes + nodo.vecinos.size() * (sizeof(compressed_slot_t) + sizeof(float) * 2); // vecinos y terminos de prt
		bytes = bytes + nodo.codigos.size(); // codigos de prt
		bytes = bytes + entrantes_[i].size() * sizeof(compressed_slot_t);
		bytes = bytes + (size_t)D_() * sizeof(float); // el vector en float
		return bytes;
	}

	void guardarFlotante_(size_t id, const byte_t* datos, Contexto& ctx) // guarda el vector en float para prt
	{
		if(!conPRT_) // sin prt no hace falta copiarlo
			return;
		if(ctx.auxiliar.size() < dim_) ctx.auxiliar.resize(dim_);
		if(ctx.temporal.size() < dim_) ctx.temporal.resize(dim_);
		const float* fuente = (const float*)datos; // el vector como llega
		if(aFloat_ && aFloat_(datos, dim_, (byte_t*)(ctx.auxiliar.data()))) // si no es float lo convierto
			fuente = ctx.auxiliar.data();
		for(size_t d=0; d<dim_; d++) ctx.temporal[d] = fuente[d]; // lo copio
		if(tipoMetrica_ == metric_kind_t::cos_k) // con coseno lo normalizo
			pagbase::normalizarVector(ctx.temporal.data(), (int)dim_);

		float* destino = flotante_(id); // donde se guarda?
		if(sellado_) // si el grafo ya esta hecho ya hay permutacion
		{
			pagbase::permutarVector(proy_, ctx.temporal.data(), (int)dim_, destino); // lo guardo permutado
		}
		else
		{
			for(int d=0; d<D_(); d++) // si no, lo guardo tal cual y relleno con ceros, se permuta al construir
			{
				if((size_t)d < dim_)
					destino[d] = ctx.temporal[d];
				else
					destino[d] = 0.0f;
			}
		}
		normas_[id] = pagbase::normaVector(destino, D_()); // norma del vector
		mitadNormas_[id] = 0.5f * normas_[id] * normas_[id]; // mitad de la norma al cuadrado
	}

	float prepararConsulta_(const byte_t* datos, Contexto& ctx) const // prepara la consulta: la paso a float, la permuto y armo su tabla de prt
	{
		if(ctx.auxiliar.size() < dim_) ctx.auxiliar.resize(dim_);
		if(ctx.temporal.size() < dim_) ctx.temporal.resize(dim_);
		const float* fuente = (const float*)datos; // la consulta como llega
		if(aFloat_ && aFloat_(datos, dim_, (byte_t*)(ctx.auxiliar.data()))) // si no es float la convierto
			fuente = ctx.auxiliar.data();
		for(size_t d=0; d<dim_; d++) ctx.temporal[d] = fuente[d];
		if(tipoMetrica_ == metric_kind_t::cos_k) // con coseno la normalizo
			pagbase::normalizarVector(ctx.temporal.data(), (int)dim_);
		ctx.consulta.resize((size_t)D_());
		pagbase::permutarVector(proy_, ctx.temporal.data(), (int)dim_, ctx.consulta.data()); // la permuto igual que los vectores
		pagbase::construirTabla(proy_, ctx.consulta.data(), ctx.tabla); // tabla de prt de la consulta
		return pagbase::productoPunto(ctx.consulta.data(), ctx.consulta.data(), D_()); 
	}

	float aEscala_(float d, float normaQ2) const noexcept // pasa la distancia de usearch a la distancia de pag
	{
		if(!conPRT_) return d; // sin prt se usa la misma
		if(tipoMetrica_ == metric_kind_t::l2sq_k) return 0.5f * (d - normaQ2);
		if(tipoMetrica_ == metric_kind_t::cos_k) return d - 0.5f; 
		return d - 1.0f; // producto interno
	}

	float ipDe_(float d, float normaQ2, size_t w) const noexcept // producto punto de la consulta con el nodo w, lo necesita prt
	{
		if(!conPRT_) return 0.0f;
		float norma = normas_[w]; 
		if(norma <= 0.0f) return 0.0f;
		if(tipoMetrica_ == metric_kind_t::l2sq_k) return 0.5f * (normaQ2 + norma * norma - d) / norma; 
		if(tipoMetrica_ == metric_kind_t::cos_k) return 1.0f - d; 
		return (1.0f - d) / norma; 
	}

	float mitadNormaPRT_(size_t w) const noexcept // la mitad de la norma que suma prt, con producto interno no va
	{
		if(tipoMetrica_ == metric_kind_t::ip_k)
			return 0.0f;
		return mitadNormas_[w];
	}

	void nuevaMarca_(Contexto& ctx) const // nueva marca para la busqueda, asi no limpio las visitas
	{
		if(ctx.marcas.size() < capacidad_) // si es la primera vez reservo las marcas
		{
			ctx.marcas.assign(capacidad_, 0u);
			ctx.marca = 0;
		}
		ctx.marca++; // siguiente marca
		if(ctx.marca == 0) // si dio la vuelta limpio todo
		{
			for(size_t i=0; i<ctx.marcas.size(); i++) ctx.marcas[i] = 0u;
			ctx.marca = 1;
		}
	}
	static bool visitado_(const Contexto& ctx, size_t id) noexcept { return ctx.marcas[id] == ctx.marca; } // si el nodo ya se visito en esta busqueda
	static void marcar_(Contexto& ctx, size_t id) noexcept { ctx.marcas[id] = ctx.marca; } // marco el nodo como visitado
	static void desmarcar_(Contexto& ctx, size_t id) noexcept { ctx.marcas[id] = 0u; } // quito la marca

	template <typename consulta_at, typename metric_at>
	pagbase::Candidato evaluar_(const consulta_at& consulta, size_t w, float normaQ2, metric_at&& metric, Contexto& ctx) const // calcula la distancia real de la consulta a w y arma su candidato
	{
		ctx.distancias++; // cuento la distancia
		float d = (float)metric(consulta, ref_(w)); // distancia real con la metrica de usearch
		pagbase::Candidato c;
		c.id = (long long)w; // id
		c.distanciaMetrica = d; // distancia real
		c.distancia = aEscala_(d, normaQ2); // distancia de pag
		c.ip = ipDe_(d, normaQ2, w); // q.w para prt
		c.porExpandir = true; // todavia no se expande
		return c;
	}

	template <typename metric_at>
	float distanciaReal_(size_t a, size_t b, metric_at&& metric, Contexto& ctx) const // distancia real entre dos vectores guardados
	{
		ctx.distancias++;
		return (float)metric(ref_(a), ref_(b));
	}

	float predecir_(size_t u, size_t j, const vector<float>& tabla, float ipCentro) const // prt, predice la distancia de la consulta al vecino j de u
	{
		if(!conPRT_) // sin prt todos pasan
			return -3.4e38f;
		const NodoPAG& nodo = nodos_[u];
		size_t w = (size_t)nodo.vecinos[j]; // el vecino
		return pagbase::predecirDistancia(tabla, &nodo.codigos[j * (size_t)proy_.niveles], proy_.niveles, nodo.termino1[j], nodo.termino2[j], ipCentro, mitadNormaPRT_(w)); // uso los codigos y terminos de la arista u->w
	}

	static void quitarDeLista_(vector<compressed_slot_t>& lista, size_t x) // quita x de una lista
	{
		for(size_t i=0; i<lista.size(); i++)
		{
			if((size_t)lista[i] == x)
			{
				lista[i] = lista.back(); // lo cambio por el ultimo
				lista.pop_back(); // y borro el ultimo
				return;
			}
		}
	}

	void agregarArista_(size_t u, size_t w) // agrega la arista u->w y guarda sus datos de prt
	{
		NodoPAG& nodo = nodos_[u];
		nodo.vecinos.push_back((compressed_slot_t)w); // agrego el vecino
		nodo.termino1.push_back(0.0f);
		nodo.termino2.push_back(0.0f); 
		if(conPRT_)
		{
			size_t pos = nodo.vecinos.size() - 1; // posicion de la arista
			nodo.codigos.resize(nodo.vecinos.size() * (size_t)proy_.niveles); // espacio para sus L codigos
			pagbase::codificarArista(proy_, flotante_(u), normas_[u], flotante_(w), &nodo.codigos[pos * (size_t)proy_.niveles], nodo.termino1[pos], nodo.termino2[pos]); // codifico la arista para prt
		}
		entrantes_[w].push_back((compressed_slot_t)u); // w recibe una arista de u
	}

	void quitarArista_(size_t u, size_t j) // quita la arista j de u
	{
		NodoPAG& nodo = nodos_[u];
		size_t w = (size_t)nodo.vecinos[j]; // el vecino
		quitarDeLista_(entrantes_[w], u); // w ya no recibe arista de u
		nodo.vecinos.erase(nodo.vecinos.begin() + j); 
		nodo.termino1.erase(nodo.termino1.begin() + j); 
		nodo.termino2.erase(nodo.termino2.begin() + j); 
		if(conPRT_)
		{
			size_t L = (size_t)proy_.niveles;
			nodo.codigos.erase(nodo.codigos.begin() + j * L, nodo.codigos.begin() + (j + 1) * L); // y sus L codigos
		}
	}

	void desconectar_(size_t s) // quita todas las aristas de s, se usa al actualizar un vector
	{
		NodoPAG& nodo = nodos_[s];
		for(size_t j=0; j<nodo.vecinos.size(); j++) // sus vecinos ya no reciben arista de s
			quitarDeLista_(entrantes_[(size_t)nodo.vecinos[j]], s);
		nodo = NodoPAG(); // nodo vacio
		vector<compressed_slot_t> origenes = entrantes_[s]; // los que apuntan a s
		for(size_t i=0; i<origenes.size(); i++) // a cada uno le quito la arista a s
		{
			size_t u = (size_t)origenes[i];
			NodoPAG& otro = nodos_[u];
			for(size_t j=0; j<otro.vecinos.size(); j++)
			{
				if((size_t)otro.vecinos[j] == s)
				{
					quitarArista_(u, j);
					break;
				}
			}
		}
		entrantes_[s].clear(); // nadie apunta a s
		candidatosPES_[s].clear(); // sin candidatos pes
	}

	void agregarCandidatoPES_(size_t u, size_t v, float distancia, Contexto& ctx) // pes, guarda v como candidato a arista extra de u
	{
		vector<pagbase::CandidatoPES>& lista = candidatosPES_[u]; // candidatos de u
		size_t pos = 0;
		while(pos < lista.size() && lista[pos].distancia < distancia) pos++; // busco su lugar por distancia
		pagbase::CandidatoPES nuevo = {(long long)v, distancia}; // armo el candidato
		lista.insert(lista.begin() + pos, nuevo); // lo inserto ordenado
		if((int)lista.size() > pagbase::MAX_CANDIDATOS_PES) lista.pop_back(); // si son muchos quito el peor
		ctx.tocados.push_back(u); // u se toco, despues se completa su pes
	}

	void borrarCandidatoPES_(size_t u, size_t v) // borra v de los candidatos pes de u porque ya es vecino
	{
		vector<pagbase::CandidatoPES>& lista = candidatosPES_[u];
		for(size_t i=0; i<lista.size(); i++)
		{
			if((size_t)lista[i].id == v)
			{
				lista.erase(lista.begin() + i);
				return;
			}
		}
	}

	template <typename metric_at>
	vector<pagbase::Par> robustPrune_(vector<pagbase::Par> candidatos, int limite, metric_at&& metric, Contexto& ctx) const // robustprune del algoritmo, elige vecinos que no se tapen entre si
	{
		if((int)candidatos.size() < limite) return candidatos; // si son pocos se quedan todos
		stable_sort(candidatos.begin(), candidatos.end(), pagbase::menorPar); // ordeno de menor a mayor distancia
		vector<pagbase::Par> elegidos; // vecinos elegidos
		for(size_t i=0; i<candidatos.size(); i++) // reviso cada candidato del mas cercano al mas lejano
		{
			const pagbase::Par& c = candidatos[i];
			if((int)elegidos.size() >= limite) break; // si ya tengo el limite paro
			bool sirve = true; // si sirve como vecino
			for(size_t s=0; s<elegidos.size(); s++) // lo comparo con los ya elegidos
			{
				if(distanciaReal_((size_t)elegidos[s].id, (size_t)c.id, metric, ctx) < c.distancia) // si un elegido esta mas cerca de c que el nodo, c sobra
				{
					sirve = false;
					break;
				}
			}
			if(sirve) elegidos.push_back(c); // si nadie lo tapa lo elijo
		}
		return elegidos;
	}

	template <typename metric_at>
	vector<pagbase::Par> busquedaInicial_(size_t v, size_t inicio, metric_at&& metric, Contexto& ctx) // busqueda al construir, haz greedy desde un punto de inicio
	{
		member_cref_t q = ref_(v); // el vector que se va a conectar
		float normaQ2 = 0.0f; // su norma al cuadrado
		if(conPRT_)
			normaQ2 = normas_[v] * normas_[v];
		int capacidad = efConstruccion_; // capacidad del haz, ef de construccion
		if(conPRT_) pagbase::construirTabla(proy_, flotante_(v), ctx.tabla); // tabla de prt del vector
		nuevaMarca_(ctx); // nueva busqueda
		marcar_(ctx, v); // el mismo no se cuenta

		vector<pagbase::Candidato> W(capacidad + 1); // W del haz
		int tamW = 0;
		if(inicio != v) // empiezo desde el punto de inicio
		{
			W[0] = evaluar_(q, inicio, normaQ2, metric, ctx); // distancia real al inicio
			marcar_(ctx, inicio);
			tamW = 1;
		}

		while(true) // expando hasta que no quede nadie
		{
			int k = pagbase::primeroPorExpandir(W, tamW); // el mas cercano sin expandir
			if(k < 0) break; // ya no hay
			W[k].porExpandir = false; // ya se expande
			ctx.expandidos++; // cuento expandidos
			size_t u = (size_t)W[k].id; // nodo u que se expande
			float distanciaU = W[k].distancia; // su distancia
			float distanciaMetricaU = W[k].distanciaMetrica; // su distancia real
			float ipU = W[k].ip; // q.w para prt
			const NodoPAG& nodoU = nodos_[u];
			bool sinTestigo = true; // si ningun vecino de u esta mas cerca, u no tiene testigo y es candidato pes

			if(tamW < capacidad) // si W no esta lleno no uso prt, calculo todas las distancias
			{
				for(size_t j=0; j<nodoU.vecinos.size(); j++) // cada vecino de u
				{
					size_t w = (size_t)nodoU.vecinos[j];
					if(visitado_(ctx, w)) continue; // si ya se vio lo salto
					marcar_(ctx, w);
					pagbase::Candidato c = evaluar_(q, w, normaQ2, metric, ctx); // distancia real
					if(c.distancia < distanciaU) sinTestigo = false; // tiene testigo
					if(tamW == capacidad && c.distancia >= W[capacidad - 1].distancia) continue; // si W esta lleno y es peor que todos no entra
					if(tamW == capacidad) pagbase::insertarEnListaLlena(W, capacidad, c); // entra y sale el peor
					else pagbase::insertarCreciendo(W, tamW, c); // entra y W crece
				}
			}
			else
			{
				float peor = W[capacidad - 1].distancia; // con W lleno uso prt, peor distancia de W
				vector<size_t> pasaron;
				for(size_t j=0; j<nodoU.vecinos.size(); j++) // cada vecino de u
				{
					float prediccion = predecir_(u, j, ctx.tabla, ipU); // distancia predicha
					if(prediccion <= peor) // si la prediccion no es peor que el peor de W pasa
					{
						pasaron.push_back((size_t)nodoU.vecinos[j]);
						if(prediccion <= distanciaU) sinTestigo = false; // tiene testigo
					}
				}
				for(size_t i=0; i<pasaron.size(); i++) // solo los que pasaron se calculan con la distancia real
				{
					size_t w = pasaron[i];
					if(visitado_(ctx, w)) continue;
					marcar_(ctx, w);
					pagbase::Candidato c = evaluar_(q, w, normaQ2, metric, ctx); // distancia real
					if(c.distancia >= W[capacidad - 1].distancia) continue; // si es peor que el peor de W no entra
					pagbase::insertarEnListaLlena(W, capacidad, c); // entra a W
				}
			}

			if(sinTestigo) agregarCandidatoPES_(u, v, distanciaMetricaU, ctx); // u sin testigo, v puede ser arista extra de u
		}

		vector<pagbase::Par> resultado; // devuelvo los candidatos con su distancia real
		for(int i=0; i<tamW; i++)
		{
			pagbase::Par p = {W[i].distanciaMetrica, W[i].id};
			resultado.push_back(p);
		}
		return resultado;
	}

	template <typename metric_at>
	vector<pagbase::Par> busquedaTFB_(size_t v, metric_at&& metric, Contexto& ctx) // busqueda tfb al construir, desde las semillas con RF y RT
	{
		vector<pagbase::Par> resultado;
		int b = (int)semillas_.size(); // b, tantas como semillas
		if(b == 0) return resultado;
		int rondasMaximas = efConstruccion_ / b; // rondas = ef de construccion / b
		if(rondasMaximas < 1)
			rondasMaximas = 1;

		member_cref_t q = ref_(v); // el vector que se va a conectar
		float normaQ2 = 0.0f;
		if(conPRT_)
			normaQ2 = normas_[v] * normas_[v];
		if(conPRT_) pagbase::construirTabla(proy_, flotante_(v), ctx.tabla); // tabla de prt del vector
		nuevaMarca_(ctx); // nueva busqueda
		marcar_(ctx, v);

		vector<pagbase::Candidato> W(b + 1); // W del algoritmo
		int tamW = 0;
		for(int i=0; i<b; i++) // W empieza con las semillas
		{
			size_t s = (size_t)semillas_[i];
			if(visitado_(ctx, s)) continue;
			marcar_(ctx, s);
			W[tamW] = evaluar_(q, s, normaQ2, metric, ctx); // distancia real a la semilla
			tamW++;
		}
		stable_sort(W.begin(), W.begin() + tamW, pagbase::menorCandidato); // ordeno W

		pagbase::Anillo RF, RT; // anillos RF y RT
		pagbase::iniciarAnillo(RF, b);
		pagbase::iniciarAnillo(RT, b);

		for(int ronda=0; ronda<rondasMaximas; ronda++) // cada ronda
		{
			if(tamW < 1) break; // si W quedo vacio termino

			while(true) // expando W hasta que no quede nadie
			{
				int k = pagbase::primeroPorExpandir(W, tamW); // el mas cercano sin expandir
				if(k < 0) break;
				W[k].porExpandir = false; // ya se expande
				ctx.expandidos++;
				size_t u = (size_t)W[k].id; // nodo u
				float distanciaU = W[k].distancia; // su distancia
				float distanciaMetricaU = W[k].distanciaMetrica; // su distancia real
				float ipU = W[k].ip; // q.w para prt
				const NodoPAG& nodoU = nodos_[u];

				float peor = 3.4e38f; // si W no esta lleno pasa todo
				if(tamW >= b)
					peor = W[tamW - 1].distancia; // si esta lleno el umbral es el peor de W
				bool sinTestigo = true; // para pes
				vector<size_t> pasaron;
				for(size_t j=0; j<nodoU.vecinos.size(); j++) // prt a cada vecino de u
				{
					float prediccion = predecir_(u, j, ctx.tabla, ipU); // distancia predicha
					if(prediccion <= peor) // pasa si no es peor que el umbral
					{
						pasaron.push_back((size_t)nodoU.vecinos[j]);
						if(prediccion <= distanciaU) sinTestigo = false; // tiene testigo
					}
				}
				if(sinTestigo) agregarCandidatoPES_(u, v, distanciaMetricaU, ctx); // u sin testigo, v es candidato pes de u

				for(size_t i=0; i<pasaron.size(); i++) // distancia real solo a los que pasaron
				{
					size_t w = pasaron[i];
					if(visitado_(ctx, w)) continue;
					marcar_(ctx, w);
					pagbase::Candidato c = evaluar_(q, w, normaQ2, metric, ctx); // distancia real

					if(tamW == b && c.distancia >= W[tamW - 1].distancia) // si W esta lleno y es peor, prt se equivoco: va a RF
					{
						pagbase::agregarAnillo(RF, c);
						continue;
					}
					if(tamW == b) // si entra a W sale el peor
					{
						pagbase::Candidato peorW = W[tamW - 1];
						if(peorW.porExpandir) // si el peor no se expandio va a RT
						{
							pagbase::agregarAnillo(RT, peorW);
						}
						else
						{
							pagbase::Par p = {peorW.distanciaMetrica, peorW.id}; // si ya se expandio se guarda como candidato
							resultado.push_back(p);
						}
					}
					pagbase::insertarEnConjunto(W, tamW, b, c); // entra a W
				}
			}

			for(int i=0; i<tamW; i++) // guardo lo de W como candidatos
			{
				pagbase::Par p = {W[i].distanciaMetrica, W[i].id};
				resultado.push_back(p);
			}
			pagbase::rellenarConjuntoTrabajo(W, tamW, b, RF, RT); // relleno W con RF y RT para la siguiente ronda
		}

		for(int i=0; i<tamW; i++) // lo que queda en W
		{
			pagbase::Par p = {W[i].distanciaMetrica, W[i].id};
			resultado.push_back(p);
		}
		return resultado;
	}

	template <typename metric_at>
	void conectar_(size_t v, vector<pagbase::Par>& todos, metric_at&& metric, Contexto& ctx) // conecta v en el grafo con robustprune y aristas de vuelta
	{
		vector<pagbase::Par> candidatos;
		for(size_t i=0; i<todos.size(); i++) // quito al mismo v
		{
			if((size_t)todos[i].id != v) candidatos.push_back(todos[i]);
		}
		vector<pagbase::Par> elegidos = robustPrune_(candidatos, M_, metric, ctx); // elijo hasta M vecinos con robustprune

		vector<size_t> vecinosV;
		for(int i=(int)elegidos.size() - 1; i>=0; i--) vecinosV.push_back((size_t)elegidos[i].id); // vecinos de v, del mas lejano al mas cercano
		for(size_t i=0; i<vecinosV.size(); i++) agregarArista_(v, vecinosV[i]); // aristas v->vecino

		for(size_t i=0; i<vecinosV.size(); i++) // aristas de vuelta, cada vecino tambien apunta a v
		{
			size_t vecino = vecinosV[i];
			NodoPAG& nodo = nodos_[vecino];
			int grado = (int)nodo.vecinos.size();

			if(grado < gradoMaximo_) // si el vecino tiene espacio
			{
				agregarArista_(vecino, v);
				borrarCandidatoPES_(vecino, v); 
				continue;
			}

			vector<pagbase::Par> opciones; // si el vecino esta lleno: robustprune entre v y sus vecinos actuales
			pagbase::Par nuevo = {distanciaReal_(v, vecino, metric, ctx), (long long)v}; // v como opcion
			opciones.push_back(nuevo);
			for(int j=0; j<grado; j++)
			{
				size_t x = (size_t)nodo.vecinos[j];
				pagbase::Par p = {distanciaReal_(x, vecino, metric, ctx), (long long)x}; // sus vecinos actuales como opcion
				opciones.push_back(p);
			}
			vector<pagbase::Par> retenidos = robustPrune_(opciones, gradoMaximo_, metric, ctx); // me quedo con 2M

			bool quedaV = false; // si v quedo elegido
			for(size_t r=0; r<retenidos.size(); r++)
			{
				if((size_t)retenidos[r].id == v) quedaV = true;
			}

			for(int j=grado - 1; j>=0; j--) // quito los vecinos que no quedaron
			{
				size_t x = (size_t)nodo.vecinos[j];
				bool sigue = false;
				for(size_t r=0; r<retenidos.size(); r++)
				{
					if((size_t)retenidos[r].id == x)
					{
						sigue = true;
						break;
					}
				}
				if(!sigue) quitarArista_(vecino, (size_t)j); // ya no es vecino
			}

			if(quedaV) // si v quedo lo agrego
			{
				agregarArista_(vecino, v);
				borrarCandidatoPES_(vecino, v);
			}
		}
	}

	template <typename metric_at>
	void completarPES_(size_t u, metric_at&& metric, Contexto& ctx) // pes, completa aristas extra de u con sus candidatos
	{
		NodoPAG& nodo = nodos_[u];
		vector<pagbase::CandidatoPES> lista = candidatosPES_[u]; // candidatos de u
		candidatosPES_[u].clear(); // se vacian
		if(lista.empty() || (int)nodo.vecinos.size() >= gradoMaximo_) return; // si no hay o u ya esta lleno no hago nada

		for(size_t c=0; c<lista.size(); c++) // cada candidato
		{
			size_t v = (size_t)lista[c].id; // candidato v
			if(v == u) continue; // el mismo no
			bool existe = false;
			for(size_t x=0; x<nodo.vecinos.size(); x++) // veo si ya es vecino
			{
				if((size_t)nodo.vecinos[x] == v)
				{
					existe = true;
					break;
				}
			}

			if(!existe) // si no es vecino
			{
				float distanciaUV = distanciaReal_(u, v, metric, ctx); 
				bool cubierta = false;
				for(size_t i=0; i<nodo.vecinos.size() && !cubierta; i++) // busco un vecino l de u que ya lleve a v por un camino mas corto
				{
					size_t l = (size_t)nodo.vecinos[i];
					if(distanciaReal_(v, l, metric, ctx) <= distanciaUV && distanciaReal_(u, l, metric, ctx) <= distanciaUV) // l esta mas cerca de u y de v
					{
						const NodoPAG& nodoL = nodos_[l];
						for(size_t x=0; x<nodoL.vecinos.size(); x++)
						{
							if((size_t)nodoL.vecinos[x] == v) // y l apunta a v, entonces la arista esta cubierta
							{
								cubierta = true;
								break;
							}
						}
					}
				}
				if(!cubierta) agregarArista_(u, v); // si nadie la cubre agrego u->v
			}
			if((int)nodo.vecinos.size() >= gradoMaximo_) break; // si se lleno paro
		}

		for(size_t c=0; c<lista.size(); c++) // relleno hasta un multiplo de 16 con los candidatos que quedan
		{
			int grado = (int)nodo.vecinos.size();
			if(grado % 16 == 0 || grado >= gradoMaximo_) break; // si ya es multiplo de 16 o esta lleno paro
			size_t v = (size_t)lista[c].id;
			if(v == u) continue;
			bool existe = false;
			for(size_t x=0; x<nodo.vecinos.size(); x++)
			{
				if((size_t)nodo.vecinos[x] == v)
				{
					existe = true;
					break;
				}
			}
			if(!existe) agregarArista_(u, v); // arista extra
		}
	}

	void calcularCentro_(vector<float>& centro) const // centro de todos los datos, el promedio
	{
		size_t n = cantidad_;
		int D = D_();
		vector<double> suma((size_t)D, 0.0); // suma por dimension
		for(size_t i=0; i<n; i++)
		{
			const float* x = flotante_(i);
			for(int d=0; d<D; d++) suma[d] = suma[d] + x[d]; // sumo cada vector
		}
		centro.assign((size_t)D, 0.0f);
		for(int d=0; d<D; d++) centro[d] = (float)(suma[d] / (double)n); // promedio
		if(tipoMetrica_ == metric_kind_t::cos_k) // con coseno lo normalizo
			pagbase::normalizarVector(centro.data(), D);
	}

	vector<compressed_slot_t> masCercanosAlCentro_(const vector<float>& centro, size_t cuantos) const // los vectores mas cercanos al centro, para semillas
	{
		size_t n = cantidad_;
		vector<pagbase::Par> porCercania(n); // distancia de cada vector al centro
		for(size_t i=0; i<n; i++)
		{
			pagbase::Par p = {pagbase::distanciaL2(flotante_(i), centro.data(), D_()), (long long)i}; // distancia l2 al centro
			porCercania[i] = p;
		}
		stable_sort(porCercania.begin(), porCercania.end(), pagbase::menorPar); // ordeno por cercania
		vector<compressed_slot_t> elegidos;
		for(size_t i=0; i<cuantos && i<n; i++) elegidos.push_back((compressed_slot_t)((size_t)porCercania[i].id)); // me quedo con los primeros
		sort(elegidos.begin(), elegidos.end()); // ordenados por id
		return elegidos;
	}

	template <typename metric_at>
	void calibrarPRT_(metric_at&& metric, Contexto& ctx) // mejora B, mide cuanto se equivoca prt para usarlo como margen
	{
		sigmaPRT_ = 0.0f; // error en 0
		size_t n = cantidad_;
		if(!conPRT_ || n < 2) return; // sin prt no hay nada que medir
		mt19937 generador(pagbase::SEMILLA_PROYECCIONES + 1); // semilla fija
		double suma = 0.0;
		size_t cuenta = 0;
		size_t muestras = 200; // 200 nodos de prueba
		if(n < muestras)
			muestras = n;
		for(size_t s=0; s<muestras; s++) // cada nodo de prueba hace de consulta
		{
			size_t q = (size_t)(generador() % n); // nodo al azar
			float normaQ = normas_[q]; // su norma
			if(normaQ <= 0.0f) continue;
			float normaQ2 = normaQ * normaQ;
			pagbase::construirTabla(proy_, flotante_(q), ctx.tabla); // tabla de prt del nodo
			const NodoPAG& nodoQ = nodos_[q];
			for(size_t a=0; a<nodoQ.vecinos.size(); a++) // vecinos del nodo
			{
				size_t u = (size_t)nodoQ.vecinos[a];
				float ipU = ipDe_(distanciaReal_(q, u, metric, ctx), normaQ2, u); // q.u real
				const NodoPAG& nodoU = nodos_[u];
				for(size_t j=0; j<nodoU.vecinos.size(); j++) // los vecinos de u, como si se expandiera u
				{
					size_t w = (size_t)nodoU.vecinos[j];
					if(w == q) continue;
					float real = aEscala_(distanciaReal_(q, w, metric, ctx), normaQ2); // distancia real en escala de pag
					float error = (predecir_(u, j, ctx.tabla, ipU) - real) / normaQ; // error de prt dividido entre la norma
					suma = suma + (double)error * error; // sumo el error al cuadrado
					cuenta++;
				}
			}
		}
		if(cuenta > 0) sigmaPRT_ = (float)sqrt(suma / (double)cuenta); 
	}

	static vector<size_t> sinRepetidos_(vector<size_t> lista) // ordena y quita repetidos
	{
		sort(lista.begin(), lista.end());
		vector<size_t> resultado;
		for(size_t i=0; i<lista.size(); i++)
		{
			if(i == 0 || lista[i] != lista[i - 1])
				resultado.push_back(lista[i]);
		}
		return resultado;
	}

	void recorrer_(vector<char>& alcanzado, vector<size_t>& pila) const // recorre el grafo desde lo que esta en la pila, marca lo alcanzado
	{
		while(!pila.empty())
		{
			size_t u = pila.back(); // saco un nodo
			pila.pop_back();
			const NodoPAG& nodo = nodos_[u];
			for(size_t j=0; j<nodo.vecinos.size(); j++) // sus vecinos
			{
				size_t w = (size_t)nodo.vecinos[j];
				if(w < alcanzado.size() && !alcanzado[w]) // si no se alcanzo
				{
					alcanzado[w] = 1; // lo marco
					pila.push_back(w); // y lo meto a la pila
				}
			}
		}
	}

	template <typename metric_at>
	size_t repararConectividad_(metric_at&& metric, Contexto& ctx) // mejora C, conecta los nodos a los que no se llega desde las entradas
	{
		size_t n = cantidad_;
		if(n == 0) return 0;
		vector<char> alcanzado(n, 0); // nodos a los que se llega
		vector<size_t> pila;
		for(size_t i=0; i<entradas_.size(); i++) // empiezo desde las entradas
		{
			size_t s = (size_t)entradas_[i];
			if(s < n && !alcanzado[s])
			{
				alcanzado[s] = 1;
				pila.push_back(s);
			}
		}
		for(size_t i=0; i<semillas_.size(); i++) // y desde las semillas
		{
			size_t s = (size_t)semillas_[i];
			if(s < n && !alcanzado[s])
			{
				alcanzado[s] = 1;
				pila.push_back(s);
			}
		}
		recorrer_(alcanzado, pila); // recorro el grafo

		size_t reparados = 0; // cuantos repare
		for(size_t v=0; v<n; v++) // reviso cada nodo
		{
			if(alcanzado[v]) continue; // si se llega no hago nada
			ctx.tocados.clear();
			vector<pagbase::Par> candidatos = busquedaTFB_(v, metric, ctx); // busco sus vecinos como si lo insertara
			stable_sort(candidatos.begin(), candidatos.end(), pagbase::menorPar); // ordeno por distancia
			long long elegido = -1; // nodo alcanzado que le va a apuntar
			for(size_t i=0; i<candidatos.size(); i++)
			{
				size_t u = (size_t)candidatos[i].id; // candidato
				if(u == v || !alcanzado[u]) continue; // tiene que ser alcanzado
				if(elegido < 0) elegido = (long long)u; // el primero que sirve
				if((int)nodos_[u].vecinos.size() < gradoMaximo_) // mejor si tiene espacio
				{
					elegido = (long long)u;
					break;
				}
			}
			for(size_t s=0; s<n && elegido<0; s++) // si no encontre ninguno uso cualquiera alcanzado
			{
				if(alcanzado[s] && s != v) elegido = (long long)s;
			}
			if(elegido >= 0) agregarArista_((size_t)elegido, v); // arista del alcanzado a v, ya se llega a v

			vector<size_t> tocados = sinRepetidos_(ctx.tocados); // nodos tocados
			for(size_t i=0; i<tocados.size(); i++) completarPES_(tocados[i], metric, ctx); // completo su pes
			ctx.tocados.clear();

			alcanzado[v] = 1; // v ya se alcanza
			pila.push_back(v);
			for(size_t i=0; i<tocados.size(); i++)
			{
				if(alcanzado[tocados[i]]) pila.push_back(tocados[i]);
			}
			recorrer_(alcanzado, pila); // sigo recorriendo desde v
			reparados++; // uno mas reparado
		}
		return reparados;
	}

	void elegirEntradas_(const vector<float>& centro) // elige las entradas de la busqueda, repartidas alrededor del centro
	{
		size_t n = cantidad_;
		entradas_.clear(); // empiezo sin entradas
		if(n == 0) return;
		if(!conPRT_) // sin prt uso las primeras
		{
			for(size_t i=0; (int)entradas_.size()<maxEntradas_; i++) entradas_.push_back((compressed_slot_t)(i % n));
			return;
		}

		int D = D_();
		vector<pagbase::Par> porCercania(n); // distancia de cada vector al centro
		for(size_t i=0; i<n; i++)
		{
			pagbase::Par p = {pagbase::distanciaL2(flotante_(i), centro.data(), D), (long long)i};
			porCercania[i] = p;
		}
		stable_sort(porCercania.begin(), porCercania.end(), pagbase::menorPar); // ordeno por cercania al centro

		vector<size_t> reserva; // las que no quedan separadas, por si faltan
		vector<vector<float>> direccionesElegidas; // direcciones ya usadas
		vector<float> direccion((size_t)D);

		for(size_t k=0; k<n; k++) // de la mas cercana al centro a la mas lejana
		{
			size_t id = (size_t)porCercania[k].id;
			const float* x = flotante_(id);
			for(int d=0; d<D; d++) direccion[d] = x[d] - centro[d]; // direccion desde el centro
			float norma = pagbase::normaVector(direccion.data(), D); // su largo
			if(norma < 1e-8f) continue; // si esta en el centro no tiene direccion
			for(int d=0; d<D; d++) direccion[d] = direccion[d] / norma; // la dejo con norma 1

			bool separado = true; // si apunta a un lado distinto que las ya elegidas
			for(size_t e=0; e<direccionesElegidas.size(); e++)
			{
				if(pagbase::productoPunto(direccionesElegidas[e].data(), direccion.data(), D) >= 0.5f) // si se parece mucho a una elegida no esta separada
				{
					separado = false;
					break;
				}
			}

			if(separado)
			{
				entradas_.push_back((compressed_slot_t)id); // es entrada
				if((int)entradas_.size() >= maxEntradas_) break; // si ya tengo todas paro
				direccionesElegidas.push_back(direccion); // guardo su direccion
			}
			else if((int)reserva.size() < maxEntradas_)
			{
				reserva.push_back(id); 
			}
		}

		for(size_t i=0; (int)entradas_.size()<maxEntradas_ && i<reserva.size(); i++) // si faltan uso la reserva
			entradas_.push_back((compressed_slot_t)reserva[i]);
		size_t repetir = 0;
		while((int)entradas_.size() < maxEntradas_) // si aun faltan repito
		{
			if(entradas_.empty())
				entradas_.push_back((compressed_slot_t)(0u));
			else
				entradas_.push_back(entradas_[repetir % entradas_.size()]);
			repetir++;
		}
	}

	void normalizarEf_() // calcula M, el grado maximo y el ef de construccion
	{
		M_ = (int)config_.connectivity; // M
		gradoMaximo_ = (int)config_.connectivity_base; // grado maximo
		if(config_.connectivity_base < config_.connectivity) // minimo M
			gradoMaximo_ = (int)config_.connectivity;
		int ef = (int)default_expansion_add(); // ef de construccion de usearch
		if(efPedido_ > 0)
			ef = efPedido_; // el que pidio usearch
		if(ef <= 2 * M_) ef = 2 * M_; // minimo 2M
		if(ef <= pagbase::MAX_ANCHO_HAZ) // el haz es como mucho 100
		{
			anchoHazObjetivo_ = ef; // ancho del haz
		}
		else
		{
			ef = ((ef + pagbase::MAX_ANCHO_HAZ - 1) / pagbase::MAX_ANCHO_HAZ) * pagbase::MAX_ANCHO_HAZ; // si es mas grande se redondea a multiplo de 100
			anchoHazObjetivo_ = pagbase::MAX_ANCHO_HAZ; // haz de 100
		}
		efConstruccion_ = ef; // ef de construccion
	}

	template <typename metric_at>
	void reelegirPuntos_(metric_at&& metric, Contexto& ctx) // vuelve a elegir semillas y entradas cuando el indice crecio mucho
	{
		size_t n = cantidad_;
		size_t anchoHaz = (size_t)anchoHazObjetivo_; // ancho del haz
		if(n < anchoHaz)
			anchoHaz = n;
		if(conPRT_)
		{
			vector<float> centro;
			calcularCentro_(centro); // centro de los datos
			semillas_ = masCercanosAlCentro_(centro, anchoHaz); // semillas cerca del centro
			elegirEntradas_(centro); // entradas
			calibrarPRT_(metric, ctx); // error de prt
		}
		else
		{
			semillas_.clear();
			for(size_t i=0; i<anchoHaz; i++) semillas_.push_back((compressed_slot_t)i); // sin prt las primeras
			vector<float> vacio;
			elegirEntradas_(vacio);
		}
		if(mejoraReparar_) reparados_ = reparados_ + repararConectividad_(metric, ctx); // mejora C
		tamanoUltimaEleccion_ = n; // cuantos habia al elegir
	}

	template <typename metric_at>
	void sellar_(metric_at&& metric, Contexto& ctx) // construye el grafo de pag con todos los vectores, se llama en la primera busqueda
	{
		size_t n = cantidad_;
		if(n == 0) return; // sin vectores no hay grafo
		normalizarEf_(); // M y ef
		size_t anchoHaz = (size_t)anchoHazObjetivo_; // ancho del haz
		if(n < anchoHaz)
			anchoHaz = n;

		if(conPRT_)
		{
			int D = D_(); // D
			vector<double> sumaCentro(dim_, 0.0), sumaEnergia(dim_, 0.0); // suma y energia de cada dimension
			for(size_t i=0; i<n; i++) // recorro todos los vectores
			{
				const float* x = flotante_(i);
				for(size_t d=0; d<dim_; d++)
				{
					sumaCentro[d] = sumaCentro[d] + x[d]; // para el centro
					sumaEnergia[d] = sumaEnergia[d] + (double)x[d] * x[d]; // para la energia
				}
			}
			vector<float> centro((size_t)D, 0.0f), energia((size_t)D, 0.0f); // centro y energia promedio
			for(size_t d=0; d<dim_; d++)
			{
				centro[d] = (float)(sumaCentro[d] / (double)n);
				energia[d] = (float)(sumaEnergia[d] / (double)n);
			}
			if(tipoMetrica_ == metric_kind_t::cos_k) // con coseno normalizo el centro
				pagbase::normalizarVector(centro.data(), (int)dim_);
			semillas_ = masCercanosAlCentro_(centro, anchoHaz); // semillas cerca del centro

			vector<int> dimsUtiles;
			pagbase::construirPermutacionBalanceada(energia, D, proy_.niveles, proy_.permutacion, dimsUtiles); // prt: reparto las dimensiones en L niveles con energia parecida
			pagbase::construirDirecciones(proy_, dimsUtiles, pagbase::SEMILLA_PROYECCIONES); // prt: creo las 8 direcciones de cada nivel

			vector<float> copia(dim_); // permuto todos los vectores
			for(size_t i=0; i<n; i++)
			{
				float* x = flotante_(i);
				for(size_t d=0; d<dim_; d++) copia[d] = x[d]; // copia del vector
				pagbase::permutarVector(proy_, copia.data(), (int)dim_, x); // lo guardo permutado
			}
		}
		else
		{
			semillas_.clear(); // sin prt las semillas son las primeras
			for(size_t i=0; i<anchoHaz; i++) semillas_.push_back((compressed_slot_t)i);
		}

		vector<bool> esSemilla(n, false); // orden de insercion: primero las semillas
		vector<size_t> orden;
		for(size_t i=0; i<semillas_.size(); i++)
		{
			size_t s = (size_t)semillas_[i];
			esSemilla[s] = true;
			orden.push_back(s);
		}
		for(size_t i=0; i<n; i++) // despues los demas
		{
			if(!esSemilla[i]) orden.push_back(i);
		}

		for(size_t idx=1; idx<n; idx++) // inserto uno por uno
		{
			size_t v = orden[idx]; // vector que se conecta
			ctx.tocados.clear(); // nodos tocados
			vector<pagbase::Par> candidatos;
			if(idx < anchoHaz) candidatos = busquedaInicial_(v, orden[0], metric, ctx); // los primeros con la busqueda inicial
			else candidatos = busquedaTFB_(v, metric, ctx); // los demas con tfb desde las semillas
			conectar_(v, candidatos, metric, ctx); // robustprune y aristas de vuelta
		}
		ctx.tocados.clear();

		for(size_t u=0; u<n; u++) completarPES_(u, metric, ctx); // pes en todos los nodos

		if(conPRT_)
		{
			vector<float> centro; // centro
			calcularCentro_(centro);
			elegirEntradas_(centro); // entradas de la busqueda
			calibrarPRT_(metric, ctx); // mejora B, error de prt
		}
		else
		{
			vector<float> vacio;
			elegirEntradas_(vacio); // sin prt
		}
		if(mejoraReparar_) reparados_ = reparados_ + repararConectividad_(metric, ctx); // mejora C
		tamanoUltimaEleccion_ = n; // cuantos habia
		sellado_ = true; // el grafo ya esta construido
	}

	template <typename metric_at>
	void insertarEnLinea_(size_t v, metric_at&& metric, Contexto& ctx) // inserta un vector cuando el grafo ya existe
	{
		normalizarEf_(); // M y ef
		ctx.tocados.clear();
		vector<pagbase::Par> candidatos = busquedaTFB_(v, metric, ctx); // busco sus vecinos con tfb
		conectar_(v, candidatos, metric, ctx); // lo conecto

		vector<size_t> tocados = sinRepetidos_(ctx.tocados); // nodos tocados
		for(size_t i=0; i<tocados.size(); i++) completarPES_(tocados[i], metric, ctx); // completo su pes
		ctx.tocados.clear();

		if(cantidad_ >= 2 * tamanoUltimaEleccion_) reelegirPuntos_(metric, ctx); // si el indice crecio al doble vuelvo a elegir semillas y entradas
	}

	template <typename metric_at>
	void prepararGrafo_(metric_at&& metric, Contexto& ctx, int b) const // construye el grafo si hace falta antes de buscar
	{
		{
			lectura_t lock(candado_); // si ya esta construido y hay entradas no hago nada
			if(sellado_ && (int)entradas_.size() >= b) return;
		}
		escritura_t lock(candado_); // solo un hilo construye
		index_pag_gt* yo = (index_pag_gt*)this; // para poder cambiar el indice
		if(!sellado_) yo->sellar_(metric, ctx); // construyo el grafo
		if(sellado_ && (int)entradas_.size() < b) // si piden un K mas grande hacen falta mas entradas
		{
			yo->maxEntradas_ = b; // guardo el K mas grande
			if(conPRT_)
			{
				vector<float> centro;
				calcularCentro_(centro); // centro
				yo->elegirEntradas_(centro); // entradas otra vez
			}
			else
			{
				vector<float> vacio;
				yo->elegirEntradas_(vacio);
			}
		}
	}

	static bool menorResultado_(const ResultadoPAG& a, const ResultadoPAG& b) { return a.distancia < b.distancia; } // para ordenar resultados por distancia

	template <typename metric_at, typename predicate_at>
	void buscarExacto_(const byte_t* consulta, size_t k, metric_at&& metric, predicate_at&& predicate, Contexto& ctx) const // busqueda exacta, compara con todos los vectores
	{
		size_t n = cantidad_;
		vector<ResultadoPAG> todos;
		for(size_t s=0; s<n; s++) // cada vector
		{
			if(!predicate(ref_(s))) continue; // si el filtro no lo permite lo salto
			ctx.distancias++;
			ResultadoPAG r;
			r.distancia = (distance_t)metric(consulta, ref_(s)); // distancia real
			r.slot = (compressed_slot_t)s;
			todos.push_back(r);
		}
		size_t cuantos = k; // K
		if(todos.size() < cuantos)
			cuantos = todos.size();
		partial_sort(todos.begin(), todos.begin() + cuantos, todos.end(), menorResultado_); // ordeno solo los K primeros
		ctx.resultados.assign(todos.begin(), todos.begin() + cuantos); // resultado
	}

	template <typename metric_at, typename predicate_at>
	void buscarPAG_(const byte_t* consulta, size_t k, size_t efBusqueda, metric_at&& metric, predicate_at&& predicate, Contexto& ctx) const // algoritmo 2 del paper, busqueda de pag base con prt y tfb
	{
		ctx.resultados.clear(); // limpio resultados
		int K = (int)k; // K
		//int b = pagbase::tamanoConjuntoTrabajo(K);
		int bBase = pagbase::tamanoConjuntoTrabajo(K); // bBase = max(10, K) como el b de pag base, solo decide las rondas
		if(efBusqueda == 0)
		{
			//if(K > b)
			if(K > bBase) // bBase en vez de b
				efBusqueda = (size_t)K; // si no piden ef uso K
			else
				//efBusqueda = (size_t)b;
				efBusqueda = (size_t)bBase; // bBase en vez de b
		}
		//int rondasMaximas = (int)efBusqueda / b;
		int rondasMaximas = (int)efBusqueda / bBase; // rondas = ef / max(10, K) como en pag base
		int b = bBase * factorConjunto_; // W es factorConjunto veces mas grande, asi cada ronda revisa mas candidatos

		float normaQ2 = 0.0f; // norma de la consulta al cuadrado
		if(conPRT_) normaQ2 = prepararConsulta_(consulta, ctx); // preparo la consulta y su tabla de prt
		nuevaMarca_(ctx); // nueva busqueda

		vector<pagbase::Candidato>& mejores = ctx.mejores; // los K mejores
		mejores.assign((size_t)K, pagbase::Candidato());
		for(int i=0; i<K; i++) 
		{
			mejores[i].id = -1; 
			mejores[i].distancia = 3.4e38f; 
		}

		int cuantasEntradas = b; // cuantas entradas se evaluan
		vector<pagbase::Candidato>& W = ctx.W; // W del algoritmo
		W.assign((size_t)cuantasEntradas + 1, pagbase::Candidato());
		int tamW = 0; // tamano de W
		for(int i=0; i<cuantasEntradas && i<(int)entradas_.size(); i++) // W empieza con las entradas
		{
			size_t s = (size_t)entradas_[i];
			if(visitado_(ctx, s)) continue;
			marcar_(ctx, s); // marco visitada
			W[tamW] = evaluar_(consulta, s, normaQ2, metric, ctx); // distancia real a la entrada
			tamW++;
		}
		stable_sort(W.begin(), W.begin() + tamW, pagbase::menorCandidato); // ordeno W
		for(int i=b; i<tamW; i++) desmarcar_(ctx, (size_t)W[i].id); // las que no entran se desmarcan
		if(tamW > b) tamW = b; // W se queda con b
		for(int i=0; i<tamW; i++) // las entradas tambien pueden ser resultados
		{
			if(W[i].distancia < mejores[K - 1].distancia && predicate(ref_((size_t)W[i].id))) pagbase::insertarEnListaLlena(mejores, K, W[i]); // si es mejor que el K-esimo y pasa el filtro entra a mejores
		}

		float margen = 0.0f; // mejora B, margen sobre el error de prt
		if(conPRT_ && margenPRT_ > 0.0f) margen = margenPRT_ * sigmaPRT_ * sqrt(normaQ2); // margen = margen_prt * error de prt * |q|

		pagbase::Anillo& RF = ctx.RF; // RF del algoritmo
		pagbase::Anillo& RT = ctx.RT; // RT del algoritmo
		pagbase::iniciarAnillo(RF, b); // anillos de tamano b
		pagbase::iniciarAnillo(RT, b);

		int totalRondas = rondasMaximas; // rondas
		if(totalRondas < 1) // minimo una
			totalRondas = 1;
		for(int ronda=0; ronda<totalRondas; ronda++) // cada ronda
		{
			bool primera = (ronda == 0); // primera ronda
			bool ultima = (ronda == rondasMaximas - 1) && (rondasMaximas > 1); // ultima ronda
			bool usarAnillos = !ultima; // en la ultima ya no se guardan en anillos
			if(!primera && tamW < 1) break; // si W quedo vacio termino

			while(true) // expando W hasta que no quede nadie
			{
				int pos = pagbase::primeroPorExpandir(W, tamW); // el mas cercano sin expandir
				if(pos < 0) break; // ya no hay
				W[pos].porExpandir = false; // ya se expande
				ctx.expandidos++; // cuento expandidos
				size_t u = (size_t)W[pos].id; // nodo u
				float ipU = W[pos].ip; // q.u para prt
				const NodoPAG& nodoU = nodos_[u]; // sus vecinos

				float peor = 3.4e38f; // si W no esta lleno pasa todo
				if(tamW >= b)
					peor = W[tamW - 1].distancia + margen; // umbral: el peor de W mas el margen
				vector<size_t> pasaron; // vecinos que pasan prt
				for(size_t j=0; j<nodoU.vecinos.size(); j++) // prt a cada vecino de u
				{
					if(predecir_(u, j, ctx.tabla, ipU) <= peor) pasaron.push_back((size_t)nodoU.vecinos[j]); // si la distancia predicha no supera el umbral pasa, si no ni se calcula
				}

				for(size_t i=0; i<pasaron.size(); i++) // solo los que pasaron se calculan
				{
					size_t w = pasaron[i];
					if(visitado_(ctx, w)) continue; // si ya se vio lo salto
					marcar_(ctx, w); // lo marco
					pagbase::Candidato c = evaluar_(consulta, w, normaQ2, metric, ctx); // distancia real
					if(c.distancia < mejores[K - 1].distancia && predicate(ref_(w))) pagbase::insertarEnListaLlena(mejores, K, c); // si es mejor que el K-esimo y pasa el filtro entra a mejores

					if(tamW == b && c.distancia >= W[tamW - 1].distancia) // si W esta lleno y es peor, prt se equivoco
					{
						if(usarAnillos) pagbase::agregarAnillo(RF, c); // va a RF
						continue;
					}
					if(tamW == b && usarAnillos && W[tamW - 1].porExpandir) pagbase::agregarAnillo(RT, W[tamW - 1]); // si entra a W y el peor no se expandio, el peor va a RT
					pagbase::insertarEnConjunto(W, tamW, b, c); // entra a W
				}
			}

			if(rondasMaximas > 1 && !ultima) pagbase::rellenarConjuntoTrabajo(W, tamW, b, RF, RT); // entre rondas W se rellena con lo mejor de RF y RT
		}

		int encontrados = 0; // cuantos resultados hay
		while(encontrados < K && mejores[encontrados].id >= 0) encontrados++;
		if(encontrados < K && (size_t)encontrados < cantidad_) // si faltan, por ejemplo con un filtro muy estricto
		{
			buscarExacto_(consulta, k, metric, predicate, ctx); // hago busqueda exacta
			return;
		}

		for(int i=0; i<K; i++) // copio los K mejores a usearch
		{
			if(mejores[i].id < 0) break;
			ResultadoPAG r;
			r.distancia = (distance_t)mejores[i].distanciaMetrica; // distancia real
			r.slot = (compressed_slot_t)((size_t)mejores[i].id); // posicion del vector
			ctx.resultados.push_back(r);
		}
	}
};

}

using pag::index_pag_gt; // asi usearch ve mi indice como si estuviera en su espacio se explica en readme leerlo ojo

}
}
