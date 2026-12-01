#define _CRT_SECURE_NO_WARNINGS   // permite fopen en Visual Studio
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <climits>
#include <chrono>

// ============================================================
// BLOQUE COMUN (identico en las cuatro modalidades)
// ============================================================

#ifndef HD
#define HD            
#endif

const int VALOR_MAXIMO = 1000000;                 // rango de los datos: 0 .. 1,000,000
const int NUM_BINS = VALOR_MAXIMO + 1;            // una casilla del histograma por valor posible
const int NUM_BLOQUES_BINS = 1000;                // el histograma se recorre en 1000 bloques fijos
const int TAM_BLOQUE_BINS = (NUM_BINS + NUM_BLOQUES_BINS - 1) / NUM_BLOQUES_BINS;   // 1001
const int MAX_MODAS_MOSTRAR = 20;
const char* NOMBRES = "Brayan Oswaldo Torres Rivera, David Cohen Napoles, Gonzalo Pardo Correa";

struct Resultados {
    int n;
    unsigned long long suma;
    unsigned long long sumaCuadrados;
    int minimo;
    int maximo;
    double media;
    double mediana;
    double varianza;
    double desviacion;
    double coefVariacion;
    double mediaArmonica;
    double mediaGeometrica;
    int positivos;                     // datos mayores que 0 (usados en las medias armonica y geometrica)
    unsigned int frecuenciaModa;
    int numModas;
    int modas[MAX_MODAS_MOSTRAR];
};


int* leerArchivo(const char* ruta, int* n) {
    FILE* f = fopen(ruta, "rb");
    if (f == NULL) {
        fprintf(stderr, "[ERROR] No se pudo abrir el archivo '%s'.\n", ruta);
        return NULL;
    }
    fseek(f, 0, SEEK_END);
    long tamano = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (tamano <= 0) {
        fprintf(stderr, "[ERROR] El archivo '%s' esta vacio.\n", ruta);
        fclose(f);
        return NULL;
    }

    char* texto = (char*)malloc((size_t)tamano);
    if (texto == NULL) {
        fprintf(stderr, "[ERROR] Memoria insuficiente para leer el archivo.\n");
        fclose(f);
        return NULL;
    }
    size_t leidos = fread(texto, 1, (size_t)tamano, f);
    fclose(f);

    // Cada numero ocupa al menos 2 bytes (un digito y un separador), salvo el ultimo.
    size_t capacidad = leidos / 2 + 1;
    int* datos = (int*)malloc(capacidad * sizeof(int));
    if (datos == NULL) {
        fprintf(stderr, "[ERROR] Memoria insuficiente para el arreglo de datos.\n");
        free(texto);
        return NULL;
    }

    int cuenta = 0;
    long long valor = 0;
    bool enNumero = false;
    for (size_t i = 0; i < leidos; i++) {
        char c = texto[i];
        if (c >= '0' && c <= '9') {
            valor = valor * 10 + (c - '0');
            enNumero = true;
            if (valor > VALOR_MAXIMO) {
                fprintf(stderr, "[ERROR] Valor fuera del rango 0..%d en el dato %d.\n", VALOR_MAXIMO, cuenta + 1);
                free(texto); free(datos);
                return NULL;
            }
        }
        else if (c == '\n' || c == '\r' || c == ' ' || c == '\t' || c == ',') {
            if (enNumero) {
                datos[cuenta++] = (int)valor;
                valor = 0;
                enNumero = false;
            }
        }
        else {
            fprintf(stderr, "[ERROR] Caracter no valido (codigo %d) en el archivo, cerca del dato %d.\n", (int)(unsigned char)c, cuenta + 1);
            free(texto); free(datos);
            return NULL;
        }
    }
    if (enNumero) datos[cuenta++] = (int)valor;

    free(texto);
    if (cuenta == 0) {
        fprintf(stderr, "[ERROR] El archivo no contiene datos.\n");
        free(datos);
        return NULL;
    }
    *n = cuenta;
    return datos;
}

// ------------------------------------------------------------
// Procesa UN bloque fijo del histograma (bloque c de 1000).
// Calcula, solo para los valores de ese bloque:
//   - suma de h[v] / v       (para la media armonica)
//   - suma de h[v] * ln(v)   (para la media geometrica)
//   - frecuencia maxima      (para la moda)
// Como los bloques son siempre los mismos y se suman en el mismo orden,
// las cuatro modalidades obtienen exactamente los mismos resultados.
// ------------------------------------------------------------
HD void procesarBloqueBins(const unsigned int* hist, int c, double* sumaInv, double* sumaLog, unsigned int* frecMax) {
    int inicio = c * TAM_BLOQUE_BINS;
    int fin = inicio + TAM_BLOQUE_BINS;
    if (fin > NUM_BINS) fin = NUM_BINS;

    double si = 0.0, sl = 0.0;
    unsigned int fm = 0;
    for (int v = inicio; v < fin; v++) {
        unsigned int h = hist[v];
        if (h > fm) fm = h;
        if (v > 0 && h > 0) {
            si += (double)h / (double)v;
            sl += (double)h * log((double)v);
        }
    }
    *sumaInv = si;
    *sumaLog = sl;
    *frecMax = fm;
}

// ------------------------------------------------------------
// Calculos finales a partir de los totales ya reducidos (en el host).
// Mediana: recorrido acumulado del histograma (operacion de prefijo).
// Modas: valores cuya frecuencia es igual a la maxima.
// ------------------------------------------------------------
void calcularFinales(const unsigned int* hist, int n,
    unsigned long long suma, unsigned long long sumaCuadrados,
    int minimo, int maximo,
    const double* parcialInv, const double* parcialLog,
    const unsigned int* parcialFrecMax, Resultados* r) {
    r->n = n;
    r->suma = suma;
    r->sumaCuadrados = sumaCuadrados;
    r->minimo = minimo;
    r->maximo = maximo;

    double dn = (double)n;
    r->media = (double)suma / dn;
    // Varianza poblacional: (suma de x^2 - (suma de x)^2 / n) / n, con sumas enteras exactas
    r->varianza = ((double)sumaCuadrados - (double)suma * (double)suma / dn) / dn;
    if (r->varianza < 0.0) r->varianza = 0.0;
    r->desviacion = sqrt(r->varianza);
    r->coefVariacion = (r->media != 0.0) ? r->desviacion / r->media : 0.0;

    // Mediana: posiciones (n-1)/2 y n/2 del arreglo ordenado
    long long k1 = (n - 1) / 2, k2 = n / 2;
    long long acumulado = 0;
    int v1 = -1, v2 = -1;
    for (int v = 0; v < NUM_BINS && v2 < 0; v++) {
        acumulado += hist[v];
        if (v1 < 0 && acumulado > k1) v1 = v;
        if (v2 < 0 && acumulado > k2) v2 = v;
    }
    r->mediana = (v1 + v2) / 2.0;

    // Totales de los bloques, siempre en el mismo orden (0..999)
    double sumaInv = 0.0, sumaLog = 0.0;
    unsigned int frecMax = 0;
    for (int c = 0; c < NUM_BLOQUES_BINS; c++) {
        sumaInv += parcialInv[c];
        sumaLog += parcialLog[c];
        if (parcialFrecMax[c] > frecMax) frecMax = parcialFrecMax[c];
    }

    r->positivos = n - (int)hist[0];
    if (r->positivos > 0) {
        r->mediaArmonica = (double)r->positivos / sumaInv;
        r->mediaGeometrica = exp(sumaLog / (double)r->positivos);
    }
    else {
        r->mediaArmonica = 0.0;
        r->mediaGeometrica = 0.0;
    }

    // Modas: todos los valores con la frecuencia maxima
    r->frecuenciaModa = frecMax;
    r->numModas = 0;
    for (int v = 0; v < NUM_BINS; v++) {
        if (hist[v] == frecMax) {
            if (r->numModas < MAX_MODAS_MOSTRAR) r->modas[r->numModas] = v;
            r->numModas++;
        }
    }
}

// ------------------------------------------------------------
// Impresion de resultados (NO se incluye en la medicion de tiempo).
// ------------------------------------------------------------
void imprimirResultados(const Resultados* r) {
    printf("Media:                      %.4f\n", r->media);
    printf("Mediana:                    %.4f\n", r->mediana);
    printf("Moda(s):                    ");
    int mostrar = r->numModas < MAX_MODAS_MOSTRAR ? r->numModas : MAX_MODAS_MOSTRAR;
    for (int i = 0; i < mostrar; i++) printf("%s%d", (i > 0 ? ", " : ""), r->modas[i]);
    if (r->numModas > mostrar) printf(", ... (%d en total)", r->numModas);
    printf("\n");
    printf("Varianza (poblacional):     %.4f\n", r->varianza);
    printf("Desviacion estandar:        %.4f\n", r->desviacion);
    printf("Valor maximo:               %d\n", r->maximo);
    printf("Valor minimo:               %d\n", r->minimo);
    printf("Coeficiente de variacion:   %.6f (%.4f %%)\n", r->coefVariacion, r->coefVariacion * 100.0);
    if (r->positivos > 0) {
        printf("Media armonica (x > 0):     %.4f\n", r->mediaArmonica);
        printf("Media geometrica (x > 0):   %.4f\n", r->mediaGeometrica);
    }
    else {
        printf("Media armonica (x > 0):     no definida (todos los datos son 0)\n");
        printf("Media geometrica (x > 0):   no definida (todos los datos son 0)\n");
    }
}
// ------------------------------------------------------------
// Caracteristicas del procesador (para reportar el equipo usado)
// ------------------------------------------------------------
#if !defined(__CUDACC__) && (defined(_M_X64) || defined(_M_IX86) || defined(__x86_64__) || defined(__i386__))
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <cpuid.h>
#endif
void nombreProcesador(char* destino) {
    unsigned int regs[12];
    unsigned int maxExt = 0;
#ifdef _MSC_VER
    int info[4];
    __cpuid(info, 0x80000000);
    maxExt = (unsigned int)info[0];
    if (maxExt >= 0x80000004) {
        for (int i = 0; i < 3; i++) {
            __cpuid(info, 0x80000002 + i);
            for (int j = 0; j < 4; j++) regs[i * 4 + j] = (unsigned int)info[j];
        }
    }
#else
    unsigned int a = 0, b = 0, c = 0, d = 0;
    __get_cpuid(0x80000000, &a, &b, &c, &d);
    maxExt = a;
    if (maxExt >= 0x80000004) {
        for (int i = 0; i < 3; i++) {
            __get_cpuid(0x80000002 + i, &a, &b, &c, &d);
            regs[i * 4 + 0] = a; regs[i * 4 + 1] = b; regs[i * 4 + 2] = c; regs[i * 4 + 3] = d;
        }
    }
#endif
    if (maxExt < 0x80000004) { strcpy(destino, "desconocido"); return; }
    memcpy(destino, regs, 48);
    destino[48] = '\0';
    int ini = 0;
    while (destino[ini] == ' ') ini++;   // quitar espacios iniciales
    if (ini > 0) memmove(destino, destino + ini, strlen(destino + ini) + 1);
}
#else
void nombreProcesador(char* destino) { strcpy(destino, "desconocido"); }
#endif
// ============================================================
// FIN DEL BLOQUE COMUN
// ============================================================

int main(int argc, char** argv) {
    printf("%s\n", NOMBRES);
    const char* ruta = (argc > 1) ? argv[1] : "datos.txt";

    // ---- Lectura del archivo (fuera de la medicion) ----
    int n = 0;
    int* datos = leerArchivo(ruta, &n);
    if (datos == NULL) return 1;

    Resultados r;
    auto t0 = std::chrono::steady_clock::now();

    // ---- Fase A: un solo recorrido de los datos ----
    unsigned int* hist = (unsigned int*)calloc(NUM_BINS, sizeof(unsigned int));
    unsigned long long suma = 0, sumaCuadrados = 0;
    int minimo = INT_MAX, maximo = INT_MIN;

    for (int i = 0; i < n; i++) {
        int x = datos[i];
        suma += (unsigned long long)x;
        sumaCuadrados += (unsigned long long)x * (unsigned long long)x;
        if (x < minimo) minimo = x;
        if (x > maximo) maximo = x;
        hist[x]++;
    }

    // ---- Fase B: bloques del histograma ----
    double parcialInv[NUM_BLOQUES_BINS], parcialLog[NUM_BLOQUES_BINS];
    unsigned int parcialFrecMax[NUM_BLOQUES_BINS];
    for (int c = 0; c < NUM_BLOQUES_BINS; c++) {
        procesarBloqueBins(hist, c, &parcialInv[c], &parcialLog[c], &parcialFrecMax[c]);
    }

    // ---- Calculos finales ----
    calcularFinales(hist, n, suma, sumaCuadrados, minimo, maximo,
        parcialInv, parcialLog, parcialFrecMax, &r);

    auto t1 = std::chrono::steady_clock::now();
    double segundos = std::chrono::duration<double>(t1 - t0).count();

    // ---- Impresion (fuera de la medicion) ----
    char cpu[64];
    nombreProcesador(cpu);

    printf("========================================\n");
    printf(" ESTADISTICAS DESCRIPTIVAS - SECUENCIAL\n");
    printf("========================================\n");
    printf("Archivo: %s\n", ruta);
    printf("Cantidad de datos (N): %d\n", n);
    printf("Procesador: %s | Hilos: 1\n\n", cpu);
    imprimirResultados(&r);
    printf("\nTiempo de procesamiento: %.6f s\n", segundos);

    free(hist);
    free(datos);
    printf("%s\n", NOMBRES);
    return 0;
}