
#!/bin/bash

set -euo pipefail

# ==================================================
# CONFIGURACION GENERAL
# ==================================================

INPUT="h_pylory_pe_unicos.fasta"

PBPS=("PBP1" "PBP2" "PBP3")

EVALUE="1e-20"
MAX_TARGETS=1

# Directorios de trabajo
GENOMES_DIR="genomas"
PROTEINS_DIR="proteinas"
RESULTS_DIR="resultados"

# ==================================================
# VERIFICACION DE PROGRAMAS
# ==================================================

for tool in seqkit prodigal makeblastdb blastp mafft awk; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: No se encontro el programa $tool"
        exit 1
    }
done

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: No existe el archivo $INPUT"
    exit 1
fi

for PBP in "${PBPS[@]}"; do
    if [[ ! -s "${PBP}.fasta" ]]; then
        echo "ERROR: No existe ${PBP}.fasta"
        exit 1
    fi
done

# ==================================================
# PREPARACION DE DIRECTORIOS
# ==================================================

mkdir -p "$GENOMES_DIR" "$PROTEINS_DIR" "$RESULTS_DIR"

for PBP in "${PBPS[@]}"; do
    mkdir -p "$RESULTS_DIR/$PBP/blast"
done

# ==================================================
# LIMPIEZA DE RESULTADOS ANTERIORES
# ==================================================

echo "===== Limpiando resultados anteriores ====="

rm -f "$GENOMES_DIR"/*.fasta
rm -f "$PROTEINS_DIR"/*.faa "$PROTEINS_DIR"/*.fna
rm -f "$PROTEINS_DIR"/*

for PBP in "${PBPS[@]}"; do

    LOWER=$(echo "$PBP" | tr '[:upper:]' '[:lower:]')
    OUT="$RESULTS_DIR/$PBP"

    rm -f "$OUT/blast"/*.txt
    rm -f "$OUT/${LOWER}.faa"
    rm -f "$OUT/${LOWER}_alineado.faa"
    rm -f "$OUT/resumen_${LOWER}.tsv"

done

rm -f "$RESULTS_DIR/resumen_global.tsv"

# ==================================================
# SEPARACION DE GENOMAS
# ==================================================

echo
echo "===== Separando genomas ====="

seqkit split -i -O "$GENOMES_DIR" "$INPUT"

TOTAL=$(find "$GENOMES_DIR" -maxdepth 1 \
    -type f -name "*.fasta" | wc -l)

if [[ "$TOTAL" -eq 0 ]]; then
    echo "ERROR: No se generaron archivos de genomas."
    exit 1
fi

echo "Genomas identificados: $TOTAL"

# ==================================================
# PREDICCION DE PROTEINAS CON PRODIGAL
# ==================================================

echo
echo "===== Prediccion de proteinas ====="

for genome in "$GENOMES_DIR"/*.fasta; do

    [[ -f "$genome" ]] || continue

    BASE=$(basename "$genome" .fasta)

    echo "Procesando: $BASE"

    prodigal \
        -i "$genome" \
        -a "$PROTEINS_DIR/${BASE}.faa" \
        -d "$PROTEINS_DIR/${BASE}.fna" \
        -o /dev/null \
        -q

done

# ==================================================
# PREPARACION DEL RESUMEN GLOBAL
# ==================================================

GLOBAL="$RESULTS_DIR/resumen_global.tsv"

printf "PBP\tGenoma\tEstado\tID\tIdentidad\tLongitud\tQLen\tSLen\tCobertura\tBitscore\tEvalue\n" \
    > "$GLOBAL"

# ==================================================
# ANALISIS INDEPENDIENTE DE CADA PBP
# ==================================================

for PBP in "${PBPS[@]}"; do

    LOWER=$(echo "$PBP" | tr '[:upper:]' '[:lower:]')
    REF="${PBP}.fasta"
    OUT="$RESULTS_DIR/$PBP"

    echo
    echo "========================================"
    echo "ANALIZANDO $PBP"
    echo "========================================"

    FAA="$OUT/${LOWER}.faa"
    ALIGNED="$OUT/${LOWER}_alineado.faa"
    SUMMARY="$OUT/resumen_${LOWER}.tsv"

    : > "$FAA"

    printf "Genoma\tID\tIdentidad\tLongitud\tQLen\tSLen\tCobertura\tBitscore\tEvalue\n" \
        > "$SUMMARY"

    FOUND=0
    NO_HIT=0

    # ----------------------------------------------
    # BUSQUEDA BLASTP EN TODOS LOS GENOMAS
    # ----------------------------------------------

    for proteins in "$PROTEINS_DIR"/*.faa; do

        [[ -f "$proteins" ]] || continue

        BASE=$(basename "$proteins" .faa)

        echo "[$PBP] Buscando en $BASE"

        # Crear base de datos BLAST
        makeblastdb \
            -in "$proteins" \
            -dbtype prot \
            >/dev/null 2>&1

        # Buscar el mejor homologo
        blastp \
            -query "$REF" \
            -db "$proteins" \
            -max_target_seqs "$MAX_TARGETS" \
            -max_hsps 1 \
            -evalue "$EVALUE" \
            -outfmt "6 sseqid pident length qlen slen qcovs bitscore evalue" \
            > "$OUT/blast/${BASE}.txt"

        # ------------------------------------------
        # RECUPERAR SECUENCIA IDENTIFICADA
        # ------------------------------------------

        if [[ -s "$OUT/blast/${BASE}.txt" ]]; then

            read -r ID PIDENT LENGTH QLEN SLEN QCOV BITSCORE EVALUE_RESULT \
                < "$OUT/blast/${BASE}.txt"

            # Extraer la secuencia correspondiente
            seqkit grep \
                -p "$ID" \
                "$proteins" \
                | seqkit replace \
                    -p '^' \
                    -r "${BASE}|" \
                >> "$FAA"

            # Guardar resultados individuales
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
                "$BASE" "$ID" "$PIDENT" "$LENGTH" \
                "$QLEN" "$SLEN" "$QCOV" "$BITSCORE" \
                "$EVALUE_RESULT" >> "$SUMMARY"

            # Guardar resultados globales
            printf "%s\t%s\tHIT\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
                "$PBP" "$BASE" "$ID" "$PIDENT" "$LENGTH" \
                "$QLEN" "$SLEN" "$QCOV" "$BITSCORE" \
                "$EVALUE_RESULT" >> "$GLOBAL"

            ((FOUND+=1))

        else

            printf "%s\tNO_HIT\n" "$BASE" >> "$SUMMARY"

            printf "%s\t%s\tNO_HIT\t-\t-\t-\t-\t-\t-\t-\t-\n" \
                "$PBP" "$BASE" >> "$GLOBAL"

            ((NO_HIT+=1))

        fi

    done

# ----------------------------------------------
# ALINEAMIENTO MULTIPLE CON MAFFT
# INCLUYENDO LA SECUENCIA DE REFERENCIA
# ----------------------------------------------

echo
echo "Alineando $PBP con MAFFT..."

ALIGN_INPUT="$OUT/${LOWER}_para_mafft.faa"

if [[ -s "$FAA" ]]; then

    # Agregar referencia con identificador unico
    {
        awk -v ref="${PBP}_REFERENCE" '
        BEGIN { n=0 }
        /^>/ {
            if (n==0) {
                print ">" ref
            } else {
                print
            }
            n++
            next
        }
        { print }
        ' "$REF"

        # Agregar homologos recuperados
        cat "$FAA"

    } > "$ALIGN_INPUT"

    # Alineamiento de aminoacidos
    mafft \
        --amino \
        --auto \
        "$ALIGN_INPUT" \
        > "$ALIGNED"

    echo "Alineamiento completado: $ALIGNED"

else

    echo "No existen secuencias para alinear."

fi

    # ----------------------------------------------
    # RESUMEN INDIVIDUAL
    # ----------------------------------------------

    echo
    echo "Resultados de $PBP"

    echo "Genomas procesados: $TOTAL"
    echo "Homologos recuperados: $FOUND"
    echo "Genomas sin hit: $NO_HIT"

    echo "Secuencias recuperadas:"
    grep -c "^>" "$FAA" || true

    echo "Archivo de alineamiento:"
    echo "$ALIGNED"

done

# ==================================================
# RESUMEN FINAL
# ==================================================

echo
echo "========================================"
echo "RESUMEN GENERAL DEL ANALISIS"
echo "========================================"

for PBP in "${PBPS[@]}"; do

    LOWER=$(echo "$PBP" | tr '[:upper:]' '[:lower:]')
    FAA="$RESULTS_DIR/$PBP/${LOWER}.faa"

    COUNT=$(grep -c "^>" "$FAA" || true)

    echo "$PBP: $COUNT secuencias recuperadas"

done

echo
echo "Resumen global: $GLOBAL"

echo
echo "========================================"
echo "ANALISIS DE PBP1, PBP2 Y PBP3 TERMINADO"
echo "========================================"
