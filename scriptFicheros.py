import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def leer_fasta(ruta_fasta):
    """
    Lee un archivo FASTA y devuelve una lista de registros.
    """
    return list(SeqIO.parse(ruta_fasta, "fasta"))

def calcular_gc(seq):
    """
    Calcula el porcentaje de contenido GC de una secuencia.
    """
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    return (gc / len(seq)) * 100 if len(seq) > 0 else 0

def traducir_secuencias(registros):
    """
    Traduce una lista de registros de ADN a proteínas.
    Devuelve una lista de nuevos registros con secuencias proteicas.
    """
    proteinas = []
    for r in registros:
        if len(r.seq) % 3 != 0:
            print(f"  Advertencia: {r.id} tiene longitud no divisible por 3")
        prot = r.seq.translate(to_stop=False)
        prot_record = SeqRecord(prot, id=r.id, description=r.description)
        proteinas.append(prot_record)
    return proteinas

def guardar_fasta(registros, ruta_salida):
    """
    Guarda una lista de registros en un archivo FASTA.
    """
    SeqIO.write(registros, ruta_salida, "fasta")
    print(f"  Archivo {ruta_salida} generado.")

def pipeline():
    # Rutas base (ajusta a tu carpeta real)
    BASE_DIR = r"C:\Users\mariana\OneDrive\Desktop\uni\BIO\practicas\practicaFicheros"
    INPUT_DIR = os.path.join(BASE_DIR, "ficheros")
    OUTPUT_DIR = os.path.join(BASE_DIR, "outputs")

    # Asegurar que existe la carpeta de salida
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Lista de proteínas que quieres analizar
    # Asegúrate de que existan ficheros: ficheros/<nombre>.fna
    protein_names = [
        "insulin",
        "hemoglobin",
        "myoglobin",
        "albumin",
        "keratin",
]

    for nombre in protein_names:
        print(f"\n=== Procesando {nombre.upper()} ===")

        ruta_entrada = os.path.join(INPUT_DIR, f"{nombre}.fna")
        ruta_salida = os.path.join(OUTPUT_DIR, f"{nombre}_output.fasta")

        if not os.path.exists(ruta_entrada):
            print(f"  [ERROR] No se encuentra el archivo: {ruta_entrada}")
            continue

        # Leer secuencias
        registros = leer_fasta(ruta_entrada)

        # Calcular y mostrar %GC
        print("  Porcentaje de GC por secuencia:")
        for r in registros:
            gc = calcular_gc(str(r.seq))
            print(f"    {r.id} -> GC%: {gc:.2f}")

        # Traducir y guardar proteínas
        proteinas_traducidas = traducir_secuencias(registros)
        guardar_fasta(proteinas_traducidas, ruta_salida)

if __name__ == "__main__":
    pipeline()
