#!/usr/bin/env python3
"""
Herramienta para insertar variantes genómicas en un genoma de referencia
basándose en un archivo BED de 3 columnas: cromosoma, posición, secuencia_a_insertar
"""

import argparse
import sys
from collections import defaultdict
import os

class GenomeInserter:
    def __init__(self):
        self.chromosomes = {}
        self.insertions = defaultdict(list)
    
    def load_genome(self, fasta_file):
        """Carga el genoma de referencia desde un archivo FASTA"""
        print(f"Cargando genoma de referencia desde: {fasta_file}")
        
        current_chr = None
        sequence = []
        
        try:
            with open(fasta_file, 'r') as f:
                for line in f:
                    line = line.strip()
                    if line.startswith('>'):
                        # Guardar el cromosoma anterior si existe
                        if current_chr and sequence:
                            self.chromosomes[current_chr] = ''.join(sequence)
                            print(f"  Cromosoma {current_chr}: {len(self.chromosomes[current_chr])} bases")
                        
                        # Extraer nombre del cromosoma
                        current_chr = line[1:].split()[0]  # Tomar solo el primer campo después de >
                        sequence = []
                    else:
                        sequence.append(line.upper())
                
                # Guardar el último cromosoma
                if current_chr and sequence:
                    self.chromosomes[current_chr] = ''.join(sequence)
                    print(f"  Cromosoma {current_chr}: {len(self.chromosomes[current_chr])} bases")
        
        except FileNotFoundError:
            print(f"Error: No se pudo encontrar el archivo {fasta_file}")
            sys.exit(1)
        except Exception as e:
            print(f"Error al cargar el genoma: {e}")
            sys.exit(1)
        
        print(f"Genoma cargado: {len(self.chromosomes)} cromosomas")
    
    def load_variants(self, bed_file):
        """Carga las variantes desde un archivo BED de 3 columnas"""
        print(f"Cargando variantes desde: {bed_file}")
        
        variant_count = 0
        try:
            with open(bed_file, 'r') as f:
                for line_num, line in enumerate(f, 1):
                    line = line.strip()
                    if not line or line.startswith('#'):
                        continue
                    
                    parts = line.split('\t')
                    if len(parts) < 3:
                        print(f"Advertencia: Línea {line_num} no tiene 3 columnas, saltando: {line}")
                        continue
                    
                    chromosome = parts[0]
                    try:
                        position = int(parts[1])  # Posición 0-based típica de BED
                    except ValueError:
                        print(f"Advertencia: Posición inválida en línea {line_num}: {parts[1]}")
                        continue
                    
                    sequence = parts[2].upper()
                    
                    # Verificar que el cromosoma existe en el genoma
                    if chromosome not in self.chromosomes:
                        print(f"Advertencia: Cromosoma {chromosome} no encontrado en el genoma de referencia")
                        continue
                    if chromosome not in self.chromosomes:
                        print(f"Advertencia: Cromosoma {chromosome} no encontrado en el genoma de referencia")
                        continue
                    
                    # Verificar que la posición es válida
                    if position < 0 or position > len(self.chromosomes[chromosome]):
                        print(f"Advertencia: Posición {position} fuera de rango para cromosoma {chromosome}")
                        continue
                    
                    self.insertions[chromosome].append((position, sequence))
                    variant_count += 1
        
        except FileNotFoundError:
            print(f"Error: No se pudo encontrar el archivo {bed_file}")
            sys.exit(1)
        except Exception as e:
            print(f"Error al cargar las variantes: {e}")
            sys.exit(1)
        
        # Ordenar inserciones por posición (de menor a mayor para insertar secuencialmente)
        for chromosome in self.insertions:
            self.insertions[chromosome].sort()
        
        print(f"Variantes cargadas: {variant_count}")
        return variant_count
    
    def apply_insertions(self):
        """Aplica todas las inserciones a los cromosomas secuencialmente"""
        print("Aplicando inserciones secuencialmente...")
        
        total_insertions = 0
        for chromosome in self.insertions:
            chr_insertions = 0
            original_length = len(self.chromosomes[chromosome])
            offset = 0  # Acumulador del desplazamiento por inserciones previas
            
            # Aplicar inserciones desde el principio hacia el final (secuencialmente)
            for position, sequence in self.insertions[chromosome]:
                # Calcular la posición real considerando el desplazamiento acumulado
                # Restamos 1 para que la secuencia ocupe exactamente la posición especificada
                real_position = position + offset - 1
                
                print(f"    Inserción {chr_insertions}: pos {position} -> pos real {real_position}, "
                      f"secuencia '{sequence}' (longitud: {len(sequence)}), offset acumulado antes: {offset}")
                
                # Insertar la secuencia exactamente en la posición ajustada
                # Para que la secuencia ocupe la posición real_position, insertamos después de real_position-1
                chr_seq = self.chromosomes[chromosome]
                if real_position == 0:
                    # Caso especial: inserción al inicio del cromosoma
                    self.chromosomes[chromosome] = sequence + chr_seq
                else:
                    self.chromosomes[chromosome] = (
                        chr_seq[:real_position] + 
                        sequence + 
                        chr_seq[real_position:]
                    )
                
                print(f"      Antes: ...{chr_seq[max(0, real_position-3):real_position+3]}...")
                print(f"      Después: ...{self.chromosomes[chromosome][max(0, real_position-3):real_position+len(sequence)+3]}...")
                
                # Actualizar el desplazamiento para las siguientes inserciones
                offset += len(sequence)
                chr_insertions += 1
                total_insertions += 1
                
                print(f"      Offset acumulado después: {offset}")
            
            new_length = len(self.chromosomes[chromosome])
            print(f"  {chromosome}: {chr_insertions} inserciones, "
                  f"{original_length} -> {new_length} bases (+{new_length - original_length})")
        
        print(f"Total de inserciones aplicadas: {total_insertions}")
    
    def write_output(self, output_file):
        """Escribe el genoma modificado a un archivo FASTA"""
        print(f"Escribiendo genoma modificado en: {output_file}")
        
        try:
            with open(output_file, 'w') as f:
                for chromosome in sorted(self.chromosomes.keys()):
                    f.write(f">{chromosome}\n")
                    
                    # Escribir la secuencia en líneas de 80 caracteres
                    sequence = self.chromosomes[chromosome]
                    for i in range(0, len(sequence), 80):
                        f.write(sequence[i:i+80] + '\n')
            
            print(f"Genoma modificado guardado exitosamente")
        
        except Exception as e:
            print(f"Error al escribir el archivo de salida: {e}")
            sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description='Inserta variantes genómicas en un genoma de referencia',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Ejemplo de uso:
    python genome_inserter.py -g reference.fasta -v variants.bed -o modified_genome.fasta

Formato del archivo BED (3 columnas, separadas por tabulaciones):
    chr1    1000    ATCG
    chr2    2500    GCTA
    chr1    5000    TTAA

donde:
    - Columna 1: Nombre del cromosoma
    - Columna 2: Posición de inserción (0-based, como BED estándar)
    - Columna 3: Secuencia a insertar
        '''
    )
    
    parser.add_argument('-g', '--genome', required=True,
                       help='Archivo FASTA del genoma de referencia')
    parser.add_argument('-v', '--variants', required=True,
                       help='Archivo BED con las variantes (3 columnas: chr, pos, seq)')
    parser.add_argument('-o', '--output', required=True,
                       help='Archivo FASTA de salida con el genoma modificado')
    
    args = parser.parse_args()
    
    # Verificar que los archivos de entrada existen
    if not os.path.exists(args.genome):
        print(f"Error: El archivo del genoma no existe: {args.genome}")
        sys.exit(1)
    
    if not os.path.exists(args.variants):
        print(f"Error: El archivo de variantes no existe: {args.variants}")
        sys.exit(1)
    
    # Crear el insertador y procesar
    inserter = GenomeInserter()
    
    # Cargar genoma de referencia
    inserter.load_genome(args.genome)
    
    # Cargar variantes
    variant_count = inserter.load_variants(args.variants)
    
    if variant_count == 0:
        print("No se encontraron variantes válidas para procesar")
        sys.exit(1)
    
    # Aplicar inserciones
    inserter.apply_insertions()
    
    # Escribir resultado
    inserter.write_output(args.output)
    
    print("Proceso completado exitosamente")

if __name__ == "__main__":
    main()